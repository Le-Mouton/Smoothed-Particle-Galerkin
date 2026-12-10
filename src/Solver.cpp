#include "Solver.hpp"

#include "Neighbors.hpp"
#include "VCI.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

void Solver::init() {
  time = 0.0;
  diverged = false;
  divergenceMessage.clear();
  warnings.clear();
  warnFlags = 0;
  energyRef = 0.0;
  stepCount = 0;
  rk = RKStats();
  initCancelled = false;
  if (p.size() == 0) return;

  // 1) Voisins dans le rayon de support a (en configuration de référence X0)
  if (!stage("voisins")) return;
  buildNeighbors(p, supportRadius());

  // 2) ÉTAPE 1 : fonctions de forme RK Psi_J(X_K) et leurs gradients, une fois
  //    pour toutes en X0 (formulation lagrangienne totale)
  if (!stage("fonctions de forme RK")) return;
  rk = computeRK(p, supportRadius());

  // 3) ÉTAPE 2 : opérateur de lissage A = P P (éq. 25 et 33 de Wu et al. 2014),
  //    factorisé une fois, puis masse diagonale m_RS (éq. 50) : Aᵀ m_RS = Pᵀ(rho0 V0)
  if (!stage("lissage A = P P (factorisation)")) return;
  smooth.build(p);
  if (!stage("masses lissees")) return;
  computeLumpedMass(p, smooth);
}

double Solver::criticalTimeStep() const {
  const double c = mat.waveSpeed();
  if (c <= 0.0 || p.dx <= 0.0) return 0.0;
  return p.dx / c;
}

double Solver::stableTimeStep() const {
  if (stepCount > 0 && !dyn.mhat.empty()) return dyn.stableTimeStep(p, cflS);
  // avant le premier pas : configuration initiale, support d dx
  const double c = mat.waveSpeed();
  return (c > 0) ? cflS * supportFactor * p.dx / c : 0.0;
}

void Solver::prepareDynamics() {
  dyn.kin = kin;
  dyn.supportFactor = supportFactor;
  dyn.smStep = smStep;
  dyn.resetVelocity = resetVelocity;
  dyn.matchIterations = matchIterations;
  dyn.rateMeasure = rateMeasure;
  dyn.rateFilterTau = rateFilterTau;
  dyn.scheme = scheme;
  dyn.posUpdate = posUpdate;
  dyn.mat.E = mat.E;
  dyn.mat.nu = mat.nu;
  dyn.mat.planeStress = false; // 2D : déformations planes
  // Étape 6 : plasticité (en grandes transformations seulement : le retour
  // radial a besoin de la mise à jour objective de σ de updateStressLarge)
  dyn.jc = johnsonCookOf(mat);
  dyn.jc.enabled = mat.plastic && kin == Kinematics::LARGE;
  // Étape 7a : pression par Mie-Grüneisen (grandes transformations seulement)
  dyn.eos.enabled = mat.eosGruneisen && kin == Kinematics::LARGE;
  dyn.eos.rho0 = mat.rho0;
  dyn.eos.C0 = mat.eosC0;
  dyn.eos.S1 = mat.eosS1;
  dyn.eos.S2 = mat.eosS2;
  dyn.eos.S3 = mat.eosS3;
  dyn.eos.gamma0 = mat.eosGamma0;
  dyn.eos.a = mat.eosA;
  // Étape 7b : rupture par liens (grandes transformations : il faut les recalculs)
  dyn.bonds.enabled = bondFailure && kin == Kinematics::LARGE;
  dyn.bonds.FS = bondFS;
  dyn.bonds.stretch = bondStretch;
  dyn.tool = tool;
  dyn.tools = tools; // fiche 10 (remis à leur état initial par initState)
  for (Tool& T : dyn.tools) T.h = 1e-4 * p.dx;
  if (!tools.empty() && scheme != DynScheme::MCSPG)
    warnOnce(1u << 22, "Les outils [[outil]] demandent le schema MC-SPG : ils sont ignores en DNI.");
  dyn.conduction = conduction;
  dyn.kappa = mat.kappa;
  dyn.thermalEvery = thermalEvery;
  vciGrad.clear();
  vciDefectBefore = vciDefectAfter = 0;
  if (useVCI && kin == Kinematics::SMALL) { // VCI : petites déformations seulement
    // Géométrie quelconque : normales de bord ESTIMÉES (voir VCI.hpp)
    const std::vector<Vec> nS = boundaryNormalsEstimate(p);
    vciDefectBefore = integrationDefect(p, nS);
    vciGrad = computeVCIGradients(p, nS, &vciDefectAfter);
    dyn.setup(p, &vciGrad);
  } else {
    dyn.setup(p);
  }
  dyn.initState(p);
  if ((int)initialT.size() == p.size()) p.T = initialT;
  // Fiche 09 : pré-écrouissage et contraintes résiduelles par région
  if ((int)initialEpsp.size() == p.size())
    for (int i = 0; i < p.size(); ++i)
      if (initialEpsp[i] >= 0) p.epsp[i] = initialEpsp[i];
  residualImbalance = 0.0;
  if ((int)hasInitialSigma.size() == p.size()) {
    double smax = 0.0;
    for (int i = 0; i < p.size(); ++i)
      if (hasInitialSigma[i]) {
        p.sigma[i] = initialSigma[i];
        smax = std::max(smax, initialSigma[i].norm());
      }
    if (smax > 0) {
      if (kin != Kinematics::LARGE)
        warnOnce(1u << 20, "Contraintes residuelles ignorees en petites deformations (sigma = C eps) : "
                           "choisir les grandes transformations (onglet Methode).");
      // Auto-équilibre : forces intérieures au départ (sans aucune charge, elles
      // devraient être nulles partout si div σ = 0 et σ n = 0 sur le bord libre)
      dyn.computeInternalForces(p);
      double fmax = 0.0;
      for (int i = 0; i < p.size(); ++i)
        if (p.bcType[i] == BC_FREE) fmax = std::max(fmax, dyn.fint[i].norm());
      residualImbalance = fmax / (smax * std::pow(p.dx, DIM - 1));
      if (residualImbalance > 0.05) {
        char buf[320];
        std::snprintf(buf, sizeof buf,
                      "Contraintes residuelles NON auto-equilibrees : force interieure max = %.0f %% de |sigma| dx^%d "
                      "au depart (sigma n != 0 sur un bord libre, ou saut de sigma) : la piece va se deformer "
                      "et vibrer des le premier pas.",
                      100 * residualImbalance, DIM - 1);
        warnOnce(1u << 21, buf);
      }
    }
  }
  histT.clear();
  histEkin.clear();
  histEstrain.clear();
  histEtot.clear();
}

void Solver::stepThermalOnly(double dt) {
  if (p.size() == 0) return;
  if (stepCount == 0) prepareDynamics();
  applyTemperatureBC(time + dt);
  if (dyn.kappa > 0.0) dyn.thermalStep(p, dt);
  histT.push_back(float(time));
  histEkin.push_back(0.f);
  histEstrain.push_back(0.f);
  histEtot.push_back(float(dyn.thermalEnergy(p)));
  time += dt;
  ++stepCount;
}

void Solver::step(double dt) {
  const int n = p.size();
  if (n == 0) return;
  if (stepCount == 0) prepareDynamics();

  // Force extérieure : pesanteur m g (masse du schéma : lissée en MC-SPG)
  std::vector<Vec> fext;
  if (gravity.squaredNorm() > 0) {
    fext.resize(n);
    for (int i = 0; i < n; ++i) fext[i] = dyn.massOf(i) * gravity;
  }
  // Fiche 09 : forces réparties et pressions, × f(t^n)
  if (!loads.empty()) {
    if (fext.empty()) fext.assign(n, Vec::Zero());
    for (const LoadDriver& L : loads) {
      const double f = L.f.eval(time); // force à t^n : c'est elle qui fait passer û̇ de n−1/2 à n+1/2
      for (size_t k = 0; k < L.ids.size(); ++k) fext[L.ids[k]] += f * L.w[k];
    }
  }
  applyTemperatureBC(time + dt);
  dyn.wall.enabled = wallEnabled;
  dyn.wall.axis = wallAxis;
  dyn.wall.pos = wallPos;
  dyn.wall.mu = wallMu;
  // montée progressive des vitesses imposées et de l'outil (milieu du pas)
  const double tMid = time + 0.5 * dt;
  for (const VelocityRamp& r : ramps) {
    const Vec v = rampFactor(tMid, r.tRamp) * r.vel;
    for (int i : r.ids)
      if (p.bcType[i] == BC_VELOCITY) p.bcValue[i] = v;
  }
  if (tool.enabled && tool.tRamp > 0) dyn.tool.vel = rampFactor(tMid, tool.tRamp) * tool.vel;
  // outils rigides (fiche 10) : vitesse de translation et de rotation de ce pas
  for (Tool& T : dyn.tools) {
    T.V = T.dispMode ? Vec(T.disp * ((T.f.eval(time + dt) - T.f.eval(time)) / dt)) : Vec(T.vel * T.f.eval(tMid));
    T.W = T.omega * T.fRot.eval(tMid);
  }
  // vitesses / déplacements imposés par composante, × f(t)
  for (const BCDriver& B : drivers) {
    Vec v = B.displacement ? Vec(B.value * ((B.f.eval(time + dt) - B.f.eval(time)) / dt))
                           : Vec(B.value * B.f.eval(tMid));
    for (int i : B.ids)
      for (int d = 0; d < DIM; ++d)
        if ((B.mask >> d) & 1) p.bcValue[i][d] = v[d];
  }

  dyn.step(p, dt, fext.empty() ? nullptr : &fext);

  // Filet de sécurité : le mur est traité dans dyn.step (vitesses), mais en
  // MC-SPG avec positions interpolées une particule libre voisine du mur peut
  // encore le traverser de très peu ; on la replace sur le plan (sans toucher
  // aux vitesses : ce n'est qu'une correction géométrique, comptée ici).
  wallPositionFixes = dyn.wallPositionFixes; // MC-SPG : déjà replacées dans dyn.step
  if (wallEnabled)
    for (int i = 0; i < n; ++i)
      if (p.x[i][wallAxis] < wallPos) {
        p.x[i][wallAxis] = wallPos;
        ++wallPositionFixes;
      }

  if (stepCount == 0) {
    energyE0 = dyn.energy.total();
    extWork0 = dyn.externalWork;
  }
  checkDomain();
  if (diverged) { // arrêté par checkDomain (matière retournée)
    histT.push_back(float(time));
    histEkin.push_back(float(dyn.energy.kinetic));
    histEstrain.push_back(float(dyn.energy.strain));
    histEtot.push_back(float(dyn.energy.total()));
    time += dt;
    ++stepCount;
    return;
  }

  // Garde-fou : un calcul explicite instable "explose" (énergie qui croît
  // exponentiellement). On l'arrête net avec un message plutôt que d'afficher
  // des particules qui partent à l'infini (voir fiche 05 §6).
  {
    const double E = dyn.energy.total();
    if (stepCount < 10) energyRef = std::max(energyRef, std::abs(E));
    bool finite = std::isfinite(E);
    double vmax = 0.0;
    for (int i = 0; i < n && finite; ++i) {
      finite = p.x[i].allFinite() && p.v[i].allFinite();
      vmax = std::max(vmax, p.v[i].norm());
    }
    // (1) énergie : sans pesanteur ni vitesse imposée non nulle, rien ne fournit
    //     d'énergie au système (le mur et l'encastrement n'en apportent pas) :
    //     E > 2 E0 est forcément une instabilité numérique. Avec une vitesse
    //     imposée (traction), l'énergie croît normalement : seul le critère (2)
    //     s'applique.
    bool driven = gravity.squaredNorm() > 0.0;
    for (int i = 0; i < n && !driven; ++i)
      driven = (p.bcType[i] == BC_VELOCITY || p.bcType[i] == BC_PARTIAL) && p.bcValue[i].squaredNorm() > 0.0;
    // CL par région (fiche 09) : une vitesse / un déplacement piloté a pu fournir
    // de l'énergie puis s'arrêter (fin de rampe) : le critère (1) ne s'applique plus
    driven = driven || !drivers.empty() || !loads.empty() || !temps.empty() || residualImbalance > 0.05;
    for (const Tool& T : tools) // outil mobile (fiche 10) : il fournit du travail
      driven = driven || T.vel.squaredNorm() > 0 || T.dispMode || T.omega != 0.0;
    const bool energyBlowUp = !driven && stepCount >= 10 && energyRef > 0 && E > 2.0 * energyRef;
    // (2) vitesse : une particule plus rapide que 10 c n'a aucun sens physique.
    const double c = mat.waveSpeed();
    const bool speedBlowUp = c > 0 && vmax > 10.0 * c;
    if (!finite || energyBlowUp || speedBlowUp) {
      diverged = true;
      char buf[256];
      const char* why = !finite ? "valeurs non finies (NaN/inf)"
                        : speedBlowUp ? "vitesse > 10 c"
                                      : "energie > 2 x energie initiale (aucune source d'energie)";
      std::snprintf(buf, sizeof buf,
                    "CALCUL DIVERGE au pas %ld (t = %.3e s) : %s (E = %.3e J, E0 = %.3e J, vmax = %.3e m/s, c = %.3e m/s). "
                    "Reduire le facteur S du pas de temps ou choisir MC-SPG.",
                    stepCount, time, why, E, energyRef, vmax, c);
      divergenceMessage = buf;
    }
  }

  histT.push_back(float(time));
  histEkin.push_back(float(dyn.energy.kinetic));
  histEstrain.push_back(float(dyn.energy.strain));
  histEtot.push_back(float(dyn.energy.total()));
  time += dt;
  ++stepCount;
}

// Fiche 09 : températures imposées T f(t) (dans les pas thermiques)
void Solver::applyTemperatureBC(double t) {
  dyn.fixedTIds.clear();
  dyn.fixedTVal.clear();
  for (const TempDriver& D : temps) {
    const double T = D.T * D.f.eval(t);
    for (int i : D.ids) {
      dyn.fixedTIds.push_back(i);
      dyn.fixedTVal.push_back(T);
    }
  }
}

void Solver::warnOnce(unsigned flag, const std::string& msg) {
  if (warnFlags & flag) return;
  warnFlags |= flag;
  char head[96];
  std::snprintf(head, sizeof head, "ATTENTION (pas %ld, t = %.3e s) : ", stepCount, time);
  warnings.push_back(head + msg);
}

// -----------------------------------------------------------------------------
// Garde-fous physiques (fiche 08 §7). Ils ne remplacent pas le garde-fou
// numérique (énergie, vitesse > 10 c) mais le précèdent : quand la matière se
// retourne, le calcul n'a plus de sens bien avant que les vitesses explosent.
// -----------------------------------------------------------------------------
void Solver::checkDomain() {
  const int n = p.size();
  char buf[512];
  // (1) rupture sans plasticité : le critère des liens demande ε̄p > FS
  if (dyn.bonds.enabled && !mat.plastic)
    warnOnce(1u, "rupture activee mais plasticite desactivee : le critere des liens demande "
                 "une deformation plastique eps_p > FS, aucun lien ne cassera. Activer la plasticite.");

  if (kin != Kinematics::LARGE || (int)dyn.Fr.size() != n) return;

  // (2) matière retournée : det F <= 0 (volume nul ou négatif). Arrêt.
  if (dyn.minDetFtot <= 0.0 || dyn.minDetF <= 0.0) {
    int K = 0;
    double jmin = 1e30;
    for (int i = 0; i < n; ++i) {
      const double J = dyn.totalF(i).determinant();
      if (J < jmin) { jmin = J; K = i; }
    }
    diverged = true;
    char zpos[40];
    std::snprintf(zpos, sizeof zpos, ", %.4g", p.X0[K][DIM - 1]);
    std::snprintf(buf, sizeof buf,
                  "CALCUL ARRETE au pas %ld (t = %.3e s) : matiere retournee (det F = %.3g <= 0) en particule %d "
                  "(position initiale %.4g, %.4g%s m ; %d voisins, eps_p = %.3g%s%s). La deformation est trop grande "
                  "pour la cinematique ou le pas de temps : chargement trop brutal, materiau elastique sans limite "
                  "(activer la plasticite), ou reduire S / dx.",
                  stepCount, time, jmin, K, p.X0[K][0], p.X0[K][1], DIM == 3 ? zpos : "",
                  p.off[K + 1] - p.off[K] - 1, p.epsp.empty() ? 0.0 : p.epsp[K],
                  (int)p.contactEver.size() > K && p.contactEver[K] ? ", a touche un outil" : "",
                  (int)p.rkDegenerate.size() > K && p.rkDegenerate[K] ? ", RK degeneree (Shepard)" : "");
    divergenceMessage = buf;
    return;
  }

  // (3) énergie de déformation négative : la loi hypoélastique (Jaumann) est
  //     sortie de son domaine (très grandes déformations élastiques)
  if (dyn.energy.strain < -1e-6 * std::max(energyRef, std::abs(dyn.energy.kinetic))) {
    std::snprintf(buf, sizeof buf,
                  "energie de deformation NEGATIVE (%.3e J) : la loi elastique (hypoelastique, Jaumann) est hors de "
                  "son domaine, resultat non physique.",
                  dyn.energy.strain);
    warnOnce(2u, buf);
  }

  // (4) matériau élastique hors de son domaine : von Mises > limite
  //     d'élasticité A du matériau, ou déformation > 2 % (le cas « onde »,
  //     matériau idéal sans A, atteint 1 % par construction)
  // (5) puis, plus grave : déformation élastique > 10 % (aucun métal ne
  //     reste élastique ainsi ; la loi hypoélastique n'a plus de sens)
  if (!mat.plastic && (warnFlags & (4u | 8u)) != (4u | 8u)) {
    const double emax = dyn.maxPrincipalStrain();
    double vm = 0.0;
    for (int i = 0; i < n; ++i) vm = std::max(vm, vonMises(p.sigma[i]));
    if (emax > 0.02 || (mat.A > 0 && vm > mat.A)) {
      std::snprintf(buf, sizeof buf,
                    "materiau elastique hors de son domaine (deformation max %.2f %%, von Mises max %.3g Pa, "
                    "limite A = %.3g Pa) : activer la plasticite.",
                    100 * emax, vm, mat.A);
      warnOnce(4u, buf);
    }
    if (emax > 0.10) {
      std::snprintf(buf, sizeof buf,
                    "deformation ELASTIQUE de %.0f %% : aucun materiau reel ne reste elastique ainsi, la loi "
                    "elastique (hypoelastique) n'a plus de sens ; resultats sans valeur physique.",
                    100 * emax);
      warnOnce(8u, buf);
    }
  }
}

double Solver::energyBalance() const {
  const double E = dyn.energy.total(), W = dyn.externalWork - extWork0;
  const double lost = dyn.frictionWork + dyn.resetEnergyLoss + dyn.contactLoss; // + contact des outils (fiche 10)
  const double scale = std::max({std::abs(energyE0), std::abs(E), std::abs(W)});
  return scale > 0 ? (E + lost - energyE0 - W) / scale : 0.0;
}
