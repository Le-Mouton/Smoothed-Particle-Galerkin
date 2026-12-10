#include "Dynamics.hpp"

#include "Neighbors.hpp"
#include "RKShape.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <cstdio>

const char* dynSchemeName(DynScheme s) {
  switch (s) {
  case DynScheme::DNI: return "DNI";
  case DynScheme::MCSPG: return "MC-SPG";
  }
  return "?";
}

const char* kinematicsName(Kinematics k) {
  return k == Kinematics::LARGE ? "grandes transformations" : "petites deformations";
}

// -----------------------------------------------------------------------------
void ExplicitDynamics::setup(const ParticleSet& p, const std::vector<Vec>* testGradients) {
  const int n = p.size();
  steps = 0;
  // Masse "brute" m̂_I = ρ0 V0_I : CONSTANTE pendant tout le calcul (Pan 2019,
  // éq. 11 ; Wu 2020 éq. 20). Seule la masse lissée dépend des φ (recalcul, étape 5).
  mhat.resize(n);
  for (int i = 0; i < n; ++i) mhat[i] = p.rho[i] * p.V0[i];
  buildTransposeAndMasses(p);
  // Gradients des fonctions test (VCI éventuelle ; petites déformations seulement)
  vciActive = (testGradients != nullptr && testGradients->size() == p.dpsi.size());
  testGrad = vciActive ? *testGradients : p.dpsi;
}

void ExplicitDynamics::buildTransposeAndMasses(const ParticleSet& p) {
  const int n = p.size();
  // 1) Accès transposé : pour chaque I, les liens e (owner J) tels que nbr[e] = I
  tOff.assign(n + 1, 0);
  for (int e = 0; e < (int)p.nbr.size(); ++e) ++tOff[p.nbr[e] + 1];
  for (int i = 0; i < n; ++i) tOff[i + 1] += tOff[i];
  tEdge.assign(p.nbr.size(), 0);
  tOwner.assign(p.nbr.size(), 0);
  std::vector<int> fill(tOff.begin(), tOff.end() - 1);
  for (int J = 0; J < n; ++J)
    for (int e = p.off[J]; e < p.off[J + 1]; ++e) {
      const int I = p.nbr[e];
      tEdge[fill[I]] = e;
      tOwner[fill[I]] = J;
      ++fill[I];
    }
  // 2) Masse lissée "gather" m_I = Σ_J m̂_J φ_I(X_J)
  msm.assign(n, 0.0);
  negativeMasses = 0;
  minMassIndex = -1;
  for (int I = 0; I < n; ++I) {
    for (int t = tOff[I]; t < tOff[I + 1]; ++t) msm[I] += mhat[tOwner[t]] * p.psi[tEdge[t]];
    if (msm[I] <= 0.0) ++negativeMasses;
    if (minMassIndex < 0 || msm[I] / mhat[I] < msm[minMassIndex] / mhat[minMassIndex]) minMassIndex = I;
  }
}

// Étape 7a : frottement de Coulomb au mur, sous forme d'IMPULSION sur le pas.
//   Le mur vient de donner l'impulsion normale m Δv_n (> 0). Coulomb borne
//   l'impulsion tangentielle par μ m Δv_n : on retire à la vitesse tangentielle
//   v_t au plus μ Δv_n (glissement), ou toute v_t si c'est assez (adhérence).
//   L'énergie retirée ½ m (|v_t|² − |v_t'|²) ≥ 0 est la dissipation par
//   frottement (comptée dans frictionWork). Aucun travail ne peut être créé.
static double coulombFriction(Vec& v, int ax, double dvn, double m, double mu, Vec& impulse) {
  if (mu <= 0.0 || dvn <= 0.0) return 0.0;
  Vec vt = v;
  vt[ax] = 0.0;
  const double vtn = vt.norm();
  if (vtn <= 0.0) return 0.0;
  const double dvt = std::min(vtn, mu * dvn); // réduction de |v_t|
  const Vec dv = -dvt / vtn * vt;
  v += dv;
  impulse += m * dv;
  return 0.5 * m * (vtn * vtn - (vtn - dvt) * (vtn - dvt));
}

void ExplicitDynamics::initState(ParticleSet& p) {
  const int n = p.size();
  // Vitesse initiale donnée = vitesse non lissée ET lissée (pour un champ
  // uniforme ou linéaire elles coïncident, car Σ_J ψ_I(X_J) = 1)
  vhat = p.v;
  if (scheme == DynScheme::MCSPG) {
    for (int I = 0; I < n; ++I) {
      Vec s = Vec::Zero();
      for (int t = tOff[I]; t < tOff[I + 1]; ++t) s += mhat[tOwner[t]] * p.psi[tEdge[t]] * vhat[tOwner[t]];
      if (p.bcType[I] == BC_FREE) p.v[I] = s / msm[I];
      else if (p.bcType[I] == BC_PARTIAL) // appui glissant : composantes libres lissées
        for (int d = 0; d < DIM; ++d)
          if (!p.imposed(I, d)) p.v[I][d] = s[d] / msm[I];
    }
  }
  eps.assign(n, VoigtVec::Zero());
  fint.assign(n, Vec::Zero());
  for (int i = 0; i < n; ++i) p.sigma[i].setZero();
  energy = Energies();
  steps = 0;
  wallImpulse.setZero();
  toolImpulse.setZero();
  toolForce.setZero();
  // Étape 5 : la référence du noyau est la configuration de départ
  Fr.assign(n, Mat::Identity());
  F0r.assign(n, Mat::Identity());
  Vr = p.V0;
  resets = 0;
  stepsSinceReset = 0;
  minDetF = minDetFtot = 1.0;
  maxDevF = 0.0;
  resetMomentumJump = 0.0;
  internalWork = 0.0;
  resetEnergyLoss = 0.0;
  externalWork = 0.0;
  resetSmoothedKineticJump = 0.0;
  // Étape 6 : variables internes de plasticité
  p.epsp.assign(n, 0.0);
  p.epspRate.assign(n, 0.0);
  p.T.assign(n, jc.Troom);
  rateFilt.assign(n, 0.0);
  plasticWork = 0.0;
  eInt.assign(n, 0.0);
  frictionWork = 0.0;
  contactLoss = 0.0;
  for (Tool& T : tools) T.reset();
  mechTime = thermalTime = 0.0;
  thermalSteps = 0;
  stepsSinceThermal = 0;
  // étape 7b : état des liens
  brokenPairs.clear();
  bondCount0.assign(n, 0);
  for (int K = 0; K < n; ++K) bondCount0[K] = p.off[K + 1] - p.off[K] - 1;
  brokenCount.assign(n, 0);
  bondsBroken = 0;
  bondResetPending = false;
  isolatedParticles = 0;
  p.damage.assign(n, 0.0);
  p.contact.assign(n, 0);
  p.contactEver.assign(n, 0);
  p.contactMask.assign(n, 0u);
  plasticPoints = 0;
  newtonItMax = 0;
  newtonCalls = newtonItSum = 0;
  newtonResMax = 0.0;
}

double ExplicitDynamics::volume(const ParticleSet& p, int K) const {
  if (kin == Kinematics::SMALL || Fr.empty()) return p.V0[K];
  return Fr[K].determinant() * Vr[K]; // V = det(F^r) V^r
}

// -----------------------------------------------------------------------------
// F_int_I = Σ_K B_I(X_K)ᵀ σ_K V_K  (rassemblé par I grâce à l'accès transposé :
// pas de conflit d'écriture entre fils OpenMP)
// -----------------------------------------------------------------------------
void ExplicitDynamics::internalForces(const ParticleSet& p) {
  const int n = p.size();
  std::vector<VoigtVec> sV(n); // σ_K V_K en Voigt
  for (int K = 0; K < n; ++K) {
    const Eigen::Matrix3d& s = p.sigma[K];
    VoigtVec v;
    if constexpr (DIM == 2) v << s(0, 0), s(1, 1), s(0, 1);
    else v << s(0, 0), s(1, 1), s(2, 2), s(1, 2), s(0, 2), s(0, 1);
    sV[K] = v * p.V0[K];
  }
  fint.assign(n, Vec::Zero());
  if (kin == Kinematics::LARGE) {
    // Grandes transformations (Pan 2019 éq. 16) :
    //   F_int_I = Σ_K V_K σ_K ∇_x Ψ_I(x_K),  ∇_x Ψ = (F^r_K)^-T ∇_{X^r} Ψ
    // On pré-calcule S_K = V_K σ_K (F^r_K)^-T (matrice DIM x DIM, [N m]) :
    // la contribution de K à I vaut alors S_K ∇_{X^r} Ψ_I(X^r_K).
    std::vector<Mat> SK(n);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int K = 0; K < n; ++K) {
      const Mat sig = p.sigma[K].topLeftCorner<DIM, DIM>();
      const double J = Fr[K].determinant();
      SK[K] = (J * Vr[K]) * sig * Fr[K].inverse().transpose();
    }
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int I = 0; I < n; ++I) {
      Vec f = Vec::Zero();
      for (int t = tOff[I]; t < tOff[I + 1]; ++t) f += SK[tOwner[t]] * p.dpsi[tEdge[t]];
      fint[I] = f;
    }
    return;
  }
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int I = 0; I < n; ++I) {
    Vec f = Vec::Zero();
    for (int t = tOff[I]; t < tOff[I + 1]; ++t) f += strainMatrix(testGrad[tEdge[t]]).transpose() * sV[tOwner[t]];
    fint[I] = f;
  }
}

// -----------------------------------------------------------------------------
// Étape 5 : mise à jour de la contrainte en grandes transformations
//   G_K   = Σ_J u̇_J ⊗ ∇_{X^r}Ψ_J(X^r_K)  = Ḟ^r  (vitesse lissée en MC-SPG)  [1/s]
//   F^{r,n+1/2} = F^r + Δt/2 G ,  L = G (F^{r,n+1/2})^-1                    [1/s]
//   D = sym L (taux de déformation), W = skw L (taux de rotation)
//   Q = (I - Δt/2 W)^-1 (I + Δt/2 W)    (rotation de Hughes-Winget, orthogonale)
//   σ* = Q σ Qᵀ  (on fait tourner la contrainte avec la matière : objectivité)
//   Δε = Δt D ,  σ^{n+1} = σ* + λ tr(Δε) I + 2 G Δε   (hypoélasticité, Jaumann)
//   F^r += Δt G
// Toujours en 3x3 : en 2D (déformations planes) D_zz = 0 mais σ_zz ≠ 0.
// -----------------------------------------------------------------------------
void ExplicitDynamics::updateStressLarge(ParticleSet& p, double dt) {
  const int n = p.size();
  const double E = mat.E, nu = mat.nu;
  const double lam = E * nu / ((1 + nu) * (1 - 2 * nu)); // λ de Lamé [Pa]
  const double mu = E / (2 * (1 + nu));                  // G, module de cisaillement [Pa]
  const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
  double work = 0, dmin = 1e30, dmax = 0, dtot = 1e30;
  double wp = 0, resMax = newtonResMax;
  int nPlast = 0, itMax = newtonItMax;
  long nCalls = 0, itSum = 0;
  const bool plastic = jc.enabled;
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static) reduction(+ : work, wp, nPlast, nCalls, itSum) \
    reduction(min : dmin, dtot) reduction(max : dmax, itMax, resMax)
#endif
  for (int K = 0; K < n; ++K) {
    Mat G = Mat::Zero();
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) G += p.v[p.nbr[e]] * p.dpsi[e].transpose();
    const Mat Fh = Fr[K] + 0.5 * dt * G;
    const Mat L = G * Fh.inverse();
    Eigen::Matrix3d L3 = Eigen::Matrix3d::Zero();
    L3.topLeftCorner<DIM, DIM>() = L;
    const Eigen::Matrix3d D = 0.5 * (L3 + L3.transpose());
    const Eigen::Matrix3d W = 0.5 * (L3 - L3.transpose());
    const Eigen::Matrix3d Q = (I3 - 0.5 * dt * W).inverse() * (I3 + 0.5 * dt * W);
    const Eigen::Matrix3d sStar = Q * p.sigma[K] * Q.transpose();
    const Eigen::Matrix3d de = dt * D;
    Eigen::Matrix3d sNew = sStar + lam * de.trace() * I3 + 2 * mu * de; // prédiction élastique
    // Étape 6 : retour radial J2 / Johnson-Cook (voir Plasticity.hpp)
    ReturnResult rr;
    if (plastic) {
      double rate = -1.0; // < 0 : ε̇p = Δ/Δt (PLASTIC)
      if (rateMeasure != RateMeasure::PLASTIC) {
        const Eigen::Matrix3d Dd = D - D.trace() / 3.0 * I3;
        rate = std::sqrt(2.0 / 3.0 * (Dd.array() * Dd.array()).sum()); // √(2/3 D':D') [1/s]
        if (rateMeasure == RateMeasure::TOTAL_FILTERED) {
          const double a = std::exp(-dt / rateFilterTau);
          rateFilt[K] = a * rateFilt[K] + (1 - a) * rate;
          rate = rateFilt[K];
        }
      }
      rr = radialReturn(jc, mu, p.epsp[K], p.T[K], dt, sNew, nullptr, 0, rate); // ne touche pas à tr σ
      if (rr.plastic) {
        ++nPlast;
        ++nCalls;
        itSum += rr.iterations;
        itMax = std::max(itMax, rr.iterations);
        resMax = std::max(resMax, rr.residual);
      }
    }
    // Étape 7a : pression par l'EOS de Mie-Grüneisen (fiche 07a). On garde le
    // déviateur (hypoélastique + retour radial) et on remplace la partie
    // sphérique : σ = s − p I, avec μ = ρ/ρ0 − 1 = 1/J − 1 (J = det F total en
    // fin de pas) et E = énergie interne par volume initial (valeur du début
    // du pas : explicite).
    const double Jend = (Fr[K] + dt * G).determinant() * F0r[K].determinant();
    if (eos.enabled) {
      const double pr = eos.pressure(1.0 / Jend - 1.0, eInt[K]);
      sNew = sNew - sNew.trace() / 3.0 * I3 - pr * I3;
    }
    // travail des efforts intérieurs sur le pas (règle du trapèze) [J]
    const double dW = Fh.determinant() * Vr[K] * 0.5 * ((sStar + sNew).array() * de.array()).sum();
    work += dW;
    eInt[K] += dW * F0r[K].determinant() / Vr[K]; // V0 = Vr / det F0r
    p.sigma[K] = sNew;
    // déformation "logarithmique" cumulée (Σ Δt D), pour l'affichage (Voigt, γ = 2ε)
    VoigtVec dv;
    if constexpr (DIM == 2) dv << de(0, 0), de(1, 1), 2 * de(0, 1);
    else dv << de(0, 0), de(1, 1), de(2, 2), 2 * de(1, 2), 2 * de(0, 2), 2 * de(0, 1);
    eps[K] += dv;
    Fr[K] += dt * G;
    const double J = Fr[K].determinant();
    p.rho[K] = mhat[K] / (J * Vr[K]); // ρ = m̂ / V (Pan éq. 19)
    if (plastic) {
      p.epspRate[K] = rr.dep / dt;
      if (rr.plastic) {
        p.epsp[K] += rr.dep;
        // énergie dissipée σy Δε̄p par unité de volume ; échauffement adiabatique
        // ΔT = β σy Δε̄p / (ρ c_p)  [K]  (ρ V = m̂ : la chaleur reste dans la particule)
        wp += J * Vr[K] * rr.sigy * rr.dep;
        p.T[K] += jc.beta * rr.sigy * rr.dep / (p.rho[K] * jc.cp);
      }
    }
    dmin = std::min(dmin, J);
    dtot = std::min(dtot, J * F0r[K].determinant());
    dmax = std::max(dmax, (Fr[K] - Mat::Identity()).norm());
  }
  internalWork += work;
  plasticWork += wp;
  plasticPoints = nPlast;
  newtonItMax = itMax;
  newtonCalls += nCalls;
  newtonItSum += itSum;
  newtonResMax = resMax;
  minDetF = dmin;
  maxDevF = dmax;
  minDetFtot = dtot;
}

// -----------------------------------------------------------------------------
// Étape 5 : recalcul du noyau ("lagrangien actualisé" par morceaux)
//   X^r <- x ; voisins, Ψ et ∇Ψ recalculés en X^r ; F0r <- F^r F0r ; V^r <- V ;
//   F^r <- I. Les contraintes restent sur les particules (rien à transporter).
//   Masses : m̂ est CONSTANTE ; la masse lissée m_I = Σ_J m̂_J φ_I(X_J) dépend des
//   φ, elle est donc recalculée, ainsi que la vitesse lissée u̇ = Σ ψ û̇ à partir
//   des û̇ conservées. La quantité de mouvement Σ_I m_I u̇_I = Σ_J m̂_J û̇_J est
//   conservée EXACTEMENT par cette opération (partition de l'unité).
// -----------------------------------------------------------------------------
void ExplicitDynamics::resetKernel(ParticleSet& p) {
  const int n = p.size();
  const double a0 = supportFactor * p.dx;
  Vec P0 = Vec::Zero(), P1 = Vec::Zero();
  double ref = 0, ekS0 = 0;
  const double ek0 = kineticEnergyHat(p);
  for (int I = 0; I < n; ++I) ekS0 += 0.5 * massOf(I) * p.v[I].squaredNorm(); // masses ANCIENNES
  for (int I = 0; I < n; ++I) {
    P0 += massOf(I) * p.v[I];
    ref += mhat[I] * vhat[I].norm();
  }
  for (int K = 0; K < n; ++K) {
    Vr[K] *= Fr[K].determinant();
    F0r[K] = Fr[K] * F0r[K];
    Fr[K].setIdentity();
  }
  p.Xr = p.x;
  if (adaptiveSupport) {
    // Support étiré par la déformation : dans une direction où la matière s'est
    // allongée d'un facteur λ, l'écart entre voisins vaut λ dx ; on garde d·λ dx
    // pour ne pas perdre de voisins (RK dégénéré). En compression on garde a0.
    p.supp.resize(n);
    for (int K = 0; K < n; ++K) {
      const Mat C = F0r[K] * F0r[K].transpose();
      const double lmax = std::sqrt(Eigen::SelfAdjointEigenSolver<Mat>(C, Eigen::EigenvaluesOnly).eigenvalues().maxCoeff());
      p.supp[K] = a0 * std::min(3.0, std::max(1.0, lmax));
    }
  } else {
    p.supp.clear();
  }
  buildNeighbors(p, a0);
  std::vector<char> strict; // étape 7b : particules ayant perdu des liens
  if (bonds.enabled) {
    removeBrokenBonds(p); // AVANT les fonctions de forme
    strict.assign(n, 0);
    for (int K = 0; K < n; ++K) {
      strict[K] = brokenCount[K] > 0 ? 1 : 0;
      // Débris : une particule qui a perdu des voisins (liens rompus, ou voisins partis
      // trop loin) et à qui il en reste moins de 2 (DIM + 1), elle comprise. Ses
      // gradients RK reposeraient sur 2 à 5 points : M est inversible, mais la
      // moindre erreur de position donne un ∇ψ énorme (copeau de fraisage, fiche 11 :
      // Δε = 0,9 en un pas, 4 J/m d'énergie créée). On la traite comme dégénérée
      // (Shepard, gradient nul) : elle suit ses voisins sans porter de déformation.
      // Les particules qui ont peu de voisins dès le départ (coins) ne sont pas touchées.
      const int nb = p.off[K + 1] - p.off[K];
      if (nb < 2 * (DIM + 1) && nb < bondCount0[K] + 1) strict[K] = 2;
    }
  }
  const RKStats st = computeRK(p, a0, bonds.enabled ? &strict : nullptr, bonds.rkRcondMin);
  rkDegenerateLast = st.degenerate;
  buildTransposeAndMasses(p);
  testGrad = p.dpsi;
  vciActive = false;
  if (scheme == DynScheme::MCSPG) {
    // Que faire de û̇ quand les φ/ψ changent ? (fiche 06 bis §1)
    //   KEEP    : on garde û̇ ; u̇ = Σ ψ_new û̇ change (la partie "cachée" de û̇
    //             devient soudain visible : sauts d'énergie de ±35 %).
    //   PROJECT : û̇ <- u̇_old, puis u̇_new = Σ ψ_new u̇_old : un LISSAGE DE PLUS
    //             du champ de vitesse à chaque recalcul (dissipatif).
    //   MATCH   : on cherche û̇ tel que Σ ψ_new û̇ = u̇_old (le champ de vitesse
    //             est inchangé par le recalcul) ; itérations de Richardson
    //             û̇ <- û̇ + (u̇_old − Σ ψ_new û̇), départ û̇ = u̇_old.
    // Dans les trois cas, P = Σ m̂ û̇ et L = Σ m̂ x × û̇ sont ensuite rétablis
    // par un petit mouvement de corps rigide (il ne déforme rien).
    auto to3 = [](const Vec& a) { Eigen::Vector3d r = Eigen::Vector3d::Zero(); r.head<DIM>() = a; return r; };
    Eigen::Vector3d Pb = Eigen::Vector3d::Zero(), Lb = Eigen::Vector3d::Zero(), xc = Eigen::Vector3d::Zero();
    double Mf = 0;
    for (int I = 0; I < n; ++I) {
      Pb += mhat[I] * to3(vhat[I]);
      Lb += mhat[I] * to3(p.x[I]).cross(to3(vhat[I]));
      if (p.bcType[I] == BC_FREE) {
        xc += mhat[I] * to3(p.x[I]);
        Mf += mhat[I];
      }
    }
    if (Mf > 0) xc /= Mf;
    auto gatherAll = [&](std::vector<Vec>& out) {
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int I = 0; I < n; ++I) {
        Vec s = Vec::Zero();
        for (int t = tOff[I]; t < tOff[I + 1]; ++t) s += mhat[tOwner[t]] * p.psi[tEdge[t]] * vhat[tOwner[t]];
        out[I] = s / msm[I];
      }
    };
    if (resetVelocity != ResetVelocity::KEEP) {
      const std::vector<Vec> vOld = p.v; // u̇ lissée avec les ANCIENS ψ
      for (int I = 0; I < n; ++I)
        if (p.bcType[I] == BC_FREE) vhat[I] = vOld[I];
      if (resetVelocity == ResetVelocity::MATCH) {
        std::vector<Vec> g(n);
        for (int it = 0; it < matchIterations; ++it) {
          gatherAll(g);
          double r2 = 0, v2 = 0;
          for (int I = 0; I < n; ++I)
            if (p.bcType[I] == BC_FREE) {
              vhat[I] += vOld[I] - g[I];
              r2 += mhat[I] * (vOld[I] - g[I]).squaredNorm();
              v2 += mhat[I] * vOld[I].squaredNorm();
            }
          matchResidual = v2 > 0 ? std::sqrt(r2 / v2) : 0.0; // écart relatif (avant cette correction)
        }
      }
      // rétablir P et L par un mouvement de corps rigide δv + ω × (x − xc)
      Eigen::Vector3d P1h = Eigen::Vector3d::Zero(), L1h = Eigen::Vector3d::Zero();
      Eigen::Matrix3d Iner = Eigen::Matrix3d::Zero();
      for (int I = 0; I < n; ++I) {
        P1h += mhat[I] * to3(vhat[I]);
        L1h += mhat[I] * to3(p.x[I]).cross(to3(vhat[I]));
        if (p.bcType[I] == BC_FREE) {
          const Eigen::Vector3d r = to3(p.x[I]) - xc;
          Iner += mhat[I] * (r.squaredNorm() * Eigen::Matrix3d::Identity() - r * r.transpose());
        }
      }
      const Eigen::Vector3d dP = Pb - P1h;
      const Eigen::Vector3d dL = (Lb - L1h) - xc.cross(dP);
      Eigen::Vector3d w = Eigen::Vector3d::Zero();
      if constexpr (DIM == 2) {
        if (Iner(2, 2) > 0) w[2] = dL[2] / Iner(2, 2);
      } else {
        w = Iner.ldlt().solve(dL);
      }
      if (Mf > 0)
        for (int I = 0; I < n; ++I)
          if (p.bcType[I] == BC_FREE) vhat[I] += (dP / Mf + w.cross(to3(p.x[I]) - xc)).head<DIM>();
    }
    std::vector<Vec> g(n);
    gatherAll(g);
    for (int I = 0; I < n; ++I)
      if (p.bcType[I] == BC_FREE) p.v[I] = g[I];
      else if (p.bcType[I] == BC_PARTIAL)
        for (int d = 0; d < DIM; ++d)
          if (!p.imposed(I, d)) p.v[I][d] = g[I][d];
  }
  double ekS1 = 0;
  for (int I = 0; I < n; ++I) ekS1 += 0.5 * massOf(I) * p.v[I].squaredNorm();
  resetSmoothedKineticJump += ekS1 - ekS0;
  for (int I = 0; I < n; ++I) P1 += massOf(I) * p.v[I];
  resetEnergyLoss += ek0 - kineticEnergyHat(p);
  if (ref > 0) resetMomentumJump = std::max(resetMomentumJump, (P1 - P0).norm() / ref);
  ++resets;
  stepsSinceReset = 0;
}

double ExplicitDynamics::stableTimeStep(const ParticleSet& p, double S) const {
  const double E = mat.E, nu = mat.nu;
  double M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu)); // module oedométrique [Pa]
  if (DIM == 2 && mat.planeStress) M = E / (1 - nu * nu);
  const double a0 = supportFactor * p.dx;
  double dt = 1e30;
  for (int K = 0; K < p.size(); ++K) {
    const double V = volume(p, K);
    const double rho = V > 0 ? mhat[K] / V : p.rho[K];
    const double c = std::sqrt(M / rho);
    // taille actuelle du support : rayon de référence étiré par F^r (plus petit étirement)
    double l = p.supportOf(K, a0);
    if (kin == Kinematics::LARGE && !Fr.empty()) {
      const Mat C = Fr[K].transpose() * Fr[K];
      l *= std::sqrt(std::max(1e-12, Eigen::SelfAdjointEigenSolver<Mat>(C, Eigen::EigenvaluesOnly).eigenvalues().minCoeff()));
    }
    dt = std::min(dt, S * l / c);
  }
  return dt;
}

// ε̇_K = Σ_J B_J(X_K) u̇_J (vitesses lissées en MC-SPG) ; σ += Δt C ε̇
void ExplicitDynamics::computeStressRate(ParticleSet& p, double dt) {
  const int n = p.size();
  const VoigtMat C = elasticityMatrix(mat);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int K = 0; K < n; ++K) {
    VoigtVec rate = VoigtVec::Zero();
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) rate += strainMatrix(p.dpsi[e]) * p.v[p.nbr[e]];
    eps[K] += dt * rate;
    const VoigtVec s = C * eps[K]; // élasticité linéaire : σ = C ε (= intégrale de C ε̇)
    p.sigma[K] = voigtToTensor(s, mat);
  }
}

// -----------------------------------------------------------------------------
void ExplicitDynamics::step(ParticleSet& p, double dt, const std::vector<Vec>* fext) {
  const int n = p.size();
  if ((int)vhat.size() != n) initState(p);
  // Au tout premier pas, la vitesse passe de t = 0 à t = Δt/2 : demi-pas
  const double dtv = (steps == 0) ? 0.5 * dt : dt;
  wallContacts = 0;

  // 1) Forces internes à t^n et accélérations ü = F / m
  internalForces(p);
  for (int I = 0; I < n; ++I) {
    Vec F = -fint[I];
    if (fext && (int)fext->size() == n) F += (*fext)[I];
    p.a[I] = (p.bcType[I] == BC_FREE) ? Vec(F / massOf(I)) : Vec(Vec::Zero());
    if (p.bcType[I] == BC_PARTIAL) { // appui glissant : libre sur les composantes non imposées
      p.a[I] = F / massOf(I);
      for (int d = 0; d < DIM; ++d)
        if (p.imposed(I, d)) p.a[I][d] = 0.0;
    }
  }

  // 2) Vitesses n-1/2 -> n+1/2
  const std::vector<Vec> vOld = p.v;
  auto applyBC = [&](std::vector<Vec>& v) {
    for (int I = 0; I < n; ++I) {
      if (p.bcType[I] == BC_FIXED) v[I].setZero();
      else if (p.bcType[I] == BC_VELOCITY) v[I] = p.bcValue[I];
      else if (p.bcType[I] == BC_PARTIAL)
        for (int d = 0; d < DIM; ++d)
          if ((p.bcMask[I] >> d) & 1) v[I][d] = p.bcValue[I][d];
    }
  };
  if (scheme == DynScheme::DNI) {
    for (int I = 0; I < n; ++I) p.v[I] += dtv * p.a[I];
    applyBC(p.v);
  } else {
    // (a) vitesse non lissée, "scatter" : û̇_I += Δt Σ_J φ_J(X_I) ü_J (éq. 30)
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int I = 0; I < n; ++I) {
      Vec s = Vec::Zero();
      for (int e = p.off[I]; e < p.off[I + 1]; ++e) s += p.psi[e] * p.a[p.nbr[e]];
      vhat[I] += dtv * s;
    }
    applyBC(vhat);
    // (a bis) Mur rigide en MC-SPG : la contrainte porte sur û̇, la variable qui
    //   porte la quantité de mouvement (P = Σ m̂ û̇), AVANT le lissage ; u̇ suit
    //   par le "gather". Voir le commentaire 2 bis) et la fiche 06 §5.
    if (wall.enabled || tool.enabled) wallOnVhat(p, dt);
    toolWorkStep = 0.0;
    if (!tools.empty()) toolsOnVhat(p, dt); // outils rigides (fiche 10)
    // (b) vitesse lissée, "gather" pondéré par la masse : u̇_I = Σ_J ψ_I(X_J) û̇_J (éq. 25)
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int I = 0; I < n; ++I) {
      Vec s = Vec::Zero();
      for (int t = tOff[I]; t < tOff[I + 1]; ++t) s += mhat[tOwner[t]] * p.psi[tEdge[t]] * vhat[tOwner[t]];
      p.v[I] = s / msm[I];
    }
    applyBC(p.v);
  }

  // 2 bis) Mur rigide (contact unilatéral sans frottement). Une particule
  //   libre qui, avec sa vitesse u̇^{n+1/2}, passerait sous le plan pendant
  //   le pas reçoit la vitesse normale qui l'y amène exactement :
  //     v_n = max(v_n, -(x_n - pos) / Δt)    (= 0 si elle est déjà sur le plan)
  //   C'est une condition limite en vitesse qui ne s'active qu'en compression :
  //   dès que la matière tire la particule vers le haut (onde réfléchie), elle
  //   décolle seule. IMPORTANT : c'est fait AVANT la mise à jour des positions
  //   et des déformations ; corrigé après coup (ancienne version dans
  //   Solver::step), le mur absorbait l'énergie de l'onde (fiche 04 §11).
  //   DNI : sur u̇ (ici). MC-SPG : sur û̇ seulement (wallOnVhat, plus haut).
  //   Imposer AUSSI u̇ en MC-SPG (version de l'étape 5) rendait u̇ incohérente
  //   avec û̇ : le mur CRÉAIT de l'énergie (+16 % en 38 µs sur la barre de
  //   Taylor plastique, fiche 06 §5).
  std::vector<char> held; // particule retenue par le mur à ce pas (DNI)
  if (wall.enabled && scheme == DynScheme::DNI) {
    held.assign(n, 0);
    const int ax = wall.axis;
    for (int I = 0; I < n; ++I) {
      if (p.bcType[I] != BC_FREE) continue;
      const double vmin = -(p.x[I][ax] - wall.pos) / dt; // vitesse qui pose la particule sur le plan
      if (p.v[I][ax] < vmin) {
        const double vb = p.v[I][ax];
        wallImpulse[ax] += mhat[I] * (vmin - vb); // impulsion = variation de Σ m û̇
        p.v[I][ax] = vmin;
        frictionWork += coulombFriction(p.v[I], ax, vmin - vb, mhat[I], wall.mu, wallImpulse);
        held[I] = 1;
        ++wallContacts;
      }
    }
  }

  // 2 ter) Travail extérieur de ce pas (bilan d'énergie, fiche 08 §8)
  {
    double w = 0.0;
    for (int I = 0; I < n; ++I) {
      if (p.bcType[I] == BC_VELOCITY) {
        // la condition annule la force F_I = −f_int + f_ext : elle exerce −F_I,
        // de puissance −F_I · v ; plus l'énergie cinétique qu'elle donne
        Vec F = -fint[I];
        if (fext && (int)fext->size() == n) F += (*fext)[I];
        w += -dt * F.dot(p.v[I]) + 0.5 * massOf(I) * (p.v[I].squaredNorm() - vOld[I].squaredNorm());
      } else if (p.bcType[I] == BC_PARTIAL) {
        // composantes imposées : comme une vitesse imposée ; libres : forces extérieures
        Vec F = -fint[I];
        if (fext && (int)fext->size() == n) F += (*fext)[I];
        for (int d = 0; d < DIM; ++d) {
          if (p.imposed(I, d))
            w += -dt * F[d] * p.v[I][d] + 0.5 * massOf(I) * (p.v[I][d] * p.v[I][d] - vOld[I][d] * vOld[I][d]);
          else if (fext && (int)fext->size() == n)
            w += dt * (*fext)[I][d] * p.v[I][d];
        }
      } else if (p.bcType[I] == BC_FREE && fext && (int)fext->size() == n) {
        w += dt * (*fext)[I].dot(p.v[I]); // pesanteur, forces et pressions imposées (fiche 09)
      }
    }
    if (tool.enabled && scheme == DynScheme::MCSPG) w += dt * toolForce[tool.axis] * tool.vel;
    w += toolWorkStep; // outils rigides (fiche 10) : Σ m̂ Δû̇ · v_outil
    externalWork += w;
  }

  // 3) Énergies à t^n : cinétique avec la vitesse moyenne (v^{n-1/2} + v^{n+1/2}) / 2,
  //    élastique avec ε^n, σ^n
  energy = Energies();
  for (int I = 0; I < n; ++I) {
    const Vec vm = (steps == 0) ? vOld[I] : Vec(0.5 * (vOld[I] + p.v[I]));
    energy.kinetic += 0.5 * massOf(I) * vm.squaredNorm();
    if (kin == Kinematics::SMALL) {
      const VoigtVec s = elasticityMatrix(mat) * eps[I];
      energy.strain += 0.5 * eps[I].dot(s) * p.V0[I];
    }
  }
  // grandes transformations : énergie interne = travail cumulé des efforts
  // intérieurs (en élasticité, c'est l'énergie élastique stockée)
  if (kin == Kinematics::LARGE) energy.strain = internalWork;

  // 4) Positions
  if (scheme == DynScheme::MCSPG && posUpdate == PositionUpdate::INTERPOLATED) {
    // Pan et al. 2019 : incrément des "coefficients" ΔU_J = Δt (u̇_J^{n-1/2} + Δt ü_J)
    // (éq. 23-24), puis position de la particule par interpolation (éq. 25).
    std::vector<Vec> dU(n);
    for (int J = 0; J < n; ++J)
      dU[J] = (!held.empty() && held[J]) ? Vec(dt * p.v[J]) : Vec(dt * (vOld[J] + dtv * p.a[J]));
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int I = 0; I < n; ++I) {
      if ((p.bcType[I] != BC_FREE && p.bcType[I] != BC_PARTIAL) || (!held.empty() && held[I])) {
        p.x[I] += dt * p.v[I]; // particule pilotée : sa vitesse imposée
        continue;
      }
      Vec s = Vec::Zero();
      for (int e = p.off[I]; e < p.off[I + 1]; ++e) s += p.psi[e] * dU[p.nbr[e]];
      if (p.bcType[I] == BC_PARTIAL) // composantes imposées : vitesse imposée
        for (int d = 0; d < DIM; ++d)
          if (p.imposed(I, d)) s[d] = dt * p.v[I][d];
      p.x[I] += s;
    }
  } else {
    // Wu et al. 2020 : u^{n+1} = u^n + Δt u̇^{n+1/2} (éq. 28)
    for (int I = 0; I < n; ++I) p.x[I] += dt * p.v[I];
  }

  // 4 bis) Mur en MC-SPG : û̇ respecte le mur, mais la position interpolée
  //   (Σ ψ ΔU) d'une particule voisine du mur peut le traverser de très peu.
  //   On la replace sur le plan (correction géométrique seule, comptée).
  wallPositionFixes = 0;
  if (tool.enabled) tool.pos += tool.vel * dt; // l'outil avance (position en fin de pas)
  auto fixPositions = [&](const RigidWall& w) {
    for (int I = 0; I < n; ++I)
      if (p.bcType[I] == BC_FREE && w.acts(p.x[I]) && w.gap(p.x[I]) < 0) {
        p.x[I][w.axis] = w.pos;
        ++wallPositionFixes;
      }
  };
  if (scheme == DynScheme::MCSPG) {
    if (wall.enabled) fixPositions(wall);
    if (tool.enabled) fixPositions(tool);
  }
  // Outils rigides (fiche 10) : l'outil bouge (fin de pas), puis une particule
  // libre qui serait dans l'outil est replacée sur sa surface : x <- x − φ n
  // (correction géométrique seule, comme pour le mur)
  int tk = 0;
  if (scheme == DynScheme::MCSPG)
    for (Tool& T : tools) {
      ++tk;
      T.pos += dt * T.V;
      T.angle += dt * T.W;
      T.fixes = 0;
      const double cut = T.depth > 0 ? T.depth : 1e30;
      for (int I = 0; I < n; ++I) {
        if (p.bcType[I] != BC_FREE && p.bcType[I] != BC_PARTIAL) continue;
        const double phi = T.sdf(p.x[I]);
        if (phi >= 0.0 || phi < -cut) continue;
        if (p.bcType[I] == BC_PARTIAL) { // composantes libres seulement
          const Vec nn = T.normal(p.x[I]);
          Vec nf = nn;
          for (int d = 0; d < DIM; ++d)
            if (p.imposed(I, d)) nf[d] = 0.0;
          const double nnf = nn.dot(nf);
          if (nnf < 1e-3) continue;
          T.maxPenetration = std::max(T.maxPenetration, -phi);
          p.x[I] -= (phi / nnf) * nf;
          ++T.fixes;
          p.markContact(I, tk);
          continue;
        }
        T.maxPenetration = std::max(T.maxPenetration, -phi);
        if (T.shape == ToolShape::Plane) {
          // plan : même opération que le mur (projection exacte sur le plan)
          p.x[I] -= phi * T.axis;
          for (int k = 0; k < DIM; ++k)
            if (std::abs(T.axis[k]) == 1.0) p.x[I][k] = T.pos[k];
        } else {
          p.x[I] -= phi * T.normal(p.x[I]);
        }
        ++T.fixes;
        p.markContact(I, tk);
      }
      wallPositionFixes += T.fixes;
    }

  // 5) Taux de déformation et contrainte à t^{n+1}
  if (kin == Kinematics::LARGE) {
    updateStressLarge(p, dt);
    // 6) Recalcul du noyau : périodique (smStep) ou forcé si la référence est
    //    trop loin (det F^r < resetDetMin : forte compression/dilatation ;
    //    ||F^r - I|| > resetDevMax : forte distorsion ou rotation)
    ++stepsSinceReset;
    if (bonds.enabled) checkBonds(p); // étape 7b
    if (stepsSinceReset >= smStep || minDetF < resetDetMin || maxDevF > resetDevMax || bondResetPending)
      resetKernel(p);
  } else {
    computeStressRate(p, dt);
  }
  ++steps;

  // 7) Étape 7c : conduction de la chaleur, couplage décalé (fiche 07c)
  mechTime += dt;
  if (conduction && kappa > 0.0 && kin == Kinematics::LARGE) {
    const double dtT = thermalStableStep(p);
    if (thermalEvery <= 0) {
      // schéma de Pan : le pas thermique (grand) part dès que t_θ + Δt_θ ≤ t_u
      while (thermalTime + dtT <= mechTime) {
        thermalStep(p, dtT);
        thermalTime += dtT;
      }
    } else if (++stepsSinceThermal >= thermalEvery) {
      stepsSinceThermal = 0;
      double rest = mechTime - thermalTime;
      const int nsub = std::max(1, int(std::ceil(rest / dtT)));
      for (int k = 0; k < nsub; ++k) thermalStep(p, rest / nsub);
      thermalTime = mechTime;
    }
  }
}

// -----------------------------------------------------------------------------
// Étape 7c : conduction de la chaleur (Pan et al. 2019, éq. 26-41)
// -----------------------------------------------------------------------------
double ExplicitDynamics::thermalStableStep(const ParticleSet& p) const {
  // Δt_θ ≤ S_θ min (ρ cp l² / (2κ)), l = taille du support (éq. 41)
  const double a0 = supportFactor * p.dx;
  double m = 1e30;
  for (int K = 0; K < p.size(); ++K) {
    const double l = p.supportOf(K, a0);
    m = std::min(m, p.rho[K] * jc.cp * l * l / (2.0 * kappa));
  }
  return thermalS * m;
}

double ExplicitDynamics::thermalEnergy(const ParticleSet& p) const {
  double e = 0;
  for (int J = 0; J < p.size(); ++J) e += mhat[J] * jc.cp * p.T[J];
  return e;
}

void ExplicitDynamics::thermalStep(ParticleSet& p, double dt) {
  const int n = p.size();
  for (size_t k = 0; k < fixedTIds.size(); ++k) p.T[fixedTIds[k]] = fixedTVal[k]; // T imposée (fiche 09)
  // (1) températures nodales lissées θ_I = Σ_J m̂_J ψ_I(X_J) θ̂_J / Σ_J m̂_J ψ_I(X_J)  (éq. 28)
  thetaNode.assign(n, 0.0);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int I = 0; I < n; ++I) {
    double s = 0;
    for (int t = tOff[I]; t < tOff[I + 1]; ++t) s += mhat[tOwner[t]] * p.psi[tEdge[t]] * p.T[tOwner[t]];
    thetaNode[I] = s / msm[I];
  }

  // (2) gradient en chaque particule k (éq. 29), en configuration ACTUELLE :
  //     ∇ₓθ = F^r⁻ᵀ Σ_J ∇ψ_J(X_k) θ_J ; puis flux intérieur (éq. 35, DNI) :
  //     R_I = Σ_k κ ∇ₓψ_I(X_k) · ∇ₓθ(X_k) V_k,  V_k = det F^r V^r (volume actuel)
  std::vector<double> R(n, 0.0);
  for (int k = 0; k < n; ++k) {
    const Mat FinvT = Fr[k].inverse().transpose();
    Vec g = Vec::Zero();
    for (int e = p.off[k]; e < p.off[k + 1]; ++e) g += p.dpsi[e] * thetaNode[p.nbr[e]];
    const Vec gx = FinvT * g;
    const double w = kappa * Fr[k].determinant() * Vr[k];
    for (int e = p.off[k]; e < p.off[k + 1]; ++e) R[p.nbr[e]] += w * (FinvT * p.dpsi[e]).dot(gx);
  }
  // (3) θ̇_I = −R_I / C_I, capacité lumpée C_I = Σ_k ψ_I(X_k) m̂_k cp = m_I cp (éq. 37-38)
  std::vector<double> rate(n);
  for (int I = 0; I < n; ++I) rate[I] = -R[I] / (msm[I] * jc.cp);

  // (4) θ̂_J += Δt Σ_I ψ_I(X_J) θ̇_I (éq. 39) : "scatter" comme pour la vitesse
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int J = 0; J < n; ++J) {
    double s = 0;
    for (int e = p.off[J]; e < p.off[J + 1]; ++e) s += p.psi[e] * rate[p.nbr[e]];
    p.T[J] += dt * s;
  }
  // T imposée : θ̂ remise à sa valeur (avant et après le pas). Essais (fiche 09
  // §6) : l'imposer aussi sur θ lissée, ou annuler le taux θ̇ des particules
  // pilotées, ne fait pas mieux (même erreur en O(dx), un peu plus grande).
  for (size_t k = 0; k < fixedTIds.size(); ++k) p.T[fixedTIds[k]] = fixedTVal[k];
  ++thermalSteps;
}

// -----------------------------------------------------------------------------
// Étape 7b : rupture par liens (fiche 07b)
//   checkBonds : à chaque pas, teste le critère sur les liens encore actifs.
//   Un lien rompu est marqué alive = 0 et sa paire est mémorisée pour
//   toujours ; le noyau sera recalculé à la fin du pas (bondResetPending).
//   removeBrokenBonds : après la recherche des voisins (recalcul), retire du
//   CSR toutes les paires mémorisées : les fonctions de forme sont ensuite
//   reconstruites SANS elles (partition de l'unité sur les voisins restants).
// -----------------------------------------------------------------------------
static inline uint64_t pairKey(int a, int b) {
  if (a > b) std::swap(a, b);
  return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

void ExplicitDynamics::checkBonds(ParticleSet& p) {
  const int n = p.size();
  const double FS = bonds.FS, s2 = bonds.stretch * bonds.stretch;
  for (int K = 0; K < n; ++K) {
    if (p.epsp[K] <= FS) {
      // (ε̄p_K + ε̄p_J)/2 > FS demande ε̄p_J > 2 FS − ε̄p_K : on ne teste que si possible
      // (les liens K-J avec J "plus plastique" seront vus depuis J)
      continue;
    }
    for (int e = p.off[K] + 1; e < p.off[K + 1]; ++e) {
      if (!p.alive[e]) continue;
      const int J = p.nbr[e];
      if (0.5 * (p.epsp[K] + p.epsp[J]) <= FS) continue;
      if (p.epsp[J] > FS && J < K) continue; // paire déjà testée depuis J
      const double L0 = (p.X0[K] - p.X0[J]).squaredNorm();
      const double L = (p.x[K] - p.x[J]).squaredNorm();
      if (L <= s2 * L0) continue;
      p.alive[e] = 0;
      if (brokenPairs.insert(pairKey(K, J)).second) {
        ++brokenCount[K];
        ++brokenCount[J];
        ++bondsBroken;
        bondResetPending = true;
      }
    }
  }
  for (int K = 0; K < n; ++K)
    p.damage[K] = bondCount0[K] > 0 ? std::min(1.0, double(brokenCount[K]) / bondCount0[K]) : 0.0;
}

void ExplicitDynamics::removeBrokenBonds(ParticleSet& p) {
  bondResetPending = false;
  const int n = p.size();
  std::vector<int> off(n + 1, 0), nbr;
  nbr.reserve(p.nbr.size());
  isolatedParticles = 0;
  for (int K = 0; K < n; ++K) {
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
      const int J = p.nbr[e];
      if (J != K && !brokenPairs.empty() && brokenPairs.count(pairKey(K, J))) continue;
      nbr.push_back(J);
    }
    off[K + 1] = int(nbr.size());
    if (off[K + 1] - off[K] == 1) ++isolatedParticles; // ne reste qu'elle-même
  }
  p.off.swap(off);
  p.nbr.swap(nbr);
  p.alive.assign(p.nbr.size(), 1);
}

// Mur rigide en MC-SPG, appliqué à û̇ (voir step, 2 bis) :
//   û̇_n = max(û̇_n, −(x_n − pos)/Δt) ; impulsion donnée par le mur Σ m̂ Δû̇.
void ExplicitDynamics::wallOnVhat(const ParticleSet& p, double dt) {
  // Un plan rigide (mur fixe ou outil mobile) : la vitesse normale relative
  // doit permettre de rester du bon côté à la fin du pas :
  //   sign·v_ax ≥ sign·vel − max(jeu, 0)/Δt
  auto apply = [&](const RigidWall& w, Vec& impulse, int& contacts) {
    const int ax = w.axis;
    for (int I = 0; I < p.size(); ++I) {
      if (p.bcType[I] != BC_FREE || !w.acts(p.x[I])) continue;
      // jeu >= 0 : une particule déjà (un peu) au-delà du plan n'est pas
      // renvoyée (sinon Δû̇ = +pénétration/Δt injecte de l'énergie)
      const double vmin = w.sign * w.vel - std::max(w.gap(p.x[I]), 0.0) / dt;
      const double vn = w.sign * vhat[I][ax];
      if (vn < vmin) {
        impulse[ax] += w.sign * mhat[I] * (vmin - vn);
        vhat[I][ax] += w.sign * (vmin - vn);
        frictionWork += coulombFriction(vhat[I], ax, vmin - vn, mhat[I], w.mu, impulse);
        ++contacts;
      }
    }
  };
  wallContacts = 0;
  if (wall.enabled) apply(wall, wallImpulse, wallContacts);
  if (tool.enabled) {
    const Vec before = toolImpulse;
    int c = 0;
    apply(tool, toolImpulse, c);
    toolForce = (toolImpulse - before) / dt;
  }
}

// Outils rigides (fiche 10 § 3), appliqués à û̇ comme le mur :
//   non-pénétration : n·û̇ ≥ n·v_outil − max(φ, 0)/Δt (la particule arrive au
//   plus SUR la surface en fin de pas) ; Coulomb sur la vitesse RELATIVE
//   tangentielle. Impulsion donnée à la matière Σ m̂ Δû̇ (P = Σ m̂ û̇ change
//   exactement de cette quantité), travail de l'outil Σ m̂ Δû̇ · v_outil,
//   énergie dissipée ½ m̂ (|v_rel|² − |v_rel'|²) ≥ 0 (dans le repère de l'outil).
void ExplicitDynamics::toolsOnVhat(ParticleSet& p, double dt) {
  const int n = p.size();
  std::fill(p.contact.begin(), p.contact.end(), 0); // contact de CE pas
  int tk = 0;
  for (Tool& T : tools) {
    ++tk; // numéro de l'outil (1, 2, ...)
    const Vec J0 = T.impulse;
    T.contacts = 0;
    const double cut = T.depth > 0 ? T.depth : 1e30;
    for (int I = 0; I < n; ++I) {
      if (p.bcType[I] != BC_FREE && p.bcType[I] != BC_PARTIAL) continue;
      const Vec& x = p.x[I];
      const double phi = T.sdf(x);
      // une particule à plus d'un dx de l'outil ne peut pas l'atteindre en un pas (CFL)
      if (phi > p.dx + dt * (T.V.norm() + std::abs(T.W) * T.reach()) || phi < -cut) continue;
      const Vec nn = T.normal(x);
      // appui glissant (plan de symétrie, fiche 09) : on ne corrige que les
      // composantes libres, selon la normale restreinte à ces composantes
      Vec nf = nn, free = Vec::Ones();
      if (p.bcType[I] == BC_PARTIAL)
        for (int d = 0; d < DIM; ++d)
          if (p.imposed(I, d)) nf[d] = 0.0, free[d] = 0.0;
      const double nnf = nn.dot(nf);
      if (nnf < 1e-3) continue; // l'outil pousse selon une composante imposée : la CL l'emporte
      const Vec vt = T.surfaceVelocity(x);
      const double vn = nn.dot(vhat[I]);
      const double vmin = nn.dot(vt) - std::max(phi, 0.0) / dt;
      if (vn >= vmin) continue;
      Vec v = vhat[I] + ((vmin - vn) / nnf) * nf; // composante normale corrigée
      double friction = 0.0;
      if (T.mu > 0) {
        // Coulomb : |Δv_t| <= μ Δv_n, opposé à la vitesse relative tangentielle
        // de û̇, SANS dépasser le glissement réel de la matière |u̇_t − v_outil,t|
        // (u̇ = vitesse lissée). Pourquoi ce second plafond ? û̇ porte des
        // oscillations d'une particule à l'autre que le lissage efface ; quand
        // l'outil pousse fort, μ Δv_n dépasse ces oscillations et le Coulomb
        // « pur » les annule à chaque pas (adhérence sur û̇) : l'oscillation
        // croît alors d'un pas sur l'autre jusqu'à l'explosion (coupe de
        // l'Al 6061, fiche 11). Plafonné par le glissement réel, le frottement
        // reste dissipatif et ne freine que ce qui glisse vraiment.
        Vec vr = v - vt;
        Vec vrt = vr - nn.dot(vr) * nn; // vitesse relative tangentielle (û̇)
        vrt = vrt.cwiseProduct(free);
        const double vtn = vrt.norm();
        Vec slip = p.v[I] - vt;          // glissement de la matière (u̇)
        slip -= nn.dot(slip) * nn;
        slip = slip.cwiseProduct(free);
        if (vtn > 0) {
          const double dvt = std::min({vtn, slip.norm(), T.mu * (vmin - vn)});
          v -= dvt / vtn * vrt;
          // énergie dissipée = impulsion de frottement × vitesse de glissement
          // de la matière (u̇, celle du bilan ½ Σ m u̇²)
          friction = mhat[I] * dvt * std::max(0.0, slip.dot(vrt) / vtn);
        }
      }
      const Vec dv = v - vhat[I];
      const double m = mhat[I];
      vhat[I] = v;
      T.impulse += m * dv;
      const Vec r = x - T.pos;
      if constexpr (DIM == 2) T.angImpulse[2] += m * (r[0] * dv[1] - r[1] * dv[0]);
      else T.angImpulse += m * Eigen::Vector3d(r[0], r[1], r[DIM - 1]).cross(Eigen::Vector3d(dv[0], dv[1], dv[DIM - 1]));
      const double w = m * dv.dot(vt);
      T.work += w;
      toolWorkStep += w;
      T.loss += friction;
      contactLoss += friction;
      ++T.contacts;
      p.markContact(I, tk);
    }
    T.force = (T.impulse - J0) / dt;
  }
}

double ExplicitDynamics::criticalTimeStep(const ParticleSet& p, double rho0) const {
  const double E = mat.E, nu = mat.nu;
  double M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu)); // module oedométrique [Pa]
  if (DIM == 2 && mat.planeStress) M = E / (1 - nu * nu);
  const double c = std::sqrt(M / rho0); // vitesse des ondes de compression [m/s]
  return p.dx / c;
}

double ExplicitDynamics::kineticEnergyHat(const ParticleSet& p) const {
  double e = 0;
  for (int I = 0; I < p.size(); ++I)
    e += 0.5 * mhat[I] * ((scheme == DynScheme::MCSPG) ? vhat[I] : p.v[I]).squaredNorm();
  return e;
}

double ExplicitDynamics::totalMass() const {
  double s = 0;
  for (int i = 0; i < (int)mhat.size(); ++i) s += massOf(i);
  return s;
}

Vec ExplicitDynamics::linearMomentum(const ParticleSet& p) const {
  // Quantité de mouvement "physique" : vitesse lissée × masse lissée en MC-SPG
  // (= Σ m̂ û̇ exactement, éq. 23), vitesse × m̂ en DNI
  Vec P = Vec::Zero();
  for (int i = 0; i < p.size(); ++i) P += massOf(i) * p.v[i];
  return P;
}

Eigen::Vector3d ExplicitDynamics::angularMomentum(const ParticleSet& p) const {
  Eigen::Vector3d L = Eigen::Vector3d::Zero();
  for (int i = 0; i < p.size(); ++i) {
    Eigen::Vector3d x = Eigen::Vector3d::Zero(), v = Eigen::Vector3d::Zero();
    x.head<DIM>() = p.x[i];
    v.head<DIM>() = p.v[i];
    L += massOf(i) * x.cross(v);
  }
  return L;
}

double ExplicitDynamics::principalStrain(int K) const {
  const VoigtVec& e = eps[K];
  // tenseur symétrique (γ = 2 ε pour les cisaillements, voir Elasticity.hpp)
  Eigen::Matrix<double, DIM, DIM> T;
  if constexpr (DIM == 2) {
    T << e[0], 0.5 * e[2], 0.5 * e[2], e[1];
  } else {
    T << e[0], 0.5 * e[5], 0.5 * e[4], 0.5 * e[5], e[1], 0.5 * e[3], 0.5 * e[4], 0.5 * e[3], e[2];
  }
  const auto ev = Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, DIM, DIM>>(T, Eigen::EigenvaluesOnly).eigenvalues();
  return ev.cwiseAbs().maxCoeff();
}

double ExplicitDynamics::maxPrincipalStrain(int* where) const {
  double m = 0;
  int w = -1;
  for (int K = 0; K < (int)eps.size(); ++K) {
    const double e = principalStrain(K);
    if (e > m) { m = e; w = K; }
  }
  if (where) *where = w;
  return m;
}

double oscillationIndex(const ParticleSet& p, const std::vector<Vec>& f) {
  double num = 0, den = 0;
  for (int K = 0; K < p.size(); ++K) {
    Vec Pf = Vec::Zero();
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) Pf += p.psi[e] * f[p.nbr[e]];
    num += (f[K] - Pf).squaredNorm();
    den += f[K].squaredNorm();
  }
  return den > 0 ? std::sqrt(num / den) : 0.0;
}
