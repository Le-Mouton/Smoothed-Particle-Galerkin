// =============================================================================
// gui/TabSetup.cpp — onglets Géométrie, Matériau, Conditions & contact, Méthode
//
// Ces onglets modifient le cas S.cas. Les réglages qui changent les particules
// (géométrie, conditions limites, d, ρ0) ne prennent effet qu'en reconstruisant
// le solveur : bouton « Appliquer (regenerer) ». Les autres sont recopiés dans
// le solveur au premier pas (syncSettings, App.cpp).
// =============================================================================
#include "gui/App.hpp"

namespace gui {

namespace {

// Bouton commun : reconstruit le solveur à partir du cas (buildSolver)
void applyButton(const char* what) {
  if (ImGui::Button("Appliquer (regenerer)")) generate();
  ImGui::SameLine();
  ImGui::TextDisabled("(%s : pris en compte en regenerant)", what);
}

const char* kAxisOrNone[4] = {"aucun", "x", "y", "z"};

// Combo d'un axe (−1 autorisé si allowNone)
bool axisCombo(const char* label, int& axis, bool allowNone = false) {
  if (!allowNone) return ImGui::Combo(label, &axis, kAxisNames, DIM);
  int k = axis + 1;
  const bool ch = ImGui::Combo(label, &k, kAxisOrNone, DIM + 1);
  axis = k - 1;
  return ch;
}

} // namespace

// -----------------------------------------------------------------------------
void tabGeometry() {
  GeometryParams& g = S.cas.geom;
  const char* shapes[3] = {shapeName(Shape::Box), shapeName(Shape::Cylinder), shapeName(Shape::TaylorBar)};
  int s = static_cast<int>(g.shape);
  if (ImGui::Combo("Forme", &s, shapes, 3)) g.shape = static_cast<Shape>(s);
  if (g.shape == Shape::Box) {
    ImGui::InputDouble("Lx [m]", &g.Lx, 0, 0, "%.4g");
    ImGui::InputDouble("Ly [m]", &g.Ly, 0, 0, "%.4g");
    if (DIM == 3) ImGui::InputDouble("Lz [m]", &g.Lz, 0, 0, "%.4g");
  } else {
    ImGui::InputDouble("Rayon R [m]", &g.R, 0, 0, "%.4g");
    if (!(g.shape == Shape::Cylinder && DIM == 2)) ImGui::InputDouble("Longueur H [m]", &g.H, 0, 0, "%.4g");
    ImGui::TextDisabled("(axe de la barre = dernier axe : %s)", kAxisNames[DIM - 1]);
  }
  ImGui::InputDouble("dx [m]", &g.dx, 0, 0, "%.4g");
  helpMarker("Espacement des particules. Diviser dx par 2 multiplie le nombre de particules par 4 (2D) ou 8 (3D)\n"
             "et le nombre de pas par 2.");
  ImGui::InputDouble("dz axe [m] (0 = dx)", &g.dzAxis, 0, 0, "%.4g");
  ImGui::Checkbox("Grille perturbee (+-0.3 dx)", &g.random);
  ImGui::Checkbox("Symetrie : mur remplace par la barre miroir", &S.cas.method.mirrorWall);
  helpMarker("Choc symetrique de deux barres : equivaut EXACTEMENT a un mur rigide sans frottement\n"
             "(2 fois plus de particules). Demande un mur actif (Conditions & contact).");
  if (S.cas.method.mirrorWall && !S.cas.bc.wall)
    ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Symetrie sans effet : aucun mur actif");
  applyButton("geometrie");

  const ParticleSet& p = solver.p;
  ImGui::Separator();
  ImGui::Text("Particules : %d   liens : %d", p.size(), static_cast<int>(p.nbr.size()));
  if (p.size() > 0) ImGui::Text("Voisins moyens : %.1f (elle-meme comprise)", double(p.nbr.size()) / p.size());
  const RKStats& rk = solver.rk;
  if (p.size() > 0) {
    ImGui::Text("RK : %d particule(s) degeneree(s)", rk.degenerate);
    if (rk.degenerate > 0) {
      ImGui::SameLine();
      ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "-> augmenter d (onglet Methode)");
    }
    ImGui::Text("RK : |somme Psi - 1| max = %.1e", rk.maxSumPsiErr);
    ImGui::Text("RK : erreur repro. lineaire max = %.1e dx", rk.maxLinErr);
  }
}

// -----------------------------------------------------------------------------
void tabMaterial() {
  if (ImGui::BeginCombo("Materiau de base",
                        S.matIndex >= 0 ? S.presets[S.matIndex].name.c_str() : S.cas.mat.name.c_str())) {
    for (int k = 0; k < (int)S.presets.size(); ++k)
      if (ImGui::Selectable(S.presets[k].name.c_str(), k == S.matIndex)) {
        S.matIndex = k;
        const bool plastic = S.cas.mat.plastic;
        S.cas.mat = S.presets[k];
        S.cas.mat.plastic = plastic; // la plasticité reste un choix explicite
      }
    ImGui::EndCombo();
  }
  Material& m = S.cas.mat;
  ImGui::InputDouble("rho0 [kg/m3]", &m.rho0, 0, 0, "%.4g");
  ImGui::InputDouble("E [Pa]", &m.E, 0, 0, "%.4g");
  ImGui::InputDouble("nu [-]", &m.nu, 0, 0, "%.3g");
  ImGui::Text("c = %.0f m/s (vitesse des ondes)", m.waveSpeed());

  ImGui::SeparatorText("Plasticite (etape 6)");
  ImGui::Checkbox("Plasticite J2 + Johnson-Cook", &m.plastic);
  helpMarker("Sans plasticite, le materiau reste elastique quelle que soit la deformation :\n"
             "les bases cuivre/aluminium sont ELASTIQUES tant que cette case n'est pas cochee.");
  if (m.plastic && S.cas.method.kin != Kinematics::LARGE)
    ImGui::TextColored(ImVec4(1, 0.6f, 0.2f, 1), "(active seulement en grandes transformations)");
  if (m.plastic) {
    ImGui::TextUnformatted("(A + B ep^n)(1 + C ln ep*)(1 - T*^m)");
    ImGui::InputDouble("A [Pa]", &m.A, 0, 0, "%.4g");
    ImGui::InputDouble("B [Pa]", &m.B, 0, 0, "%.4g");
    ImGui::InputDouble("n [-]", &m.n, 0, 0, "%.3g");
    ImGui::InputDouble("C [-]", &m.C, 0, 0, "%.3g");
    ImGui::InputDouble("m [-]", &m.m, 0, 0, "%.3g");
    ImGui::InputDouble("eps0 point [1/s]", &m.epdot0, 0, 0, "%.3g");
    ImGui::InputDouble("Tfusion [K]", &m.Tmelt, 0, 0, "%.4g");
    ImGui::InputDouble("Tamb [K]", &m.Troom, 0, 0, "%.4g");
    ImGui::InputDouble("cp [J/(kg K)]", &m.cp, 0, 0, "%.4g");
    ImGui::InputDouble("beta (Taylor-Quinney)", &m.beta, 0, 0, "%.3g");
    ImGui::Text("sigma_y(0) = %.1f MPa", m.yield(0, 1, m.Troom) / 1e6);
  }

  ImGui::SeparatorText("Pression (etape 7a)");
  ImGui::Checkbox("EOS Mie-Gruneisen", &m.eosGruneisen);
  if (m.eosGruneisen) {
    ImGui::InputDouble("C0 EOS [m/s]", &m.eosC0, 0, 0, "%.4g");
    ImGui::InputDouble("S1 [-]", &m.eosS1, 0, 0, "%.4g");
    ImGui::InputDouble("Gamma0 [-]", &m.eosGamma0, 0, 0, "%.3g");
    ImGui::InputDouble("a (EOS) [-]", &m.eosA, 0, 0, "%.3g");
  }

  ImGui::SeparatorText("Rupture par liens (etape 7b)");
  ImGui::Checkbox("Rupture", &S.cas.physics.bondFailure);
  if (S.cas.physics.bondFailure) {
    ImGui::InputDouble("FS : eps_p moyenne critique", &S.cas.physics.bondFS, 0, 0, "%.3g");
    ImGui::InputDouble("STRETCH : allongement critique", &S.cas.physics.bondStretch, 0, 0, "%.3g");
    if (!m.plastic)
      ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Sans plasticite, aucun lien ne cassera (critere eps_p > FS)");
  }

  ImGui::SeparatorText("Conduction de la chaleur (etape 7c)");
  ImGui::Checkbox("Conduction", &S.cas.physics.conduction);
  if (S.cas.physics.conduction) {
    ImGui::InputDouble("kappa [W/(m K)]", &m.kappa, 0, 0, "%.4g");
    ImGui::InputInt("pas thermique tous les N pas (0 = Pan)", &S.cas.physics.thermalEvery);
  }
  ImGui::Separator();
  ImGui::TextDisabled("(pris en compte au 1er pas ; rho0 : regenerer)");
  applyButton("rho0");
}

// -----------------------------------------------------------------------------
void tabConditions() {
  ConditionsParams& b = S.cas.bc;
  ImGui::SeparatorText("Conditions limites par tranche");
  ImGui::TextDisabled("Tranche = particules a moins de 'epaisseur' du bord min (ou max) selon l'axe");
  int del = -1;
  for (size_t k = 0; k < b.rules.size(); ++k) {
    BCRule& r = b.rules[k];
    ImGui::PushID(int(k));
    char head[96];
    std::snprintf(head, sizeof head, "CL %d : %s %s, %s###cl", int(k + 1), kAxisNames[r.axis], r.side ? "max" : "min",
                  r.kind == BC_FIXED ? "encastree" : r.kind == BC_VELOCITY ? "vitesse imposee" : "libre");
    if (ImGui::TreeNode(head)) {
      ImGui::Combo("Axe", &r.axis, kAxisNames, DIM);
      const char* sides[2] = {"cote min", "cote max"};
      ImGui::Combo("Cote", &r.side, sides, 2);
      ImGui::InputDouble("Epaisseur [nombre de dx]", &r.tolDx, 0, 0, "%.3g");
      if (r.tolDx <= 0) ImGui::InputDouble("Epaisseur [m] (0 : une couche)", &r.tol, 0, 0, "%.4g");
      const char* kinds[3] = {"libre", "encastre (v = 0)", "vitesse imposee"};
      ImGui::Combo("Type", &r.kind, kinds, 3);
      if (r.kind == BC_VELOCITY) {
        inputVec("v imposee [m/s]", r.vel);
        ImGui::InputDouble("Montee en vitesse t_rampe [s]", &r.tRamp, 0, 0, "%.3e");
        helpMarker("0 : vitesse imposee d'un coup (choc, concentration de contrainte au bord de la zone).\n"
                   "> 0 : la vitesse monte de 0 a v en t_rampe (profil 1 - cos, sans a-coup).");
      }
      if (ImGui::Button("Supprimer cette CL")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) b.rules.erase(b.rules.begin() + del);
  if (ImGui::Button("Ajouter une CL")) {
    BCRule r;
    r.tolDx = 1.5;
    b.rules.push_back(r);
  }

  ImGui::SeparatorText("Conditions initiales");
  inputVec("v initiale [m/s]", b.v0);
  axisCombo("profil lineaire de v selon", b.v0LinearAxis, true);
  if (b.v0LinearAxis >= 0) ImGui::InputDouble("amplitude du profil [m/s]", &b.v0LinearAmp, 0, 0, "%.4g");
  ImGui::InputDouble("T initiale [K] (0 : T ambiante)", &b.T0, 0, 0, "%.4g");
  inputVec("gravite [m/s2]", b.gravity);

  ImGui::SeparatorText("Mur rigide (impact)");
  ImGui::Checkbox("Mur actif", &b.wall);
  if (b.wall) {
    ImGui::Combo("Axe du mur", &b.wallAxis, kAxisNames, DIM);
    ImGui::InputDouble("Position du mur [m]", &b.wallPos, 0, 0, "%.4g");
    ImGui::InputDouble("Frottement mu (Coulomb, etape 7a)", &b.wallMu, 0, 0, "%.3g");
  }

  ImGui::SeparatorText("Outil rigide mobile (coupe, etape 7b)");
  RigidWall& t = b.tool;
  ImGui::Checkbox("Outil actif", &t.enabled);
  if (t.enabled) {
    if (S.cas.method.scheme != DynScheme::MCSPG)
      ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "L'outil demande le schema MC-SPG");
    axisCombo("Axe de l'outil", t.axis);
    ImGui::InputDouble("Sens (+1 / -1)", &t.sign, 0, 0, "%.0f");
    ImGui::InputDouble("Position initiale [m]", &t.pos, 0, 0, "%.4g");
    ImGui::InputDouble("Vitesse [m/s]", &t.vel, 0, 0, "%.4g");
    ImGui::InputDouble("Montee en vitesse t_rampe [s]##outil", &t.tRamp, 0, 0, "%.3e");
    axisCombo("N'agit que si coord >", t.limAxis, true);
    if (t.limAxis >= 0) ImGui::InputDouble("limite [m]", &t.limMin, 0, 0, "%.4g");
    ImGui::InputDouble("Profondeur d'action [m]", &t.depth, 0, 0, "%.4g");
    ImGui::InputDouble("Frottement mu##outil", &t.mu, 0, 0, "%.3g");
    if (solver.stepCount > 0)
      ImGui::Text("Force de l'outil : %.4g N%s", solver.dyn.toolForce[t.axis], DIM == 2 ? "/m" : "");
  }
  ImGui::Separator();
  tabRegions();
  ImGui::Separator();
  tabTools();
  if (!SIM.busy()) updateToolMeshes(); // l'outil suit ses réglages tout de suite
  ImGui::Separator();
  applyButton("CL, v initiale");
}

// -----------------------------------------------------------------------------
// Combinaisons instables connues (fiches 04 et 05) : "" si la méthode est sûre
std::string unstableCombination() {
  const MethodParams& m = S.cas.method;
  if (S.cas.run.thermalOnly || S.cas.run.analysis != Analysis::Dynamics) return "";
  if (m.scheme == DynScheme::DNI && m.kin == Kinematics::LARGE)
    return "DNI + grandes transformations : INSTABLE (recalculs du noyau sans vitesse lissee, fiche 05 §6)";
  if (m.useVCI) return "VCI en dynamique : rigidite non symetrique, instable sur grille irreguliere (fiche 04)";
  if (m.autoDt && m.cflS > 0.6) return "S > 0.6 : pas de temps trop grand, la barre de Taylor explose (fiche 05 §6)";
  return "";
}

void tabMethod() {
  MethodParams& m = S.cas.method;
  const bool locked = solver.stepCount > 0;
  if (locked) {
    ImGui::TextColored(ImVec4(0.4f, 0.8f, 1, 1), "Methode figee pendant le calcul : Reinitialiser pour la changer");
    ImGui::BeginDisabled();
  }
  int sch = static_cast<int>(m.scheme);
  const char* schemes[2] = {"DNI (sans stabilisation)", "MC-SPG (vitesse lissee)"};
  if (ImGui::Combo("Schema", &sch, schemes, 2)) m.scheme = static_cast<DynScheme>(sch);
  int kin = static_cast<int>(m.kin);
  const char* kins[2] = {"petites deformations (etape 4)", "grandes transformations (etape 5)"};
  if (ImGui::Combo("Cinematique", &kin, kins, 2)) m.kin = static_cast<Kinematics>(kin);
  ImGui::InputDouble("d (support a = d dx)", &m.supportFactor, 0, 0, "%.3g");
  helpMarker("Rayon du support des fonctions de forme en nombre de dx (Pan 2019 : 1.8). Regenerer pour appliquer.");
  if (m.kin == Kinematics::LARGE) {
    ImGui::InputInt("SMSTEP (recalcul du noyau)", &m.smStep);
    m.smStep = std::max(1, m.smStep);
  }
  ImGui::Checkbox("dt automatique (Pan 2019 eq. 41)", &m.autoDt);
  if (m.autoDt) {
    ImGui::InputDouble("S : dt = S x support / c", &m.cflS, 0, 0, "%.2f");
    ImGui::Text("dt = %.3e s", solver.stableTimeStep());
  } else {
    ImGui::InputDouble("dt / dt critique (dx/c)", &m.dtFactor, 0, 0, "%.3g");
    ImGui::Text("dt = %.3e s", m.dtFactor * solver.criticalTimeStep());
  }

  if (ImGui::TreeNode("Avance")) {
    if (m.scheme == DynScheme::MCSPG) {
      int pu = static_cast<int>(m.posUpdate);
      const char* pus[2] = {"positions : vitesse lissee (2020)", "positions : interpolees (2019)"};
      if (ImGui::Combo("Positions", &pu, pus, 2)) m.posUpdate = static_cast<PositionUpdate>(pu);
    }
    int rv = static_cast<int>(m.resetVelocity);
    const char* rvs[3] = {"KEEP", "PROJECT", "MATCH (defaut)"};
    if (ImGui::Combo("Vitesse au recalcul", &rv, rvs, 3)) m.resetVelocity = static_cast<ResetVelocity>(rv);
    ImGui::InputInt("Iterations MATCH", &m.matchIterations);
    using RM = ExplicitDynamics::RateMeasure;
    int rm = static_cast<int>(m.rateMeasure);
    const char* rms[3] = {"totale", "totale filtree", "plastique (defaut)"};
    if (ImGui::Combo("Vitesse de deformation (JC)", &rm, rms, 3)) m.rateMeasure = static_cast<RM>(rm);
    ImGui::InputDouble("tau du filtre [s]", &m.rateFilterTau, 0, 0, "%.3g");
    ImGui::Checkbox("Support boite (LS-DYNA)", &m.boxSupport);
    ImGui::Checkbox("VCI (correction d'integration)", &m.useVCI);
    ImGui::TreePop();
  }
  if (locked) ImGui::EndDisabled();

  const std::string bad = unstableCombination();
  if (!bad.empty()) {
    ImGui::PushTextWrapPos(0);
    ImGui::TextColored(ImVec4(1, 0.3f, 0.3f, 1), "%s", bad.c_str());
    ImGui::PopTextWrapPos();
    ImGui::Checkbox("Mode expert : autoriser quand meme", &S.expert);
  }
}

} // namespace gui
