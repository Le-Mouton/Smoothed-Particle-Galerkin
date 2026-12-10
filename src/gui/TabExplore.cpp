// =============================================================================
// gui/TabExplore.cpp — onglet « Explorer la méthode » : les outils pédagogiques
// des étapes 1 à 3 (fonctions de forme, lissage, élasticité statique, spectre)
// =============================================================================
#include "gui/App.hpp"

namespace gui {

void panelSmoothing() {
  if (!ImGui::CollapsingHeader("Lissage SPG (etape 2)", ImGuiTreeNodeFlags_DefaultOpen)) return;
  SmoothingOperator& sm = solver.smooth; // raccourci
  ImGui::TextWrapped("u = A u~ avec A = P P : deux moyennes successives par les Psi.");
  ImGui::Text("Non-zeros par ligne : P %.1f   A %.1f", sm.nnzPerRowP(), sm.nnzPerRowA());

  int meth = static_cast<int>(sm.method);
  const char* methods[3] = {SmoothingOperator::methodName(SmoothingOperator::Method::LU_P),
                            SmoothingOperator::methodName(SmoothingOperator::Method::BiCGSTAB_P),
                            SmoothingOperator::methodName(SmoothingOperator::Method::LU_A)};
  if (ImGui::Combo("Solveur", &meth, methods, 3)) sm.method = static_cast<SmoothingOperator::Method>(meth);
  if (ImGui::Button("Preparer le solveur")) {
    sm.factorize();
    computeLumpedMass(solver.p, sm);
    addRKQuantities();
  }
  ImGui::Text("Construction P, A : %.1f ms", sm.tBuild);
  ImGui::Text("Factorisation / preparation : %.1f ms %s", sm.tFactor, sm.ok ? "" : "(ECHEC)");
  ImGui::Text("Derniere resolution : %.1f ms", sm.tSolve);
  if (sm.method == SmoothingOperator::Method::BiCGSTAB_P) {
    ImGui::SameLine();
    ImGui::Text("(%d it.)", sm.lastIterations);
  }

  ImGui::Separator();
  const char* fields[3] = {"sinus lisse", "damier", "onde lambda = 2 dx (x)"};
  ImGui::Combo("Champ test", &S.smoothField, fields, 3);
  if (ImGui::Button("Afficher u, P u, A u, A^-1 u") && solver.p.size() > 0) {
    showSmoothingTest(polyscope::getPointCloud(kCloud), S.smoothField);
    S.message = "Champs 'lissage : ...' ajoutes (fenetre particules)";
  }
}

// =============================================================================
//  Élasticité statique (étape 3) : nuage de particules SÉPARÉ de la simulation
//  (grille de noeuds, bords compris), pour comparer DNI et SPG.
// =============================================================================
struct ElastGui {
  int caseId = 1;        // 0 = patch test (carré), 1 = poutre de Timoshenko (2D), 2 = carré libre (modes)
  int form = 1;          // Formulation : 0 DNI, 1 SPG, 2 SPG-grad
  float d = 1.5f;        // support a = d dx
  int ny = 9;            // particules sur la hauteur (poutre) ou sur un côté (carré)
  bool random = false;   // particules intérieures perturbées de ±0.3 dx
  bool dniGeneralized = true; // spectre DNI en coefficients Ũ (code explicite "classique")
  float E = 70e9f, nu = 0.3f;

  ParticleSet p;
  SmoothingOperator S;
  StaticProblem pb;
  ElasticMaterial mat;
  TimoshenkoBeam beam;
  Mat G = Mat::Zero(); // patch test : u = u0 + G X
  Vec u0 = Vec::Zero();
  StaticResult R;
  Spectrum sp;
  bool haveSpectrum = false;
  int mode = 0;          // n° du mode affiché (0 = 1er mode non rigide)
  float modeAmp = 0.05f; // amplitude d'affichage du mode, en fraction de la taille de la pièce
  double size = 1.0;     // taille caractéristique de la pièce [m]
  bool dirty = true;     // paramètres changés depuis la dernière construction
  std::string info;
};
ElastGui EG;
const char* kElastCloud = "elasticite";
const char* kModeCloud = "mode propre";

const char* elastCaseNames[3] = {"Patch test (carre, u lineaire au bord)", "Poutre de Timoshenko (2D)",
                                 "Carre libre (modes propres)"};

// Construit le nuage du cas choisi + voisins + RK + lissage + masse
void elastBuild() {
  ElastGui& g = EG;
  g.dirty = false;
  g.haveSpectrum = false;
  g.R = StaticResult();
  g.mat.E = g.E;
  g.mat.nu = g.nu;
  g.mat.planeStress = false;
  const double rho0 = 2700.0;
  if (g.caseId == 1 && DIM == 2) {
    // Poutre 48 x 12 mm en aluminium, effort P = 1000 N par m d'épaisseur
    g.beam.L = 48e-3;
    g.beam.D = 12e-3;
    g.beam.E = g.E;
    g.beam.nu = g.nu;
    g.beam.P = 1000.0;
    g.beam.build(std::max(g.ny, 3), g.random, rho0, g.p, g.pb);
    g.mat = g.beam.material();
    g.size = g.beam.L;
  } else {
    g.size = 10e-3; // carré (cube) de 10 mm
    int n[DIM];
    for (int c = 0; c < DIM; ++c) n[c] = std::max(g.ny, 3);
    makeNodeGrid(Vec::Zero(), Vec::Constant(g.size), n, g.random, rho0, g.p);
    g.pb = StaticProblem();
    if (g.caseId == 0) {
      // u = u0 + G X imposé sur tout le bord (G : petit gradient constant)
      g.G.setZero();
      g.G(0, 0) = 2e-3;
      g.G(0, 1) = 3e-3;
      g.G(1, 0) = 1.5e-3;
      g.G(1, 1) = -2.5e-3;
      g.u0.setConstant(1e-6);
      for (int i = 0; i < g.p.size(); ++i) {
        bool bd = false;
        for (int c = 0; c < DIM; ++c)
          bd = bd || g.p.X0[i][c] < 1e-12 || g.p.X0[i][c] > g.size * (1 - 1e-12);
        if (!bd) continue;
        const Vec ue = g.u0 + g.G * g.p.X0[i];
        for (int c = 0; c < DIM; ++c) g.pb.fixed.push_back({i, c, ue[c]});
      }
    }
  }
  buildNeighbors(g.p, g.d * g.p.dx);
  computeRK(g.p, g.d * g.p.dx);
  g.S.method = SmoothingOperator::Method::LU_P; // petits nuages : LU exacte
  g.S.build(g.p);
  computeLumpedMass(g.p, g.S);
  polyscope::removeStructure(kElastCloud, false);
  polyscope::removeStructure(kModeCloud, false);
  auto* c = registerCloud(kElastCloud, toMatrix(g.p.X0));
  c->setPointRadius(0.35 * g.p.dx, false);
  if (polyscope::hasPointCloud(kCloud)) polyscope::getPointCloud(kCloud)->setEnabled(false);
  g.info = std::to_string(g.p.size()) + " particules, " + std::to_string(g.pb.fixed.size()) +
           " ddl imposes, dx = " + std::to_string(g.p.dx * 1e3) + " mm";
}

// Solution exacte du cas (si connue) en X
bool elastExact(const Vec& X, Vec& u, VoigtVec& s) {
  const ElastGui& g = EG;
  if (g.caseId == 1 && DIM == 2) {
    u = g.beam.u(X);
    s = g.beam.sigma(X);
    return true;
  }
  if (g.caseId == 0) {
    u = g.u0 + g.G * X;
    VoigtVec e = VoigtVec::Zero();
    if constexpr (DIM == 2) e << g.G(0, 0), g.G(1, 1), g.G(0, 1) + g.G(1, 0);
    else e << g.G(0, 0), g.G(1, 1), g.G(2, 2), g.G(1, 2) + g.G(2, 1), g.G(0, 2) + g.G(2, 0), g.G(0, 1) + g.G(1, 0);
    s = elasticityMatrix(g.mat) * e;
    return true;
  }
  return false;
}

// Ajoute à un nuage les champs d'une solution statique ; positions déformées
// X + k u (k choisi pour que le plus grand déplacement vaille 5 % de la pièce)
void elastShowSolution(polyscope::PointCloud* c, const StaticResult& R) {
  const ElastGui& g = EG;
  const int n = g.p.size();
  double umax = 1e-300;
  for (const Vec& u : R.u) umax = std::max(umax, u.norm());
  const double k = 0.05 * g.size / umax;
  std::vector<Vec> X(n);
  std::vector<double> sxx(n), vm(n), un(n), err(n);
  double uexMax = 1e-300;
  for (int i = 0; i < n; ++i) {
    Vec ue;
    VoigtVec se;
    if (elastExact(g.p.X0[i], ue, se)) uexMax = std::max(uexMax, ue.norm());
  }
  bool exact = false;
  for (int i = 0; i < n; ++i) {
    X[i] = g.p.X0[i] + k * R.u[i];
    sxx[i] = R.stress[i][0];
    vm[i] = vonMises(voigtToTensor(R.stress[i], g.mat));
    un[i] = R.u[i].norm();
    Vec ue;
    VoigtVec se;
    exact = elastExact(g.p.X0[i], ue, se);
    err[i] = exact ? (R.u[i] - ue).norm() / uexMax : 0.0;
  }
  if constexpr (DIM == 2) c->updatePointPositions2D(toMatrix(X));
  else c->updatePointPositions(toMatrix(X));
  c->setEnabled(true);
  c->addScalarQuantity("sigma_xx [Pa]", sxx)->setColorMap("coolwarm")->setEnabled(true);
  c->addScalarQuantity("von Mises [Pa]", vm);
  c->addScalarQuantity("|u| [m]", un);
  if (exact) c->addScalarQuantity("|u - u_exact| / max|u_exact|", err);
}

void elastSolve() {
  ElastGui& g = EG;
  if (g.dirty || g.p.size() == 0) elastBuild();
  if (g.caseId == 2 || (g.caseId == 1 && DIM == 3)) {
    S.message = (g.caseId == 2) ? "Carre libre : pas de probleme statique (aucun appui). Utiliser 'Spectre'."
                                : "Poutre de Timoshenko : 2D seulement (spg2d).";
    return;
  }
  g.R = solveStatic(g.p, g.S, g.mat, static_cast<Formulation>(g.form), g.pb);
  if (!g.R.ok) {
    S.message = "Elasticite : " + g.R.message;
    return;
  }
  elastShowSolution(polyscope::getPointCloud(kElastCloud), g.R);
  // erreurs globales si solution exacte connue
  double eu2 = 0, nu2 = 0, es = 0, smax = 1e-300;
  for (int i = 0; i < g.p.size(); ++i) {
    Vec ue;
    VoigtVec se;
    if (!elastExact(g.p.X0[i], ue, se)) break;
    eu2 += g.p.V0[i] * (g.R.u[i] - ue).squaredNorm();
    nu2 += g.p.V0[i] * ue.squaredNorm();
    es = std::max(es, (g.R.stress[i] - se).norm());
    smax = std::max(smax, se.norm());
  }
  char buf[256];
  std::snprintf(buf, sizeof buf, "%s : assemblage %.0f ms, resolution %.0f ms ; erreur L2 u %.2e ; max|ds|/max|s| %.2e",
                formulationName(static_cast<Formulation>(g.form)), g.R.tAssemble, g.R.tSolve,
                nu2 > 0 ? std::sqrt(eu2 / nu2) : 0.0, es / smax);
  S.message = buf;
}

// Affiche le mode n° k (non rigide) : positions X + amp * taille * φ / max|φ|
void elastShowMode() {
  ElastGui& g = EG;
  if (!g.haveSpectrum) return;
  const int nRigid = (DIM == 2) ? 3 : 6, nd = (int)g.sp.omega2.size();
  g.mode = std::clamp(g.mode, 0, nd - nRigid - 1);
  const int k = nRigid + g.mode;
  const Eigen::VectorXd phi = g.sp.modes.col(k) / g.sp.modes.col(k).cwiseAbs().maxCoeff();
  const int n = g.p.size();
  std::vector<Vec> X(n);
  std::vector<double> px(n), pn(n);
  for (int i = 0; i < n; ++i) {
    const Vec f = phi.segment<DIM>(DIM * i);
    X[i] = g.p.X0[i] + g.modeAmp * g.size * f;
    px[i] = f[0];
    pn[i] = f.norm();
  }
  auto* c = registerCloud(kModeCloud, toMatrix(X));
  c->setPointRadius(0.35 * g.p.dx, false);
  c->addScalarQuantity("phi_x", px)->setColorMap("coolwarm")->setMapRange({-1.0, 1.0})->setEnabled(true);
  c->addScalarQuantity("|phi|", pn);
  if (polyscope::hasPointCloud(kElastCloud)) polyscope::getPointCloud(kElastCloud)->setEnabled(false);
}

void elastSpectrum() {
  ElastGui& g = EG;
  if (g.dirty || g.p.size() == 0) elastBuild();
  if (DIM * g.p.size() > 2500) {
    S.message = "Spectre : nuage trop gros pour un calcul dense (DIM N > 2500). Reduire n.";
    return;
  }
  const Formulation f = static_cast<Formulation>(g.form);
  g.sp = computeSpectrum(g.p, g.S, g.mat, f, f == Formulation::DNI && g.dniGeneralized);
  g.haveSpectrum = true;
  g.mode = 0;
  elastShowMode();
  char buf[160];
  std::snprintf(buf, sizeof buf, "Spectre %s : %d valeurs propres nulles (attendu %d)", formulationName(f), g.sp.nZero,
                DIM == 2 ? 3 : 6);
  S.message = buf;
}

void panelElasticity() {
  if (!ImGui::CollapsingHeader("Elasticite statique (etape 3)")) return;
  ElastGui& g = EG;
  ImGui::TextWrapped("Nuage separe (grille de noeuds). DNI : K U~ = f, deplacement u^ = P U~. "
                     "SPG (art. eq. 34) : meme K, deplacement u = A U~.");
  bool rebuild = ImGui::Combo("Cas", &g.caseId, elastCaseNames, 3);
  const char* forms[3] = {"DNI", "SPG (article)", "SPG-grad (variante)"};
  ImGui::Combo("Formulation", &g.form, forms, 3);
  rebuild |= ImGui::SliderFloat("d (a = d dx)", &g.d, 1.2f, 3.0f, "%.2f");
  rebuild |= ImGui::InputInt(g.caseId == 1 ? "n sur la hauteur" : "n par cote", &g.ny);
  rebuild |= ImGui::Checkbox("Grille perturbee (+-0.3 dx)", &g.random);
  rebuild |= ImGui::InputFloat("E [Pa]", &g.E, 0, 0, "%.3g");
  rebuild |= ImGui::InputFloat("nu [-]", &g.nu, 0, 0, "%.3f");
  g.ny = std::clamp(g.ny, 3, 200);
  if (g.caseId == 1 && DIM == 3) ImGui::TextColored({1, 0.5f, 0.3f, 1}, "Poutre : 2D seulement (utiliser spg2d)");
  if (rebuild) g.dirty = true; // reconstruit au prochain clic
  if (ImGui::Button("Construire")) elastBuild();
  ImGui::SameLine();
  if (ImGui::Button("Resoudre")) elastSolve();
  ImGui::SameLine();
  if (ImGui::Button("Spectre")) elastSpectrum();
  ImGui::Checkbox("Spectre DNI en coefficients U~ (masse rho0 V0)", &g.dniGeneralized);
  ImGui::TextDisabled("%s", g.info.c_str());
  if (g.haveSpectrum) {
    const int nRigid = (DIM == 2) ? 3 : 6, nd = (int)g.sp.omega2.size();
    bool ch = ImGui::SliderInt("Mode (1 = 1er non rigide)", &g.mode, 0, std::min(nd - nRigid - 1, 200));
    ch |= ImGui::SliderFloat("Amplitude", &g.modeAmp, 0.0f, 0.2f);
    if (ch) elastShowMode();
    const int k = nRigid + g.mode;
    ImGui::Text("w2 / w2(1er mode) = %.3g   w2 / w2max = %.3g", g.sp.omega2[k] / g.sp.omega2[nRigid],
                g.sp.omega2[k] / g.sp.omega2.maxCoeff());
    ImGui::Text("oscillation ||phi - P phi|| / ||phi|| = %.2f %s", g.sp.osc[k],
                g.sp.checkerLike(k) ? "(mode en damier !)" : "");
    ImGui::TextDisabled("(damier parfait : %.2f)", g.sp.oscChecker);
  }
}

void panelView() {
  if (!ImGui::CollapsingHeader("Fonctions de forme : voisins et Psi (etape 1)", ImGuiTreeNodeFlags_DefaultOpen)) return;
  ImGui::TextWrapped("Les champs (|u|, von Mises, epsp, damage, bcType, vitesse, controles RK) "
                     "s'activent dans la fenetre 'particules' a gauche.");
  bool changed = ImGui::Checkbox("Voisins de la particule, colores par Psi_J", &S.showNeighbors);
  changed |= ImGui::InputInt("Particule n.", &S.picked);
  ImGui::TextDisabled("(ou clic sur une particule)");
  if (changed) updateNeighborView();
}


// Onglet « Explorer la méthode »
void tabExplore() {
  ImGui::TextWrapped("Outils pedagogiques des etapes 1 a 3. Les deux premiers travaillent sur le nuage du cas "
                     "en cours (onglet Cas), l'elasticite statique sur son propre petit nuage.");
  // (l'onglet Validation peut calculer dans son fil : le noyau est partagé, on
  // prend le verrou des calculs et on remet les réglages du cas de l'interface)
  std::lock_guard<std::mutex> lk(computeMutex());
  applyKernelGlobals(SIM.cas);
  panelView();
  panelSmoothing();
  panelElasticity();
}

} // namespace gui
