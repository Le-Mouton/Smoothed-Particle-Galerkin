// =============================================================================
//  main.cpp — interface graphique (Polyscope + Dear ImGui)
//
//  Polyscope gère la fenêtre et l'affichage 3D ; à chaque image il appelle
//  notre fonction callback(), dans laquelle on dessine les panneaux ImGui
//  et on fait avancer la simulation.
//
//  Options de ligne de commande (tests automatiques) :
//    --batch            : sans fenêtre, barre de Taylor + 200 pas + export VTK
//    --demo <image.png> : avec fenêtre, idem puis capture d'écran et sortie
//    --demo-psi / --demo-lissage / --demo-elasticite <image.png> : figures des étapes 1, 2, 3
//    --check-elasticite : exécute le panneau "Elasticite statique" sur tous les cas (contrôle)
// =============================================================================
#include "Config.hpp"
#include "Elasticity.hpp"
#include "Geometry.hpp"
#include "Material.hpp"
#include "Neighbors.hpp"
#include "Solver.hpp"
#include "VtkWriter.hpp"

#include "imgui.h"
#include "polyscope/pick.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

// Une règle de condition limite : "toutes les particules telles que
// coord[axis] < min + tol (ou > max - tol) reçoivent le type kind"
struct BCRule {
  int axis = 0;
  int side = 0;      // 0 = côté min, 1 = côté max
  double tol = 0.0;  // épaisseur de la tranche sélectionnée [m]
  int kind = BC_FIXED;
  Vec vel = Vec::Zero(); // vitesse imposée (si kind == BC_VELOCITY) [m/s]
};

// Tout l'état de l'interface
struct AppState {
  GeometryParams geom;

  std::vector<Material> presets = materialPresets();
  int matIndex = 1;
  Material mat = presets[1];

  // Conditions limites
  BCRule newRule;                 // règle en cours d'édition
  std::vector<BCRule> rules;      // règles appliquées (rejouées à la réinitialisation)
  Vec v0 = Vec::Zero();           // vitesse initiale des particules libres [m/s]

  // Simulation
  double dt = 1e-8;      // pas de temps [s]
  double tFinal = 80e-6; // temps final [s]
  int stepsPerFrame = 20;
  bool running = false;

  // Sortie
  bool autoExport = true;
  double outputInterval = 5e-6; // [s]
  double nextOutput = 0.0;      // prochain instant d'export [s]

  // Visualisation
  bool showNeighbors = false;
  int picked = 0;
  int smoothField = 1; // champ test du panneau "Lissage SPG" (1 = damier)

  std::string message; // dernier message affiché en bas
};

AppState S;
Solver solver;
VtkSeries series;
const char* kCloud = "particules";
const char* kAxisNames[3] = {"x", "y", "z"};

// -----------------------------------------------------------------------------
// Conversion vers les matrices N x DIM attendues par Polyscope
// -----------------------------------------------------------------------------
Eigen::MatrixXd toMatrix(const std::vector<Vec>& v) {
  Eigen::MatrixXd M(v.size(), DIM);
  for (size_t i = 0; i < v.size(); ++i) M.row(i) = v[i].transpose();
  return M;
}

polyscope::PointCloud* registerCloud(const std::string& name, const Eigen::MatrixXd& P) {
  if constexpr (DIM == 2) return polyscope::registerPointCloud2D(name, P);
  else return polyscope::registerPointCloud(name, P);
}

// Dessine les voisins J de la particule K, colorés par Psi_J(X_K) : on voit
// la "cloche" de la fonction de forme, symétrique à l'intérieur, déformée
// (et parfois négative) près d'un bord à cause de la correction RK.
void showPsi(const std::string& name, int K) {
  const ParticleSet& p = solver.p;
  if (K < 0 || K >= p.size() || p.psi.size() != p.nbr.size()) return;
  std::vector<Vec> nb;
  std::vector<double> w;
  for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
    nb.push_back(p.x[p.nbr[e]]);
    w.push_back(p.psi[e]);
  }
  auto* c = registerCloud(name, toMatrix(nb));
  c->setPointRadius(0.6 * p.dx, false); // un peu plus gros : dessiné par-dessus les particules
  c->addScalarQuantity("Psi_J(X_K)", w)->setEnabled(true);
}

// Affiche (ou cache) les voisins de la particule S.picked
void updateNeighborView() {
  polyscope::removeStructure("voisins (Psi_J)", false);
  if (!S.showNeighbors) return;
  showPsi("voisins (Psi_J)", S.picked);
}

// Champs de contrôle des fonctions de forme (configuration de référence) :
// calculés une fois après la génération.
void addRKQuantities() {
  const ParticleSet& p = solver.p;
  if (p.size() == 0) return;
  std::vector<double> sumPsi, linErr, deg(p.size());
  checkRK(p, solver.rk, &sumPsi, &linErr);
  for (int i = 0; i < p.size(); ++i) deg[i] = p.rkDegenerate[i];
  polyscope::PointCloud* cloud = polyscope::getPointCloud(kCloud);
  cloud->addScalarQuantity("RK : somme Psi", sumPsi);
  cloud->addScalarQuantity("RK : erreur repro. lineaire [dx]", linErr);
  cloud->addScalarQuantity("RK : degeneree", deg, polyscope::DataType::CATEGORICAL);

  // Étape 2 : masse diagonale de SPG rapportée à la masse "brute" rho0 V0
  // (= 1 à l'intérieur d'une grille régulière, ≠ 1 près des bords)
  std::vector<double> mr(p.size());
  for (int i = 0; i < p.size(); ++i) mr[i] = p.mRS[i] / (p.rho[i] * p.V0[i]);
  cloud->addScalarQuantity("SPG : m_RS / (rho0 V0)", mr);
}

// -----------------------------------------------------------------------------
// Étape 2 : champ test pour voir l'effet du lissage
//   0 = sinus lisse sin(pi x / Lx), 1 = damier (-1)^(i+j(+k)), 2 = onde λ = 2 dx selon x
// Valeurs en unités de dx (amplitude 1).
// -----------------------------------------------------------------------------
Eigen::VectorXd smoothingTestField(int kind) {
  const ParticleSet& p = solver.p;
  Eigen::VectorXd u(p.size());
  Vec lo = p.X0[0], hi = p.X0[0];
  for (const Vec& X : p.X0) {
    lo = lo.cwiseMin(X);
    hi = hi.cwiseMax(X);
  }
  for (int i = 0; i < p.size(); ++i) {
    const Vec r = (p.X0[i] - lo) / p.dx; // position en nombre de dx depuis le coin
    if (kind == 0) {
      const double L = (hi[0] - lo[0]) + p.dx;
      u[i] = std::sin(M_PI * (p.X0[i][0] - lo[0] + 0.5 * p.dx) / L);
    } else if (kind == 1) {
      int s = 0;
      for (int c = 0; c < DIM; ++c) s += static_cast<int>(std::lround(r[c]));
      u[i] = (s % 2 == 0) ? 1.0 : -1.0;
    } else {
      u[i] = (std::lround(r[0]) % 2 == 0) ? 1.0 : -1.0;
    }
  }
  return u;
}

// Ajoute u, P u et A u (et A⁻¹ u) sur le nuage 'cloud', même échelle de couleurs
void showSmoothingTest(polyscope::PointCloud* cloud, int kind) {
  SmoothingOperator& S = solver.smooth;
  if (!S.ok || cloud == nullptr) return;
  const Eigen::VectorXd u = smoothingTestField(kind);
  const Eigen::VectorXd Pu = S.P * u, Au = S.A * u, Ainv = S.solveA(u);
  auto add = [&](const char* name, const Eigen::VectorXd& f) {
    std::vector<double> v(f.data(), f.data() + f.size());
    cloud->addScalarQuantity(name, v)->setColorMap("coolwarm")->setMapRange({-1.0, 1.0});
  };
  add("lissage : u [dx]", u);
  add("lissage : P u [dx]", Pu);
  add("lissage : A u [dx]", Au);
  add("lissage : A^-1 u [dx]", Ainv);
}

// Met à jour positions et champs affichés
void updateView() {
  const ParticleSet& p = solver.p;
  const int n = p.size();
  if (n == 0) return;

  polyscope::PointCloud* cloud = polyscope::getPointCloud(kCloud);
  const Eigen::MatrixXd X = toMatrix(p.x);
  if constexpr (DIM == 2) cloud->updatePointPositions2D(X);
  else cloud->updatePointPositions(X);

  std::vector<double> u(n), vm(n), bc(n);
  for (int i = 0; i < n; ++i) {
    u[i] = (p.x[i] - p.X0[i]).norm();
    vm[i] = vonMises(p.sigma[i]);
    bc[i] = p.bcType[i];
  }
  // Ré-ajouter une quantité du même nom la remplace (l'état affiché/caché est conservé)
  cloud->addScalarQuantity("|u| deplacement [m]", u);
  cloud->addScalarQuantity("von Mises [Pa]", vm);
  cloud->addScalarQuantity("epsp [-]", p.epsp);
  cloud->addScalarQuantity("damage [-]", p.damage);
  cloud->addScalarQuantity("bcType", bc, polyscope::DataType::CATEGORICAL);
  if constexpr (DIM == 2) cloud->addVectorQuantity2D("vitesse [m/s]", toMatrix(p.v));
  else cloud->addVectorQuantity("vitesse [m/s]", toMatrix(p.v));

  if (S.showNeighbors) updateNeighborView();
}

// Applique une règle de CL aux particules
void applyRule(const BCRule& r) {
  ParticleSet& p = solver.p;
  if (p.size() == 0) return;
  double lo = p.X0[0][r.axis], hi = lo;
  for (const Vec& X : p.X0) {
    lo = std::min(lo, X[r.axis]);
    hi = std::max(hi, X[r.axis]);
  }
  int count = 0;
  for (int i = 0; i < p.size(); ++i) {
    const double c = p.X0[i][r.axis];
    const bool sel = (r.side == 0) ? (c < lo + r.tol) : (c > hi - r.tol);
    if (!sel) continue;
    p.bcType[i] = static_cast<uint8_t>(r.kind);
    p.bcValue[i] = (r.kind == BC_VELOCITY) ? r.vel : Vec::Zero();
    if (r.kind == BC_FIXED) p.v[i].setZero();
    if (r.kind == BC_VELOCITY) p.v[i] = r.vel;
    ++count;
  }
  S.message = std::to_string(count) + " particules selectionnees pour la CL";
}

// Vitesse initiale pour toutes les particules libres
void applyInitialVelocity() {
  ParticleSet& p = solver.p;
  for (int i = 0; i < p.size(); ++i)
    if (p.bcType[i] == BC_FREE) p.v[i] = S.v0;
}

// Génère la géométrie, applique CL + vitesse initiale, prépare le solveur
void generate() {
  S.running = false;
  generateParticles(S.geom, S.mat.rho0, solver.p);
  solver.mat = S.mat;
  solver.init();
  for (const BCRule& r : S.rules) applyRule(r);
  applyInitialVelocity();
  series.reset();
  S.nextOutput = 0.0;
  if (S.picked >= solver.p.size()) S.picked = 0;

  polyscope::removeStructure(kCloud, false);
  if (solver.p.size() > 0) {
    auto* cloud = registerCloud(kCloud, toMatrix(solver.p.x));
    cloud->setPointRadius(0.5 * solver.p.dx, false); // rayon = dx/2 (particules jointives)
    updateView();
    addRKQuantities();
  }
  updateNeighborView();
  S.message = std::to_string(solver.p.size()) + " particules generees";
}

void exportNow() {
  const std::string path = series.write(solver.p, solver.time);
  S.message = path.empty() ? "ERREUR d'ecriture VTK" : ("Export : " + path);
}

// Fait avancer la simulation de nSteps pas (avec exports automatiques)
void advance(int nSteps) {
  for (int k = 0; k < nSteps && solver.time < S.tFinal; ++k) {
    if (S.autoExport && solver.time >= S.nextOutput - 1e-3 * S.dt) {
      exportNow();
      S.nextOutput += S.outputInterval;
    }
    solver.step(S.dt);
  }
  if (solver.time >= S.tFinal) {
    S.running = false;
    if (S.autoExport) exportNow(); // état final
  }
}

// Préréglage "barre de Taylor" (essai classique Johnson & Cook 1983 :
// cuivre, L = 25.4 mm, D = 7.6 mm, v = 190 m/s contre un mur rigide)
void taylorPreset() {
  S.geom.shape = Shape::TaylorBar;
  S.geom.R = 3.8e-3;
  S.geom.H = 25.4e-3;
  S.geom.dx = (DIM == 3) ? 0.5e-3 : 0.25e-3;
  S.matIndex = 1;
  S.mat = S.presets[1];
  S.rules.clear();
  S.v0.setZero();
  S.v0[DIM - 1] = -190.0;
  solver.gravity.setZero();
  solver.wallEnabled = true;
  solver.wallAxis = DIM - 1;
  solver.wallPos = 0.0;
  S.tFinal = 80e-6;
  generate();
  S.dt = 0.3 * solver.criticalTimeStep();
}

// Petit utilitaire : saisie d'un vecteur Vec
bool inputVec(const char* label, Vec& v, const char* fmt = "%.4g") {
  return ImGui::InputScalarN(label, ImGuiDataType_Double, v.data(), DIM, nullptr, nullptr, fmt);
}

// -----------------------------------------------------------------------------
// Les panneaux de l'interface
// -----------------------------------------------------------------------------
void panelGeometry() {
  if (!ImGui::CollapsingHeader("Geometrie", ImGuiTreeNodeFlags_DefaultOpen)) return;
  const char* shapes[3] = {shapeName(Shape::Box), shapeName(Shape::Cylinder), shapeName(Shape::TaylorBar)};
  int s = static_cast<int>(S.geom.shape);
  if (ImGui::Combo("Forme", &s, shapes, 3)) S.geom.shape = static_cast<Shape>(s);
  ImGui::Checkbox("Random grid", &S.geom.random);

  if (S.geom.shape == Shape::Box) {
    ImGui::InputDouble("Lx [m]", &S.geom.Lx, 0, 0, "%.4g");
    ImGui::InputDouble("Ly [m]", &S.geom.Ly, 0, 0, "%.4g");
    if (DIM == 3) ImGui::InputDouble("Lz [m]", &S.geom.Lz, 0, 0, "%.4g");
  } else {
    ImGui::InputDouble("Rayon R [m]", &S.geom.R, 0, 0, "%.4g");
    if (!(S.geom.shape == Shape::Cylinder && DIM == 2))
      ImGui::InputDouble("Longueur H [m]", &S.geom.H, 0, 0, "%.4g");
  }
  ImGui::InputDouble("dx [m]", &S.geom.dx, 0, 0, "%.4g");
  ImGui::InputDouble("d (support a = d*dx)", &solver.supportFactor, 0, 0, "%.3g");

  if (ImGui::Button("Generer")) generate();
  ImGui::SameLine();
  if (ImGui::Button("Prereglage barre de Taylor")) taylorPreset();

  const ParticleSet& p = solver.p;
  ImGui::Text("Particules : %d   liens : %d", p.size(), static_cast<int>(p.nbr.size()));
  if (p.size() > 0) ImGui::Text("Voisins moyens : %.1f (elle-meme comprise)", double(p.nbr.size()) / p.size());

  // Bilan des fonctions de forme RK (étape 1)
  const RKStats& rk = solver.rk;
  if (p.size() > 0) {
    ImGui::Text("RK : %d particule(s) degeneree(s)", rk.degenerate);
    if (rk.degenerate > 0) {
      ImGui::SameLine();
      ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "-> augmenter d");
    }
    ImGui::Text("RK : |somme Psi - 1| max = %.1e", rk.maxSumPsiErr);
    ImGui::Text("RK : erreur repro. lineaire max = %.1e dx", rk.maxLinErr);
  }
}

void panelMaterial() {
  if (!ImGui::CollapsingHeader("Materiau")) return;
  if (ImGui::BeginCombo("Prereglage", S.presets[S.matIndex].name.c_str())) {
    for (int k = 0; k < (int)S.presets.size(); ++k)
      if (ImGui::Selectable(S.presets[k].name.c_str(), k == S.matIndex)) {
        S.matIndex = k;
        S.mat = S.presets[k];
      }
    ImGui::EndCombo();
  }
  Material& m = S.mat;
  ImGui::InputDouble("rho0 [kg/m3]", &m.rho0, 0, 0, "%.4g");
  ImGui::InputDouble("E [Pa]", &m.E, 0, 0, "%.4g");
  ImGui::InputDouble("nu [-]", &m.nu, 0, 0, "%.3g");
  ImGui::Separator();
  ImGui::TextUnformatted("Johnson-Cook : (A + B ep^n)(1 + C ln ep*)(1 - T*^m)");
  ImGui::InputDouble("A [Pa]", &m.A, 0, 0, "%.4g");
  ImGui::InputDouble("B [Pa]", &m.B, 0, 0, "%.4g");
  ImGui::InputDouble("n [-]", &m.n, 0, 0, "%.3g");
  ImGui::InputDouble("C [-]", &m.C, 0, 0, "%.3g");
  ImGui::InputDouble("m [-]", &m.m, 0, 0, "%.3g");
  ImGui::InputDouble("Tfusion [K]", &m.Tmelt, 0, 0, "%.4g");
  ImGui::Text("c = %.0f m/s   sigma_y(0) = %.1f MPa", m.waveSpeed(), m.yield(0, 1, m.Troom) / 1e6);
  if (ImGui::Button("Utiliser ce materiau")) {
    solver.mat = S.mat;
    // la masse dépend de rho0 : on met à jour les masses
    for (int i = 0; i < solver.p.size(); ++i) {
      solver.p.rho[i] = S.mat.rho0;
      solver.p.m[i] = S.mat.rho0 * solver.p.V0[i];
    }
    S.message = "Materiau applique : " + S.mat.name;
  }
}

void panelBC() {
  if (!ImGui::CollapsingHeader("Conditions limites")) return;
  BCRule& r = S.newRule;
  ImGui::Combo("Axe", &r.axis, kAxisNames, DIM);
  const char* sides[2] = {"cote min (coord < min + tol)", "cote max (coord > max - tol)"};
  ImGui::Combo("Cote", &r.side, sides, 2);
  ImGui::InputDouble("tol [m]", &r.tol, 0, 0, "%.4g");
  const char* kinds[3] = {"libre", "encastre (v = 0)", "vitesse imposee"};
  ImGui::Combo("Type", &r.kind, kinds, 3);
  if (r.kind == BC_VELOCITY) inputVec("v imposee [m/s]", r.vel);
  if (ImGui::Button("Appliquer la CL")) {
    if (r.tol <= 0.0) r.tol = 0.6 * S.geom.dx; // par défaut : une couche de particules
    S.rules.push_back(r);
    applyRule(r);
    updateView();
  }
  ImGui::SameLine();
  if (ImGui::Button("Effacer les CL")) {
    S.rules.clear();
    for (auto& t : solver.p.bcType) t = BC_FREE;
    updateView();
  }
  ImGui::Text("%d regle(s) active(s)", (int)S.rules.size());

  ImGui::Separator();
  inputVec("v initiale [m/s]", S.v0);
  if (ImGui::Button("Appliquer v initiale")) {
    applyInitialVelocity();
    updateView();
  }
  inputVec("gravite [m/s2]", solver.gravity);
  ImGui::Checkbox("Mur rigide", &solver.wallEnabled);
  if (solver.wallEnabled) {
    ImGui::Combo("Axe du mur", &solver.wallAxis, kAxisNames, DIM);
    ImGui::InputDouble("Position du mur [m]", &solver.wallPos, 0, 0, "%.4g");
  }
}

void panelSimulation() {
  if (!ImGui::CollapsingHeader("Simulation", ImGuiTreeNodeFlags_DefaultOpen)) return;
  ImGui::TextColored(ImVec4(1, 0.6f, 0.2f, 1), "step() = PLACEHOLDER (TODO SPG)");
  ImGui::InputDouble("dt [s]", &S.dt, 0, 0, "%.3e");
  ImGui::SameLine();
  if (ImGui::Button("dt = 0.3 dt_crit")) S.dt = 0.3 * solver.criticalTimeStep();
  ImGui::Text("dt critique (dx/c) = %.3e s", solver.criticalTimeStep());
  ImGui::InputDouble("t final [s]", &S.tFinal, 0, 0, "%.3e");
  ImGui::SliderInt("pas / image", &S.stepsPerFrame, 1, 500);

  if (ImGui::Button(S.running ? "Pause" : "Lancer")) S.running = !S.running && solver.p.size() > 0;
  ImGui::SameLine();
  if (ImGui::Button("Un pas")) {
    S.running = false;
    advance(1);
    updateView();
  }
  ImGui::SameLine();
  if (ImGui::Button("Reinitialiser")) generate();

  ImGui::Text("t = %.4e s   (pas n. %ld)", solver.time, solver.stepCount);
  if (S.tFinal > 0) ImGui::ProgressBar(float(solver.time / S.tFinal));
}

void panelOutput() {
  if (!ImGui::CollapsingHeader("Sortie VTK")) return;
  ImGui::Checkbox("Export automatique", &S.autoExport);
  ImGui::InputDouble("Intervalle [s]", &S.outputInterval, 0, 0, "%.3e");
  if (ImGui::Button("Exporter maintenant")) exportNow();
  ImGui::Text("%d fichier(s) -> %s", series.count(), series.pvdPath().c_str());
  if (ImGui::Button("Capture d'ecran")) {
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = true; // avec les panneaux
    polyscope::screenshot("capture.png", opt);
    S.message = "Capture : capture.png";
  }
}

void panelSmoothing() {
  if (!ImGui::CollapsingHeader("Lissage SPG (etape 2)")) return;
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
  if (!ImGui::CollapsingHeader("Visualisation")) return;
  ImGui::TextWrapped("Les champs (|u|, von Mises, epsp, damage, bcType, vitesse, controles RK) "
                     "s'activent dans la fenetre 'particules' a gauche.");
  bool changed = ImGui::Checkbox("Voisins de la particule, colores par Psi_J", &S.showNeighbors);
  changed |= ImGui::InputInt("Particule n.", &S.picked);
  ImGui::TextDisabled("(ou clic sur une particule)");
  if (changed) updateNeighborView();
}

// Clic dans la vue 3D sur une particule -> on la choisit
void handlePicking() {
  if (!polyscope::haveSelection()) return;
  polyscope::PickResult r = polyscope::getSelection();
  if (r.structureName == kCloud && r.localIndex < (uint64_t)solver.p.size() && (int)r.localIndex != S.picked) {
    S.picked = static_cast<int>(r.localIndex);
    updateNeighborView();
  }
}

// Appelée par Polyscope à chaque image
void callback() {
  ImGui::PushItemWidth(160);
  ImGui::Text("Solveur SPG %dD", DIM);
  panelGeometry();
  panelMaterial();
  panelBC();
  panelSimulation();
  panelOutput();
  panelSmoothing();
  panelElasticity();
  panelView();
  ImGui::Separator();
  ImGui::TextWrapped("%s", S.message.c_str());
  ImGui::PopItemWidth();

  handlePicking();
  if (S.running) {
    advance(S.stepsPerFrame);
    updateView();
  }
}

// Mode sans fenêtre : utile pour tester rapidement le calcul et l'export
int runBatch() {
  // taylorPreset() appelle Polyscope : on refait la même chose sans affichage
  S.geom.shape = Shape::TaylorBar;
  S.geom.R = 3.8e-3;
  S.geom.H = 25.4e-3;
  S.geom.dx = (DIM == 3) ? 0.5e-3 : 0.25e-3;
  S.mat = cuivreOFHC();
  generateParticles(S.geom, S.mat.rho0, solver.p);
  solver.mat = S.mat;
  solver.init();
  S.v0.setZero();
  S.v0[DIM - 1] = -190.0;
  applyInitialVelocity();
  solver.wallEnabled = true;
  S.dt = 0.3 * solver.criticalTimeStep();
  std::printf("Particules : %d, liens : %zu, dt = %.3e s\n", solver.p.size(), solver.p.nbr.size(), S.dt);
  for (int k = 0; k < 200; ++k) solver.step(S.dt);
  const std::string path = series.write(solver.p, solver.time);
  std::printf("t = %.3e s, export : %s\n", solver.time, path.c_str());
  return path.empty() ? 1 : 0;
}

// -----------------------------------------------------------------------------
// Figure de l'étape 3 (2D) :
//   haut : 1er mode propre non rigide d'un carré libre 12 x 12, d = 2,
//          DNI en coefficients Ũ | DNI en û = P Ũ | SPG en u = A Ũ  (couleur φ_x)
//   bas  : σ_xx de la poutre de Timoshenko (ny = 9, d = 1.5), DNI | SPG
// -----------------------------------------------------------------------------
std::vector<std::string> demoLegend;

[[maybe_unused]] void demoLegendCallback() {
  // légende en bas à gauche de l'image (pivot = coin inférieur gauche)
  ImGui::SetNextWindowPos(ImVec2(10, ImGui::GetIO().DisplaySize.y - 10), 0, ImVec2(0, 1));
  ImGui::Begin("Etape 3 : DNI contre SPG", nullptr, ImGuiWindowFlags_AlwaysAutoResize);
  for (const std::string& l : demoLegend) ImGui::TextUnformatted(l.c_str());
  ImGui::End();
}

int runDemoElasticity(const char* png) {
  if constexpr (DIM != 2) {
    std::printf("--demo-elasticite : 2D seulement (spg2d)\n");
    return 1;
  } else {
    polyscope::removeAllStructures();
    const double sq = 28e-3, gap = 9e-3; // côté des carrés, espace entre figures [m]
    char buf[200];

    // --- haut : modes propres -------------------------------------------------
    ParticleSet p;
    int n[2] = {12, 12};
    makeNodeGrid(Vec::Zero(), Vec::Constant(sq), n, false, 2700.0, p);
    const double d = 2.0;
    buildNeighbors(p, d * p.dx);
    computeRK(p, d * p.dx);
    SmoothingOperator Sm;
    Sm.method = SmoothingOperator::Method::LU_P;
    Sm.build(p);
    computeLumpedMass(p, Sm);
    ElasticMaterial mat; // aluminium, déformations planes
    struct Col {
      Formulation f;
      bool gen;
      const char* name;
    } cols[3] = {{Formulation::DNI, true, "DNI (coef. U~)"},
                 {Formulation::DNI, false, "DNI (u^ = P U~)"},
                 {Formulation::SPG, false, "SPG (u = A U~)"}};
    demoLegend.clear();
    demoLegend.push_back("HAUT : 1er mode propre non rigide, carre libre 12x12, d = 2 (couleur : phi_x)");
    for (int k = 0; k < 3; ++k) {
      const Spectrum sp = computeSpectrum(p, Sm, mat, cols[k].f, cols[k].gen);
      const int m = 3; // 1er mode non rigide
      const Eigen::VectorXd phi = sp.modes.col(m) / sp.modes.col(m).cwiseAbs().maxCoeff();
      std::vector<Vec> X(p.size());
      std::vector<double> px(p.size());
      for (int i = 0; i < p.size(); ++i) {
        X[i] = p.X0[i] + 0.06 * sq * phi.segment<DIM>(DIM * i);
        X[i][0] += k * (sq + gap);
        X[i][1] += 2e-3;
        px[i] = phi[DIM * i];
      }
      int kOsc = -1;
      for (int j = m; j < (int)sp.osc.size() && kOsc < 0; ++j)
        if (sp.checkerLike(j)) kOsc = j;
      std::snprintf(buf, sizeof buf, "  %-16s : osc = %.2f ; 1er mode en damier : n.%d (w2 = %.1f x w2 du 1er mode)",
                    cols[k].name, sp.osc[m], kOsc - m + 1, sp.omega2[kOsc] / sp.omega2[m]);
      demoLegend.push_back(buf);
      std::printf("%s\n", buf);
      auto* c = registerCloud(std::string("mode ") + cols[k].name, toMatrix(X));
      c->setPointRadius(0.3 * p.dx, false);
      c->addScalarQuantity("phi_x", px)->setColorMap("coolwarm")->setMapRange({-1.0, 1.0})->setEnabled(true);
    }

    // --- bas : poutre de Timoshenko -----------------------------------------
    TimoshenkoBeam bm;
    bm.L = 48e-3;
    bm.D = 12e-3;
    bm.E = 70e9;
    bm.P = 1000.0;
    ParticleSet q;
    StaticProblem pb;
    bm.build(9, false, 2700.0, q, pb);
    buildNeighbors(q, 1.5 * q.dx);
    computeRK(q, 1.5 * q.dx);
    SmoothingOperator Sq;
    Sq.method = SmoothingOperator::Method::LU_P;
    Sq.build(q);
    computeLumpedMass(q, Sq);
    const double smax = bm.P * bm.L * 0.5 * bm.D / bm.I(); // max |σ_xx| exact [Pa]
    demoLegend.push_back("BAS : poutre de Timoshenko 48x12 mm, 9 particules sur la hauteur, d = 1.5,");
    std::snprintf(buf, sizeof buf, "      sigma_xx, echelle +-%.2f MPa ; gauche DNI, droite SPG ; deformee x 400", smax * 1e-6);
    demoLegend.push_back(buf);
    const Formulation bf[2] = {Formulation::DNI, Formulation::SPG};
    for (int k = 0; k < 2; ++k) {
      const StaticResult R = solveStatic(q, Sq, bm.material(), bf[k], pb);
      std::vector<Vec> X(q.size());
      std::vector<double> sxx(q.size());
      double eu = 0, nu2 = 0, es = 0;
      for (int i = 0; i < q.size(); ++i) {
        X[i] = q.X0[i] + 400.0 * R.u[i];
        X[i][0] += k * (bm.L + 6e-3);
        X[i][1] -= 12e-3;
        sxx[i] = R.stress[i][0];
        eu += q.V0[i] * (R.u[i] - bm.u(q.X0[i])).squaredNorm();
        nu2 += q.V0[i] * bm.u(q.X0[i]).squaredNorm();
        es = std::max(es, std::abs(R.stress[i][0] - bm.sigma(q.X0[i])[0]));
      }
      std::snprintf(buf, sizeof buf, "  %-4s : erreur L2 de u = %.2e ; max|sxx - exact| / max|sxx| = %.2e",
                    formulationName(bf[k]), std::sqrt(eu / nu2), es / smax);
      demoLegend.push_back(buf);
      std::printf("%s\n", buf);
      auto* c = registerCloud(std::string("poutre ") + formulationName(bf[k]), toMatrix(X));
      c->setPointRadius(0.3 * q.dx, false);
      c->addScalarQuantity("sigma_xx [Pa]", sxx)->setColorMap("coolwarm")->setMapRange({-smax, smax})->setEnabled(true);
    }

    polyscope::options::buildGui = false; // pas de panneaux Polyscope : seulement notre légende
    polyscope::state::userCallback = demoLegendCallback;
    const glm::vec3 ctr(0.5f * (3 * sq + 2 * gap), -9e-3f, 0.f); // vue décalée : légende en bas
    polyscope::view::lookAt(ctr + glm::vec3(0.f, 0.f, 0.125f), ctr);
    for (int k = 0; k < 5; ++k) polyscope::frameTick();
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = true;
    polyscope::screenshot(png, opt);
    std::printf("capture : %s\n", png);
    return 0;
  }
}

} // namespace

int main(int argc, char** argv) {
  series.base = (DIM == 3) ? "spg3d" : "spg2d"; // output/spg3d.pvd ou output/spg2d.pvd
  if (argc > 1 && std::strcmp(argv[1], "--batch") == 0) return runBatch();
  const char* demoPng = (argc > 2 && std::strcmp(argv[1], "--demo") == 0) ? argv[2] : nullptr;
  const char* demoPsiPng = (argc > 2 && std::strcmp(argv[1], "--demo-psi") == 0) ? argv[2] : nullptr;
  const char* demoSmoothPng = (argc > 2 && std::strcmp(argv[1], "--demo-lissage") == 0) ? argv[2] : nullptr;
  const char* demoElastPng = (argc > 2 && std::strcmp(argv[1], "--demo-elasticite") == 0) ? argv[2] : nullptr;

  polyscope::options::programName = (DIM == 3) ? "Solveur SPG 3D" : "Solveur SPG 2D";
  polyscope::options::autocenterStructures = false;
  polyscope::options::autoscaleStructures = false;
  if constexpr (DIM == 2) {
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::None;
  } else {
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
  }
  polyscope::init();
  if constexpr (DIM == 2) {
    polyscope::view::setNavigateStyle(polyscope::NavigateStyle::Planar); // vue 2D
    polyscope::view::setUpDir(polyscope::UpDir::YUp);
  } else {
    polyscope::view::setUpDir(polyscope::UpDir::ZUp); // l'axe des barres est z
  }
  polyscope::state::userCallback = callback;

  taylorPreset(); // un cas prêt à lancer dès l'ouverture
  polyscope::view::resetCameraToHomeView();

  if (demoElastPng) return runDemoElasticity(demoElastPng);
  if (argc > 1 && std::strcmp(argv[1], "--check-elasticite") == 0) {
    // Vérification automatique du panneau "Elasticite statique" : chaque cas,
    // chaque formulation, Resoudre puis Spectre (sans clic)
    for (int c = 0; c < 3; ++c)
      for (int f = 0; f < 3; ++f) {
        EG.caseId = c;
        EG.form = f;
        EG.ny = (c == 1) ? 5 : 8;
        EG.dirty = true;
        elastSolve();
        std::printf("cas %d %-20s | %s\n", c, formulationName(static_cast<Formulation>(f)), S.message.c_str());
        elastSpectrum();
        EG.mode = 3;
        elastShowMode();
        std::printf("                               | %s\n", S.message.c_str());
      }
    return 0;
  }

  if (demoSmoothPng) {
    // Démo de l'étape 2 : un damier u (gauche), P u (milieu) et A u (droite),
    // même échelle de couleurs [-1, 1] dx. Rectangle 10 x 6 mm, d = 1.5.
    S.geom.shape = Shape::Box;
    S.geom.Lx = 10e-3;
    S.geom.Ly = 6e-3;
    S.geom.Lz = 3e-3;
    S.geom.dx = 0.5e-3;
    S.geom.random = false;
    solver.supportFactor = 1.5;
    solver.wallEnabled = false;
    S.v0.setZero();
    generate();
    const ParticleSet& p = solver.p;
    polyscope::getPointCloud(kCloud)->setEnabled(false);
    const Eigen::VectorXd u = smoothingTestField(1);
    const Eigen::VectorXd fields[3] = {u, solver.smooth.P * u, solver.smooth.A * u};
    const char* names[3] = {"1 damier u", "2 P u (1 moyenne)", "3 A u (2 moyennes)"};
    const double shift = S.geom.Lx + 3 * p.dx;
    for (int k = 0; k < 3; ++k) {
      std::vector<Vec> X = p.X0;
      for (Vec& x : X) x[0] += k * shift;
      auto* c = registerCloud(names[k], toMatrix(X));
      c->setPointRadius(0.5 * p.dx, false);
      std::vector<double> v(fields[k].data(), fields[k].data() + fields[k].size());
      c->addScalarQuantity("valeur [dx]", v)->setColorMap("coolwarm")->setMapRange({-1.0, 1.0})->setEnabled(true);
      // amplitude au centre de la pièce (particule la plus proche du centre)
      int ic = 0;
      Vec ctr = Vec::Zero();
      ctr[0] = 0.5 * S.geom.Lx;
      ctr[1] = 0.5 * S.geom.Ly;
      if constexpr (DIM == 3) ctr[2] = 0.5 * S.geom.Lz;
      for (int i = 0; i < p.size(); ++i)
        if ((p.X0[i] - ctr).norm() < (p.X0[ic] - ctr).norm()) ic = i;
      std::printf("%-20s : valeur au centre %+.4f dx\n", names[k], fields[k][ic]);
    }
    const glm::vec3 c(1.5 * shift - 1.5 * p.dx, 0.5 * S.geom.Ly, 0.0);
    polyscope::view::lookAt(c + glm::vec3(0.f, (DIM == 3) ? -4e-3f : 0.f, 30e-3f), c);
    for (int k = 0; k < 5; ++k) polyscope::frameTick();
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = false;
    polyscope::screenshot(demoSmoothPng, opt);
    std::printf("capture : %s\n", demoSmoothPng);
    return 0;
  }

  if (demoPsiPng) {
    // Démo de l'étape 1 : poids Psi_J d'une particule de coin et d'une particule
    // intérieure, sur une boîte. Support élargi (d = 2.5) pour mieux voir la cloche.
    S.geom.shape = Shape::Box;
    S.geom.Lx = 12e-3;
    S.geom.Ly = 8e-3;
    S.geom.Lz = 4e-3;
    S.geom.dx = 0.5e-3;
    solver.supportFactor = 2.5;
    solver.wallEnabled = false;
    S.v0.setZero();
    generate();
    polyscope::getPointCloud(kCloud)->setPointColor({0.85, 0.85, 0.85});
    const ParticleSet& p = solver.p;
    // particule de coin = la plus proche de l'origine ; intérieure = la plus proche du centre
    Vec center = Vec::Zero();
    center[0] = 0.5 * S.geom.Lx;
    center[1] = 0.5 * S.geom.Ly;
    if constexpr (DIM == 3) center[2] = 0.5 * S.geom.Lz;
    int corner = 0, inner = 0;
    for (int i = 0; i < p.size(); ++i) {
      if (p.X0[i].norm() < p.X0[corner].norm()) corner = i;
      if ((p.X0[i] - center).norm() < (p.X0[inner] - center).norm()) inner = i;
    }
    showPsi("Psi coin", corner);
    showPsi("Psi interieur", inner);
    // Caméra centrée sur la boîte (vue de face en 2D, de biais en 3D)
    const glm::vec3 c(0.5 * S.geom.Lx, 0.5 * S.geom.Ly, (DIM == 3) ? 0.5 * S.geom.Lz : 0.0);
    const glm::vec3 eye = (DIM == 3) ? c + glm::vec3(4e-3f, -14e-3f, 12e-3f) : c + glm::vec3(0.f, 0.f, 20e-3f);
    polyscope::view::lookAt(eye, c);
    for (int k = 0; k < 5; ++k) polyscope::frameTick();
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = false; // la figure seule
    polyscope::screenshot(demoPsiPng, opt);
    // valeurs numériques pour le rapport
    for (int K : {corner, inner}) {
      double mn = 1e9, mx = -1e9;
      for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
        mn = std::min(mn, p.psi[e]);
        mx = std::max(mx, p.psi[e]);
      }
      std::printf("particule %d (%s) : %d voisins, Psi min = %.4f, Psi max = %.4f\n", K,
                  K == corner ? "coin" : "interieure", p.numNeighbors(K), mn, mx);
    }
    std::printf("RK : %d degeneree(s), erreur repro max %.2e dx ; capture : %s\n", solver.rk.degenerate,
                solver.rk.maxLinErr, demoPsiPng);
    return 0;
  }

  if (demoPng) {
    // Démo automatique : quelques pas, export, capture, sortie
    polyscope::getPointCloud(kCloud)->getQuantity("|u| deplacement [m]")->setEnabled(true);
    advance(300);
    updateView();
    exportNow();
    for (int k = 0; k < 5; ++k) polyscope::frameTick();
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = true;
    polyscope::screenshot(demoPng, opt);
    std::printf("t = %.3e s ; %s ; capture : %s\n", solver.time, S.message.c_str(), demoPng);
    return 0;
  }

  polyscope::show();
  return 0;
}
