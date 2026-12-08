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
// =============================================================================
#include "Config.hpp"
#include "Geometry.hpp"
#include "Material.hpp"
#include "Solver.hpp"
#include "VtkWriter.hpp"

#include "imgui.h"
#include "polyscope/pick.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"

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

} // namespace

int main(int argc, char** argv) {
  series.base = (DIM == 3) ? "spg3d" : "spg2d"; // output/spg3d.pvd ou output/spg2d.pvd
  if (argc > 1 && std::strcmp(argv[1], "--batch") == 0) return runBatch();
  const char* demoPng = (argc > 2 && std::strcmp(argv[1], "--demo") == 0) ? argv[2] : nullptr;
  const char* demoPsiPng = (argc > 2 && std::strcmp(argv[1], "--demo-psi") == 0) ? argv[2] : nullptr;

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
