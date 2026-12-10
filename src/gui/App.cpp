// =============================================================================
// gui/App.cpp — état de l'interface, construction du solveur, avance, affichage
// =============================================================================
#include "gui/App.hpp"

namespace gui {

AppState S;
SimThread SIM;
Solver& solver = SIM.solver;
std::unique_ptr<CaseRun>& RUN = SIM.run;
SimSnapshot SNAP;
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

// Met à jour positions et champs affichés, à partir du dernier instantané
// SNAP (copie faite par le fil de travail : le solveur n'est pas lu ici)
void updateView() {
  const int n = SNAP.n;
  polyscope::PointCloud* cloud = polyscope::getPointCloud(kCloud);
  if (n == 0 || cloud == nullptr || (int)SNAP.x.size() != n || (int)cloud->nPoints() != n) return;

  const Eigen::MatrixXd X = toMatrix(SNAP.x);
  if constexpr (DIM == 2) cloud->updatePointPositions2D(X);
  else cloud->updatePointPositions(X);

  // Ré-ajouter une quantité du même nom la remplace (l'état affiché/caché est conservé)
  cloud->addScalarQuantity("|u| deplacement [m]", SNAP.u);
  cloud->addScalarQuantity("von Mises [Pa]", SNAP.vonMises);
  cloud->addScalarQuantity("epsp [-]", SNAP.epsp);
  cloud->addScalarQuantity("T [K]", SNAP.T);
  cloud->addScalarQuantity("vitesse def. plastique [1/s]", SNAP.epspRate);
  cloud->addScalarQuantity("damage [-]", SNAP.damage);
  cloud->addScalarQuantity("bcType", SNAP.bcType, polyscope::DataType::CATEGORICAL);
  // contact avec les outils (fiche 10) : n° de l'outil (0 : aucun)
  if (!S.cas.tools.empty() && (int)SNAP.contact.size() == n) {
    cloud->addScalarQuantity("contact outil (ce pas)", SNAP.contact, polyscope::DataType::CATEGORICAL);
    cloud->addScalarQuantity("contact outil (deja touchee)", SNAP.contactEver, polyscope::DataType::CATEGORICAL);
  }
  // Déformation principale max |ε| (étape 4) : > 1 % = hors petites déformations
  if ((int)SNAP.strain.size() == n) cloud->addScalarQuantity("deformation |eps| max [-]", SNAP.strain);
  if constexpr (DIM == 2) cloud->addVectorQuantity2D("vitesse [m/s]", toMatrix(SNAP.v));
  else cloud->addVectorQuantity("vitesse [m/s]", toMatrix(SNAP.v));

  if (S.showNeighbors && !SIM.busy()) updateNeighborView();
  updateToolMeshes();
}

// Construit le solveur à partir du cas S.cas (LE chemin unique, buildSolver)
// DANS LE FIL DE TRAVAIL : l'interface reste utilisable (texte d'avancement,
// bouton Annuler). finishGenerate() prépare l'affichage quand c'est fini.
void generate() {
  SIM.cancel();
  SIM.wait(); // (un calcul en cours s'arrête au pas suivant)
  S.waveCase = (S.cas.id == "onde_barre");
  // sorties : solver/output/<id>_<dim>d/ (VTK, énergies) + copie du cas calculé
  series.reset();
  series.dir = (std::filesystem::path(casesDir()).parent_path() / "output" /
                (S.cas.id + "_" + std::to_string(DIM) + "d_interface")).string();
  series.base = S.cas.id;
  {
    std::error_code ec;
    std::filesystem::create_directories(series.dir, ec);
    std::string err;
    writeCaseFile(series.dir + "/cas.toml", S.cas, err);
  }
  S.nextOutput = 0.0;
  S.generating = true;
  polyscope::removeStructure("voisins (Psi_J)", false);
  SIM.generate(S.cas);
  S.message = "Generation des particules...";
}

// Fin de la génération (fil de l'interface, fil de travail arrêté) :
// nuage de particules, champs de contrôle RK, champ choisi par le cas
void finishGenerate() {
  S.generating = false;
  SIM.latest(SNAP);
  polyscope::removeStructure(kCloud, false);
  if (!SIM.ready()) {
    S.message = "Generation annulee : modifier le cas puis 'Appliquer (regenerer)' (onglet Geometrie) "
                "ou 'Reinitialiser' (onglet Simulation).";
    return;
  }
  if (S.picked >= solver.p.size()) S.picked = 0;
  if (solver.p.size() > 0) {
    auto* cloud = registerCloud(kCloud, toMatrix(solver.p.x));
    cloud->setPointRadius(0.5 * solver.p.dx, false); // rayon = dx/2 (particules jointives)
    updateView();
    {
      std::lock_guard<std::mutex> lk(computeMutex()); // (noyau : l'onglet Validation peut calculer)
      applyKernelGlobals(SIM.cas);
      addRKQuantities();
    }
    if (!S.enableField.empty())
      if (auto* q = cloud->getQuantity(S.enableField)) q->setEnabled(true);
  }
  S.enableField.clear();
  updateNeighborView();
  S.message = std::to_string(solver.p.size()) + " particules generees";
  // garde-fou de buildSolver (outil dans la matière au départ, fiche 11) : calcul refusé
  if (SNAP.diverged) S.message += " -- " + SNAP.divergenceMessage;
}

// À chaque image : messages du fil de travail, dernier instantané, fin de génération
void pollWorker() {
  std::string msg;
  if (SIM.takeMessage(msg)) S.message = msg;
  if (S.generating) {
    if (!SIM.busy()) {
      SIM.wait();
      finishGenerate();
    }
    return;
  }
  if (SIM.latest(SNAP)) updateView();
  if (!SIM.busy()) SIM.wait(); // (rejoint le fil fini)
}

void waitWorker() {
  SIM.wait();
  pollWorker();
}

// Charge un cas (fichier de solver/cases ou cas du code) : TOUS les réglages
// repartent des valeurs par défaut, plus ceux du cas (aucune option du cas
// précédent ne reste)
void loadCase(const CaseParams& c, const std::string& path) {
  S.cas = c;
  S.casePath = path;
  S.caseSnapshot = caseToToml(c);
  std::snprintf(S.saveName, sizeof S.saveName, "%s", c.id.c_str());
  S.saveNameSeen = c.id;
  std::snprintf(S.saveTitle, sizeof S.saveTitle, "%s", c.title.c_str());
  std::snprintf(S.saveExpect, sizeof S.saveExpect, "%s", c.expect.c_str());
  S.saveKeepRefs = true;
  S.matIndex = -1;
  for (int k = 0; k < (int)S.presets.size(); ++k)
    if (S.presets[k].name == c.mat.name) S.matIndex = k;
  S.enableField = c.physics.bondFailure ? "damage [-]" : c.mat.plastic ? "epsp [-]" : "|u| deplacement [m]";
  generate();
  S.message = c.title + " (etape " + c.step + ") : " + c.expect;
}

// Avant de calculer : recopie dans le solveur les réglages du cas modifiés
// dans les panneaux. Avant le 1er pas, tout (sauf d et la masse volumique, qui
// demandent de regénérer) ; ensuite, seulement ce qui peut changer en cours
// de calcul (mur, frottement, pesanteur).
void syncSettings() {
  if (solver.stepCount == 0) {
    const double sf = solver.supportFactor, rho0 = solver.mat.rho0;
    applySettings(S.cas, solver);
    solver.supportFactor = sf;
    solver.mat.rho0 = rho0;
  } else {
    solver.gravity = S.cas.bc.gravity;
    solver.wallEnabled = S.cas.bc.wall;
    solver.wallAxis = S.cas.bc.wallAxis;
    solver.wallPos = S.cas.bc.wallPos;
    solver.wallMu = S.cas.bc.wallMu;
  }
}

// Export VTK de l'état actuel (+ énergies). Appelé par le fil de travail
// (exports automatiques) ou par l'interface quand le calcul est arrêté.
void exportNow() {
  const std::string path = series.write(solver.p, solver.time);
  // Énergies (un point par pas) à côté des .vtu : output/<base>_energies.csv
  if (FILE* f = std::fopen((series.dir + "/" + series.base + "_energies.csv").c_str(), "w")) {
    std::fprintf(f, "t,Ekin,Estrain,Etot\n");
    for (size_t k = 0; k < solver.histT.size(); ++k)
      std::fprintf(f, "%.6e,%.6e,%.6e,%.6e\n", solver.histT[k], solver.histEkin[k], solver.histEstrain[k],
                   solver.histEtot[k]);
    std::fclose(f);
  }
  SIM.post(path.empty() ? "ERREUR d'ecriture VTK" : ("Export : " + path));
}

// Résultats du calcul en cours dans le dossier de sortie (onglet Résultats) :
// mesures.csv, courbes.csv et le cas calculé (cas.toml), comme « spg run »
void exportResultsCsv() {
  if (!RUN) return;
  std::error_code ec;
  std::filesystem::create_directories(series.dir, ec);
  std::string err;
  bool ok = true;
  for (const Table& t : RUN->tables()) ok = t.write(series.dir + "/" + t.name + ".csv") && ok;
  ok = ok && writeCurvesCsv(series.dir + "/courbes.csv", *RUN) &&
                  writeMeasuresCsv(series.dir + "/mesures.csv", checkReferences(S.cas, RUN->measures())) &&
                  writeCaseFile(series.dir + "/cas.toml", S.cas, err);
  S.message = ok ? "Export CSV : " + series.dir + " (mesures.csv, courbes.csv, particules.csv, cas.toml)" : "ERREUR d'ecriture CSV " + err;
}

// Exports automatiques (fil de travail, avant chaque pas) : VTK tous les
// cas.out.interval secondes
void autoExportHook(SimThread& t) {
  if (!t.cas.out.autoExport || t.cas.run.analysis != Analysis::Dynamics) return;
  const double dt = t.run->timeStep();
  if (t.solver.time >= S.nextOutput - 1e-3 * dt) {
    exportNow();
    S.nextOutput += t.cas.out.interval;
  }
}

// Fin d'un calcul (fil de travail) : état final exporté, message
void endOfJobHook(SimThread& t) {
  if (t.state() != SimThread::RUNNING || !t.run) return;
  if (t.solver.diverged) t.post(t.solver.divergenceMessage);
  else if (t.cas.run.analysis != Analysis::Dynamics)
    t.post(std::string("Analyse '") + analysisName(t.cas.run.analysis) + "' faite : onglet Resultats");
  else if (t.run->done()) {
    if (t.cas.out.autoExport) exportNow(); // état final
    t.post("Calcul termine (t = " + std::to_string(t.solver.time) + " s) : mesures dans l'onglet Resultats");
  }
}

// Lancer / Reprendre / Un pas : les réglages du cas modifiés dans les onglets
// sont recopiés (fil de travail arrêté), puis le calcul part dans le fil de travail
void startRun(long maxSteps) {
  if (SIM.busy() || !SIM.ready() || !RUN || RUN->done()) return;
  SIM.beforeStep = autoExportHook;
  SIM.afterJob = endOfJobHook;
  SIM.cas = S.cas; // (CaseRun lit SIM.cas : t_final, sorties... comme avant)
  {
    // syncSettings -> applySettings change les variables globales du noyau :
    // sous le verrou des calculs (l'onglet Validation peut calculer en ce moment)
    std::lock_guard<std::mutex> lk(computeMutex());
    syncSettings();
  }
  SIM.start(maxSteps);
}

// Préréglages = cas de référence de Cases.cpp (mêmes cas que les outils et
// les tests)
// (le fichier de solver/cases s'il existe, sinon le même cas écrit dans le code)
void loadNamed(const CaseParams& fallback) {
  const std::string path = findCase(fallback.id);
  if (!path.empty()) loadCaseFile(path);
  else loadCase(fallback);
}
void taylorPreset(bool plastic) { loadNamed(caseTaylor(plastic)); }
void wavePreset() { loadNamed(caseOndeBarre()); }

// Petit utilitaire : saisie d'un vecteur Vec
bool inputVec(const char* label, Vec& v, const char* fmt) {
  return ImGui::InputScalarN(label, ImGuiDataType_Double, v.data(), DIM, nullptr, nullptr, fmt);
}


// Clic dans la vue 3D sur une particule -> on la choisit
void handlePicking() {
  if (!polyscope::haveSelection() || SIM.busy()) return;
  polyscope::PickResult r = polyscope::getSelection();
  if (r.structureName == kCloud && r.localIndex < (uint64_t)solver.p.size() && (int)r.localIndex != S.picked) {
    S.picked = static_cast<int>(r.localIndex);
    updateNeighborView();
  }
}


// Petit "(?)" avec une bulle d'aide
void helpMarker(const char* text) {
  ImGui::SameLine();
  ImGui::TextDisabled("(?)");
  if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", text);
}

} // namespace gui
