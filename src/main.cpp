// =============================================================================
//  main.cpp — interface graphique (Polyscope + Dear ImGui) : spg2d / spg3d
//
//  Polyscope gère la fenêtre et l'affichage 3D ; à chaque image il appelle
//  callback(), qui dessine les onglets et fait avancer la simulation. Les
//  onglets sont dans src/gui/ (voir gui/App.hpp).
//
//  Options :
//    --batch                    sans fenêtre : barre de Taylor, 200 pas, export VTK
//    --capture <png> [cas] [onglet]  capture de contrôle de l'interface
// =============================================================================
#include "gui/App.hpp"

namespace gui {

const char* kTabNames[] = {"Cas",        "Geometrie", "Materiau",   "Conditions", "Methode",
                           "Simulation", "Resultats", "Validation", "Explorer"};
const int kTabCount = 9;

namespace {

// Appelée par Polyscope à chaque image
void callback() {
  ImGui::PushItemWidth(170);
  const bool modified = caseToToml(S.cas) != S.caseSnapshot;
  ImGui::Text("Solveur SPG %dD  |  %s%s", DIM, S.cas.id.c_str(), modified ? " *" : "");
  if (ImGui::BeginTabBar("onglets", ImGuiTabBarFlags_FittingPolicyResizeDown)) {
    void (*tabs[])() = {tabCase,      tabGeometry, tabMaterial,   tabConditions, tabMethod,
                        tabSimulation, tabResults,  tabValidation, tabExplore};
    for (int k = 0; k < kTabCount; ++k) {
      const ImGuiTabItemFlags fl = (S.selectTab == k && S.selectFrames > 0) ? ImGuiTabItemFlags_SetSelected : 0;
      if (ImGui::BeginTabItem(kTabNames[k], nullptr, fl)) {
        // Pendant un calcul (fil de travail), les onglets qui lisent ou
        // modifient le cas et le solveur sont verrouillés
        const bool setupTab = k <= 4 || k == 8;
        if (setupTab && SIM.busy()) {
          ImGui::TextColored(ImVec4(0.4f, 0.8f, 1, 1), S.generating ? "Generation en cours..." : "Calcul en cours.");
          ImGui::TextWrapped("Les reglages sont verrouilles pendant le calcul : onglet Simulation -> Pause "
                             "(ou Annuler), puis modifier.");
        } else {
          tabs[k]();
        }
        ImGui::EndTabItem();
      }
    }
    if (S.selectFrames > 0) --S.selectFrames;
    ImGui::EndTabBar();
  }
  ImGui::Separator();
  ImGui::TextWrapped("%s", S.message.c_str());
  ImGui::PopItemWidth();

  pollWorker(); // le calcul tourne dans le fil de travail : on n'affiche que son instantané
  handlePicking();
  validationTick();
}

} // namespace
} // namespace gui

using namespace gui;

int main(int argc, char** argv) {
  series.base = (DIM == 3) ? "spg3d" : "spg2d";
  // Fils OpenMP du calcul : un cœur laissé à l'interface (réglable, onglet Simulation)
  S.ompThreads = std::max(1, int(std::thread::hardware_concurrency()) - 1);
  SimThread::ompThreads = S.ompThreads;
  if (argc > 1 && std::strcmp(argv[1], "--batch") == 0) return runBatch();

  polyscope::options::programName = (DIM == 3) ? "Solveur SPG 3D" : "Solveur SPG 2D";
  polyscope::options::autocenterStructures = false;
  polyscope::options::autoscaleStructures = false;
  polyscope::options::rightGuiPaneWidth = 720; // largeur du panneau des onglets
  if constexpr (DIM == 2) polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::None;
  else polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
  polyscope::init();
  if constexpr (DIM == 2) {
    polyscope::view::setNavigateStyle(polyscope::NavigateStyle::Planar); // vue 2D
    polyscope::view::setUpDir(polyscope::UpDir::YUp);
  } else {
    polyscope::view::setUpDir(polyscope::UpDir::ZUp); // l'axe des barres est z
  }
  polyscope::state::userCallback = callback;

  if (argc > 2 && std::strcmp(argv[1], "--capture") == 0) {
    taylorPreset(); // un cas prêt à lancer
    waitWorker();
    polyscope::view::resetCameraToHomeView();
    return runCapture(argc, argv);
  }
  if (argc > 1 && std::strcmp(argv[1], "--scenario") == 0) {
    taylorPreset();
    waitWorker();
    return runScenario();
  }
  if (argc > 1) {
    std::printf("Option inconnue : %s\n  options : --batch, --capture <png> [cas|-] [onglet], --scenario\n"
                "  (les figures des fiches : python3 tools/figures/toutes.py)\n", argv[1]);
    return 1;
  }

  // Ouverture normale : le cas « onde dans une barre », qui a une solution exacte
  wavePreset();
  waitWorker(); // (petit cas : génération immédiate, la vue est cadrée dessus)
  polyscope::view::resetCameraToHomeView();
  polyscope::show();
  return 0;
}
