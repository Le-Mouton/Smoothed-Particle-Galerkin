// =============================================================================
// gui/Capture.cpp — modes sans interaction de l'interface
//   --batch                     sans fenêtre : barre de Taylor, 200 pas, export VTK
//   --capture <png> [cas|-] [onglet]  charge un cas (fichier ou identifiant), le
//                               calcule jusqu'au bout EN PASSANT PAR LE FIL DE TRAVAIL
//                               (comme le bouton Lancer), ouvre l'onglet, capture l'interface ;
//                               onglet Validation : rejoue d'abord tous les cas livrés.
//                               Affiche l'image la plus longue (fluidité de l'interface).
// =============================================================================
#include "gui/App.hpp"

#include <chrono>
#include <cstdlib>

namespace gui {

// Mode sans fenêtre : utile pour tester rapidement le calcul et l'export
int runBatch() {
  // Même cas que le bouton de l'interface, sans affichage
  S.cas = caseTaylor(true);
  buildSolver(S.cas, solver);
  const double dt = manualTimeStep(S.cas, solver);
  std::printf("Particules : %d, liens : %zu, dt = %.3e s\n", solver.p.size(), solver.p.nbr.size(), dt);
  for (int k = 0; k < 200; ++k) solver.step(dt);
  const std::string path = series.write(solver.p, solver.time);
  std::printf("t = %.3e s, export : %s\n", solver.time, path.c_str());
  return path.empty() ? 1 : 0;
}

namespace {
long nFrames = 0, nSlow = 0; // images affichées, dont plus longues que 50 ms
double frameSum = 0;
// Affiche des images tant que cond() est vrai ; renvoie la durée de la plus longue [s]
template <class F> double framesWhile(F cond) {
  double worst = 0;
  while (cond()) {
    const auto t0 = std::chrono::steady_clock::now();
    polyscope::frameTick();
    const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    worst = std::max(worst, el);
    if (el > 5e-4) ++nFrames, frameSum += el, nSlow += el > 0.05; // (frameTick ne dessine pas si appelée trop tôt : maxFPS)
  }
  return worst;
}
} // namespace

// --capture <png> [cas] [onglet] : capture de contrôle de l'interface
int runCapture(int argc, char** argv) {
  const char* png = argv[2];
  double worst = 0;
  waitWorker(); // (cas d'ouverture)
  if (argc > 3 && std::string(argv[3]) != "-") {
    const std::string path = findCase(argv[3]);
    if (path.empty()) {
      std::printf("cas introuvable : %s\n", argv[3]);
      return 1;
    }
    loadCaseFile(path);
    worst = std::max(worst, framesWhile([] { return S.generating; }));
    polyscope::view::resetCameraToHomeView();
    S.cas.out.autoExport = false;
    startRun();
    worst = std::max(worst, framesWhile([] { return SIM.busy(); }));
    waitWorker();
  }
  if (argc > 4)
    for (int k = 0; k < kTabCount; ++k)
      if (std::string(kTabNames[k]).find(argv[4]) == 0) S.selectTab = k, S.selectFrames = 3;
  if (S.selectTab == 7) { // onglet Validation : tous les cas livrés
    validationRunAll();
    worst = std::max(worst, framesWhile([] {
      S.selectFrames = 3;
      return validationBusy();
    }));
  }
  if (const char* r = std::getenv("SPG_CAPTURE_REGION")) highlightRegion(r); // contrôle de la fiche 09
  for (int k = 0; k < 6; ++k) polyscope::frameTick();
  polyscope::ScreenshotOptions opt;
  opt.transparentBackground = false;
  opt.includeUI = true;
  polyscope::screenshot(png, opt);
  if (SNAP.started)
    for (const Check& k : checkReferences(S.cas, SNAP.measures))
      std::printf("  %-26s %12.5g %-4s %-28s %s\n", k.m.name.c_str(), k.m.value, k.m.unit.c_str(),
                  k.refText.c_str(), checkStatus(k).c_str());
  std::printf("images : %ld, moyenne %.0f ms (%.0f images/s), plus longue %.0f ms, %ld de plus de 50 ms\n", nFrames,
              nFrames ? 1e3 * frameSum / nFrames : 0.0, frameSum > 0 ? nFrames / frameSum : 0.0, 1e3 * worst, nSlow);
  std::printf("capture : %s\n", png);
  return 0;
}

// --scenario : les enchaînements qui faisaient figer ou planter l'interface,
// joués sans intervention (contrôle, ou sous -fsanitize=address/thread) :
// charger, Lancer, Pause, changer dx et regénérer, Reprendre, Validation
// pendant le calcul, Annuler une génération, changer de cas pendant un calcul.
int runScenario() {
  using Clock = std::chrono::steady_clock;
  auto framesFor = [](double sec) {
    const auto t0 = Clock::now();
    return framesWhile([&] { return std::chrono::duration<double>(Clock::now() - t0).count() < sec; });
  };
  auto say = [](const char* what) { std::printf("  - %s\n", what), std::fflush(stdout); };
  double worst = 0;
  say("charger taylor_cuivre, Lancer");
  loadCaseFile(findCase("taylor_cuivre"));
  worst = std::max(worst, framesWhile([] { return S.generating; }));
  startRun();
  worst = std::max(worst, framesFor(0.5));
  say("Pause, dx divise par 2, Appliquer (regenerer), Lancer");
  const auto tp = Clock::now();
  SIM.pause();
  worst = std::max(worst, framesWhile([] { return SIM.busy(); }));
  std::printf("    pause effective en %.0f ms\n", 1e3 * std::chrono::duration<double>(Clock::now() - tp).count());
  S.cas.geom.dx *= 0.5;
  generate();
  worst = std::max(worst, framesWhile([] { return S.generating; }));
  startRun();
  say("onglet Validation : Tout lancer pendant le calcul");
  validationRunAll();
  worst = std::max(worst, framesFor(2.0));
  say("Annuler le calcul (retour a t = 0), puis Annuler une generation");
  generate();
  for (int k = 0; k < 3; ++k) polyscope::frameTick();
  SIM.cancel();
  worst = std::max(worst, framesWhile([] { return S.generating; }));
  say("changer de cas pendant la validation : eprouvette_traction, Lancer 1 s, Pause");
  loadCaseFile(findCase("eprouvette_traction"));
  worst = std::max(worst, framesWhile([] { return S.generating; }));
  startRun();
  worst = std::max(worst, framesFor(1.0));
  SIM.pause();
  worst = std::max(worst, framesWhile([] { return SIM.busy(); }));
  say("Arreter la validation, fermer");
  if (validationBusy()) validationRunAll(); // (rien : déjà en file)
  std::printf("  t = %.3e s, %ld pas ; images : %ld, plus longue %.0f ms, %ld de plus de 50 ms\n", SNAP.time, SNAP.step,
              nFrames, 1e3 * worst, nSlow);
  std::printf("scenario termine sans erreur\n");
  return 0;
}

} // namespace gui
