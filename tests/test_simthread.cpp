// =============================================================================
// test_simthread.cpp — le calcul dans un fil de travail (SimThread.hpp)
// =============================================================================
//   (1) Lancer, Pause, Reprendre, Pause, Reprendre jusqu'au bout dans le fil :
//       résultat IDENTIQUE au bit près au calcul direct (comme « spg run »).
//   (2) Pendant le calcul, les instantanés arrivent, cohérents (n particules,
//       temps croissant) : c'est tout ce que l'interface lit.
//   (3) Annuler pendant le calcul : le fil s'arrête en moins de 0,5 s ; puis
//       Annuler pendant une génération : solveur marqué non prêt, et une
//       nouvelle génération repart proprement.
//   (4) Deux calculs en même temps (simulation + onglet Validation) avec des
//       variables globales du noyau DIFFÉRENTES (support boîte, axe dilaté) :
//       chacun identique à son calcul direct (verrou computeMutex).
//   (5) Grille des voisins : une particule partie très loin ou NaN (calcul qui
//       explose) ne fait plus planter la recherche des voisins.
// À lancer aussi compilé avec -fsanitize=thread (accès concurrents).
// =============================================================================
#include "Cases.hpp"
#include "Neighbors.hpp"
#include "SimThread.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <thread>

namespace {

int failures = 0;
using Clock = std::chrono::steady_clock;

void expect(const std::string& what, bool ok) {
  std::printf("  [%s] %s\n", ok ? " OK " : "ECHEC", what.c_str());
  if (!ok) ++failures;
}

void sleepMs(int ms) { std::this_thread::sleep_for(std::chrono::milliseconds(ms)); }

// Petite barre de Taylor plastique (grandes transformations, recalculs du noyau)
CaseParams smallTaylor(double tFinal) {
  CaseParams c = caseTaylor(true);
  c.geom.dx = (DIM == 3) ? 0.8e-3 : 0.4e-3;
  c.run.tFinal = tFinal;
  c.out.autoExport = false;
  return c;
}

// Le même cas avec d'autres variables globales du noyau
CaseParams otherKernel(double tFinal) {
  CaseParams c = smallTaylor(tFinal);
  c.method.boxSupport = true;
  c.geom.dzAxis = 1.2 * c.geom.dx;
  return c;
}

struct Result {
  std::vector<Vec> x, v;
  double t = 0;
  long n = 0;
};

Result direct(const CaseParams& c) {
  Solver s;
  buildSolver(c, s);
  CaseRun r(c, s);
  r.runToEnd();
  return {s.p.x, s.p.v, s.time, s.stepCount};
}

bool same(const Result& a, const Solver& s) {
  if (a.n != s.stepCount || a.t != s.time || a.x.size() != s.p.x.size()) return false;
  for (size_t i = 0; i < a.x.size(); ++i)
    if (a.x[i] != s.p.x[i] || a.v[i] != s.p.v[i]) return false;
  return true;
}

void waitBusy(SimThread& t, double maxSec) {
  const auto t0 = Clock::now();
  while (t.busy() && std::chrono::duration<double>(Clock::now() - t0).count() < maxSec) sleepMs(2);
  t.wait();
}

} // namespace

int main() {
  std::printf("test_simthread (%dD)\n", DIM);
  const double tF = 12e-6;
  const CaseParams c = smallTaylor(tF);
  const Result ref = direct(c);
  std::printf("  calcul direct : %ld pas\n", ref.n);

  // (1) + (2)
  std::printf("\n(1) Lancer / Pause / Reprendre dans le fil = calcul direct\n");
  {
    SimThread t;
    t.generate(c);
    t.wait();
    expect("generation finie, solveur pret", t.ready() && !t.busy());
    SimSnapshot snap;
    long pauses = 0, snaps = 0;
    double lastT = -1;
    bool coherent = true;
    while (!t.run->done()) {
      t.start(37); // 37 pas puis arrêt (comme « Un pas ») ; ou Pause au bout de 0,15 s
      const auto t0 = Clock::now();
      while (t.busy() && std::chrono::duration<double>(Clock::now() - t0).count() < 0.15) {
        if (t.latest(snap)) {
          ++snaps;
          coherent = coherent && snap.n == (int)ref.x.size() && (int)snap.x.size() == snap.n && snap.time >= lastT;
          lastT = snap.time;
        }
        sleepMs(5);
      }
      t.pause();
      t.wait();
      ++pauses;
    }
    std::printf("  %ld pause(s), %ld instantane(s)\n", pauses, snaps);
    expect("au moins une pause au milieu du calcul", pauses >= 2);
    expect("resultat identique au bit pres (positions, vitesses, t, pas)", same(ref, t.solver));
    expect("instantanes coherents (n, temps croissant)", coherent && snaps > 0);
    t.latest(snap);
    expect("dernier instantane = etat final, avec les mesures", snap.done && snap.time == t.solver.time && !snap.measures.empty());
  }

  // (3)
  std::printf("\n(3) Annuler\n");
  {
    SimThread t;
    t.generate(smallTaylor(1.0)); // t final immense : ne finit pas tout seul
    t.wait();
    t.start();
    sleepMs(200);
    const auto t0 = Clock::now();
    t.cancel();
    t.wait();
    const double lat = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("  arret en %.0f ms\n", 1e3 * lat);
    expect("Annuler pendant le calcul : arret en moins de 0,5 s", lat < 0.5 && !t.busy());

    CaseParams big = caseTaylor(true);
    big.geom.dx = (DIM == 3) ? 0.25e-3 : 0.05e-3;
    t.generate(big);
    sleepMs(20);
    t.cancel();
    waitBusy(t, 60);
    std::printf("  generation : %s\n", t.ready() ? "finie avant l'annulation" : "annulee");
    expect("Annuler pendant la generation : fil arrete", !t.busy());
    t.generate(c);
    t.wait();
    t.start();
    t.wait();
    expect("une nouvelle generation repart proprement (= calcul direct)", same(ref, t.solver));
  }

  // (4)
  std::printf("\n(4) Deux calculs en meme temps, variables globales du noyau differentes\n");
  {
    const CaseParams c2 = otherKernel(tF);
    const Result ref2 = direct(c2);
    expect("les deux cas different vraiment", ref2.x.size() != ref.x.size() || ref2.x != ref.x);
    SimThread a, b;
    b.snapshotFields = false;
    a.generate(c);
    b.generate(c2);
    a.wait();
    b.wait();
    a.start();
    b.start();
    a.wait();
    b.wait();
    expect("calcul 1 (noyau standard) identique a son calcul direct", same(ref, a.solver));
    expect("calcul 2 (support boite, axe dilate) identique a son calcul direct", same(ref2, b.solver));
  }

  // (5)
  std::printf("\n(5) Grille des voisins avec des particules perdues\n");
  {
    std::vector<Vec> pts;
    for (int i = 0; i < 50; ++i) pts.push_back(Vec::Constant(1e-3 * i));
    pts.push_back(Vec::Constant(1e9));                                     // partie très loin
    pts.push_back(Vec::Constant(std::numeric_limits<double>::quiet_NaN())); // NaN
    CellGrid g;
    bool ok = true;
    try {
      g.build(pts, 1.5e-3);
    } catch (...) {
      ok = false;
    }
    expect("pas d'exception, nombre de cellules borne", ok && (long)g.cellStart.size() < 10000);
    int found = 0;
    g.forEachNear(pts[10], [&](int j) { found += (j == 9 || j == 11); });
    expect("les voisins proches sont toujours trouves", found == 2);
  }

  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "OK", failures);
  return failures ? 1 : 0;
}
