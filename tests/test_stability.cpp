// =============================================================================
// test_stability.cpp — non-régression "la barre explose" (étape 5)
// =============================================================================
// Ce test reproduit EXACTEMENT ce que fait l'interface (spg2d / spg3d) :
// même géométrie, même matériau, mêmes réglages par défaut du Solver
// (MC-SPG, grandes transformations, d = 1.8, SMSTEP = 15, pas de temps
// automatique Δt = S × support / c avec S = solver.cflS). Il fait tourner le
// calcul N pas et vérifie que l'énergie totale reste BORNÉE.
//
// Pourquoi ce test : avec S = 0.9 (Pan 2019) puis 0.6, la barre de Taylor
// élastique "explosait" (énergie × 1e6 en quelques µs) alors que les autres
// tests passaient : aucun d'eux ne lançait les réglages par défaut de
// l'interface sur une forte compression. Voir docs/etapes/05_grandes_deformations.md §6.
//
//   1. onde dans une barre (cas ouvert par défaut dans l'interface) ;
//   2. barre de Taylor ÉLASTIQUE (cuivre, 190 m/s, mur) : la barre doit
//      rebondir sans que l'énergie dépasse l'énergie cinétique initiale ;
//   3. le garde-fou du Solver détecte bien une divergence volontaire (S = 3)
//      et une explosion réelle (Taylor élastique 2D avec S = 0.9 de Pan) ;
//   4. garde-fous physiques (fiche 08 §7) : une barre élastique encastrée dont
//      le bout est poussé latéralement à 1500 m/s se retourne (det F <= 0) :
//      le calcul doit s'arrêter avec le message « matiere retournee » AVANT
//      le garde-fou des vitesses ; et « rupture sans plasticité » est signalé.
// =============================================================================
#include "CaseParams.hpp"
#include "Cases.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

int failures = 0;
#ifdef NDEBUG
constexpr bool kRelease = true;
#else
constexpr bool kRelease = false;
#endif

void expect(const char* what, bool ok) {
  std::printf("  [%s] %s\n", ok ? " OK " : "ECHEC", what);
  if (!ok) ++failures;
}

struct Run {
  double E0 = 0, Emax = 0, Eend = 0;
  long steps = 0;
  bool diverged = false;
  double vEnd = 0; // vitesse moyenne selon l'axe du mur (Taylor)
};

// Fait avancer le solveur avec le pas de temps automatique (comme l'interface).
Run advance(Solver& s, double tEnd, long maxSteps) {
  Run r;
  while (s.time < tEnd && r.steps < maxSteps && !s.diverged) {
    s.step(s.stableTimeStep());
    const double E = s.dyn.energy.total();
    if (r.steps == 0) r.E0 = E;
    r.Emax = std::max(r.Emax, std::isfinite(E) ? E : 1e300);
    r.Eend = E;
    ++r.steps;
  }
  r.diverged = s.diverged;
  double M = 0, P = 0;
  for (int i = 0; i < s.p.size(); ++i) {
    M += s.dyn.massOf(i);
    P += s.dyn.massOf(i) * s.p.v[i][DIM - 1];
  }
  r.vEnd = M > 0 ? P / M : 0;
  return r;
}

// Cas 1 : onde dans une barre (préréglage wavePreset de main.cpp)
// Cas 1 : onde dans la barre, et cas 2 : barre de Taylor élastique. Ce sont
// LES MÊMES cas que les boutons de l'interface (Cases.cpp, buildSolver) ;
// cflS déjà réglé sur s est conservé (test du garde-fou).
void setupWave(Solver& s) {
  CaseParams c = caseOndeBarre();
  c.method.cflS = s.cflS;
  buildSolver(c, s);
}

void setupTaylor(Solver& s, double v0) {
  CaseParams c = caseTaylor(false);
  c.method.cflS = s.cflS;
  c.bc.v0[DIM - 1] = -v0;
  buildSolver(c, s);
}

void testWave() {
  std::printf("\n(1) Onde dans la barre, reglages par defaut de l'interface (S = %.2f, %s, SMSTEP %d)\n",
              Solver().cflS, kinematicsName(Solver().kin), Solver().smStep);
  Solver s;
  setupWave(s);
  const double tEnd = kRelease ? 120.0 : 40.0; // 120 s = 3 périodes (l'explosion était à t = 7.7 s)
  const Run r = advance(s, tEnd, 1000000);
  std::printf("    %ld pas, t = %.1f s : E0 = %.4e  Emax = %.4e  Efin = %.4e J\n", r.steps, s.time, r.E0, r.Emax,
              r.Eend);
  expect("pas de divergence detectee par le garde-fou", !r.diverged);
  expect("energie bornee : Emax < 1.05 E0", r.Emax < 1.05 * r.E0);
  expect("energie pas effondree : Efin > 0.85 E0", r.Eend > 0.85 * r.E0);
}

void testTaylor() {
  const double v0 = 190.0;
  const double tEnd = (DIM == 3 && !kRelease) ? 20e-6 : 60e-6;
  std::printf("\n(2) Barre de Taylor ELASTIQUE (cuivre, %.0f m/s, mur), reglages par defaut, t = %.0f us\n", v0,
              tEnd * 1e6);
  Solver s;
  setupTaylor(s, v0);
  const Run r = advance(s, tEnd, 200000);
  std::printf("    %ld pas : E0 = %.4e  Emax = %.4e  Efin = %.4e J, recalculs %d, v moyenne %.1f m/s\n", r.steps, r.E0,
              r.Emax, r.Eend, s.dyn.resets, r.vEnd);
  expect("pas de divergence detectee par le garde-fou", !r.diverged);
  expect("energie bornee : Emax < 1.05 E0 (le mur ne fournit pas d'energie)", r.Emax < 1.05 * r.E0);
  if (tEnd >= 59e-6) expect("la barre rebondit : v moyenne > 0", r.vEnd > 0);
}

void testGuard() {
  std::printf("\n(3) Le garde-fou detecte une divergence volontaire (onde, S = 3)\n");
  Solver s;
  s.cflS = 3.0;
  setupWave(s);
  const Run r = advance(s, 120.0, 20000);
  std::printf("    arret apres %ld pas : %s\n", r.steps, s.divergenceMessage.c_str());
  expect("divergence signalee (diverged = true)", r.diverged);
  if (DIM == 2) {
    // Taylor élastique avec le pas de temps de Pan (S = 0.9) : diverge en 3.6 µs.
    // (Avec l'ancien mur, S = 0.6 divergeait aussi vers 20 µs ; avec le mur
    // corrigé de l'étape 6, S = 0.6 est stable : fiche 05 §6.)
    std::printf("\n(3b) Barre de Taylor elastique avec S = 0.9 (Pan) : le garde-fou doit l'arreter\n");
    Solver t;
    t.cflS = 0.9;
    setupTaylor(t, 190.0);
    const Run q = advance(t, 60e-6, 200000);
    std::printf("    arret apres %ld pas : %s\n", q.steps, t.divergenceMessage.c_str());
    expect("divergence signalee (diverged = true)", q.diverged);
  }
}

void testPhysicalGuards() {
  std::printf("\n(4) Garde-fou det F <= 0 : barre elastique encastree, bout pousse lateralement a 1500 m/s\n");
  CaseParams c;
  c.id = "violent";
  c.geom.shape = Shape::Box;
  c.geom.Lx = 1.0;
  c.geom.Ly = 0.12;
  c.geom.Lz = 0.12;
  setDx(c, 0.04);
  c.mat = aluminium6061T6();
  c.mat.plastic = false;
  BCRule fix;
  fix.axis = 0;
  fix.side = 0;
  fix.tolDx = 1.5;
  BCRule pull = fix;
  pull.side = 1;
  pull.kind = BC_VELOCITY;
  pull.vel = Vec::Zero();
  pull.vel[1] = 1500.0;
  c.bc.rules = {fix, pull};
  c.run.tFinal = 1e-2;
  Solver s;
  buildSolver(c, s);
  long n = 0;
  while (!s.diverged && s.time < c.run.tFinal && n < 50000) {
    s.step(s.stableTimeStep());
    ++n;
  }
  std::printf("    %d particules, arret apres %ld pas (t = %.3e s) :\n    %s\n", s.p.size(), n, s.time,
              s.divergenceMessage.c_str());
  for (const std::string& w : s.warnings) std::printf("    %s\n", w.c_str());
  expect("le calcul est arrete", s.diverged);
  expect("par le garde-fou 'matiere retournee' (det F <= 0), pas par celui des vitesses",
         s.divergenceMessage.find("matiere retournee") != std::string::npos);
  bool elasticWarn = false;
  for (const std::string& w : s.warnings) elasticWarn = elasticWarn || w.find("elastique hors de son domaine") != std::string::npos;
  expect("avertissement 'materiau elastique hors de son domaine' emis avant", elasticWarn);

  std::printf("\n(4b) Rupture activee sur un materiau elastique : avertissement\n");
  CaseParams r = caseTraction();
  r.mat.plastic = false;
  Solver t;
  buildSolver(r, t);
  t.step(t.stableTimeStep());
  bool bondWarn = false;
  for (const std::string& w : t.warnings) bondWarn = bondWarn || w.find("aucun lien ne cassera") != std::string::npos;
  expect("avertissement 'rupture activee mais plasticite desactivee'", bondWarn);
  Solver u;
  buildSolver(caseTraction(), u);
  u.step(u.stableTimeStep());
  expect("aucun avertissement sur la traction normale (plastique)", u.warnings.empty());
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_stability (DIM = %d, %s) ===\n", DIM, kRelease ? "Release" : "Debug");
  testWave();
  testTaylor();
  testGuard();
  testPhysicalGuards();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
