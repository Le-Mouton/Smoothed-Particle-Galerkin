// =============================================================================
// test_cases.cpp — les cas de référence et le chemin unique buildSolver()
// (remise en ordre du logiciel, étape A ; docs/architecture_proposition.md)
// =============================================================================
//   (1) Les valeurs par défaut de CaseParams sont celles du Solver : un cas
//       "neutre" ne change aucun réglage.
//   (2) Pas de fuite d'options d'un cas à l'autre : on construit l'éprouvette
//       (rupture), la coupe (outil) ou un cas à support boîte, PUIS la barre de
//       Taylor dans le MÊME solveur ; tous les réglages doivent être ceux d'une
//       barre de Taylor construite dans un solveur neuf. (C'était le défaut
//       n° 1 de l'audit : "Taylor" après "Éprouvette" gardait la rupture.)
//   (3) Chaque cas se construit, ses conditions limites sélectionnent des
//       particules, et 30 pas tournent sans divergence.
//   (4) Fichiers de cas TOML : écrire puis relire redonne le même cas ; les
//       fichiers livrés dans solver/cases/ sont identiques aux cas du code ;
//       une clé inconnue, une valeur hors liste ou une mauvaise dimension
//       donnent un message d'erreur clair.
//   (5) Montée progressive des vitesses imposées (t_rampe) : la vitesse suit
//       le profil 1 − cos, le travail extérieur garde le bilan d'énergie
//       fermé, et la clé passe par le fichier TOML. Symétrie (methode.symetrie) :
//       barre doublée, quantité de mouvement totale nulle.
// =============================================================================
#include "CaseIO.hpp"
#include "Cases.hpp"
#include "Kernel.hpp"
#include "Solver.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace {

int failures = 0;

void expect(const std::string& what, bool ok) {
  std::printf("  [%s] %s\n", ok ? " OK " : "ECHEC", what.c_str());
  if (!ok) ++failures;
}

// Tous les réglages du solveur (hors particules) dans une chaîne : deux
// solveurs réglés pareil donnent la même chaîne.
std::string settings(const Solver& s) {
  char b[1024];
  std::snprintf(b, sizeof b,
                "d=%g sch=%d pos=%d vci=%d kin=%d sm=%d auto=%d S=%g rv=%d mi=%d rm=%d tau=%g | g=%g,%g | "
                "mur=%d ax=%d pos=%g mu=%g | outil=%d v=%g | rup=%d FS=%g ST=%g | cond=%d N=%d | "
                "mat=%s pl=%d eos=%d k=%g | boite=%d ech=%g",
                s.supportFactor, int(s.scheme), int(s.posUpdate), int(s.useVCI), int(s.kin), s.smStep,
                int(s.autoDt), s.cflS, int(s.resetVelocity), s.matchIterations, int(s.rateMeasure), s.rateFilterTau,
                s.gravity[0], s.gravity[DIM - 1], int(s.wallEnabled), s.wallAxis, s.wallPos, s.wallMu,
                int(s.tool.enabled), s.tool.vel, int(s.bondFailure), s.bondFS, s.bondStretch, int(s.conduction),
                s.thermalEvery, s.mat.name.c_str(), int(s.mat.plastic), int(s.mat.eosGruneisen), s.mat.kappa,
                int(kernel::boxSupport()), kernel::axisScale().maxCoeff());
  return b;
}

void testDefaults() {
  std::printf("\n(1) Valeurs par defaut : CaseParams{} == Solver{}\n");
  Solver fresh;
  fresh.mat = CaseParams().mat;
  const std::string ref = settings(fresh);
  Solver s;
  applySettings(CaseParams(), s);
  const std::string got = settings(s);
  if (got != ref) std::printf("    Solver     : %s\n    CaseParams : %s\n", ref.c_str(), got.c_str());
  expect("memes reglages", got == ref);
}

void testNoLeak() {
  std::printf("\n(2) Aucune option ne passe d'un cas au suivant\n");
  Solver ref;
  buildSolver(caseTaylor(true), ref);
  const std::string want = settings(ref);
  std::vector<CaseParams> before = {caseTraction(), caseTaylorFrottementEos(), caseOndeBarre()};
  if (DIM == 2) before.push_back(caseCoupe());
  CaseParams box = caseOndeBarre(); // modifie les variables globales du noyau
  box.id = "onde_support_boite";
  box.method.boxSupport = true;
  box.geom.dzAxis = 1.5 * box.geom.dx;
  before.push_back(box);
  for (const CaseParams& b : before) {
    Solver s;
    buildSolver(b, s);
    s.step(s.stableTimeStep()); // un pas : la dynamique est préparée avec ces options
    buildSolver(caseTaylor(true), s);
    const std::string got = settings(s);
    if (got != want) std::printf("    attendu : %s\n    obtenu  : %s\n", want.c_str(), got.c_str());
    expect(b.id + " puis taylor_cuivre : reglages identiques a un solveur neuf", got == want);
    expect(b.id + " puis taylor_cuivre : meme nombre de particules et de liens",
           s.p.size() == ref.p.size() && s.p.nbr.size() == ref.p.nbr.size());
  }
}

void testEachCase() {
  std::printf("\n(3) Chaque cas se construit et tourne 30 pas\n");
  for (const CaseParams& c : allCases()) {
    Solver s;
    buildSolver(c, s);
    int bc = 0;
    for (int i = 0; i < s.p.size(); ++i) bc += s.p.bcType[i] != BC_FREE;
    for (int k = 0; k < 30 && !s.diverged; ++k) s.step(s.autoDt ? s.stableTimeStep() : manualTimeStep(c, s));
    std::printf("    %-24s etape %-4s : %6d particules, %5d sous CL, %s\n", c.id.c_str(), c.step.c_str(), s.p.size(),
                bc, s.diverged ? s.divergenceMessage.c_str() : "30 pas OK");
    expect(c.id + " : particules generees", s.p.size() > 0);
    expect(c.id + " : CL appliquees si le cas en a", c.bc.rules.empty() || bc > 0);
    expect(c.id + " : pas de divergence", !s.diverged);
    expect(c.id + " : titre et etape renseignes", !c.title.empty() && !c.step.empty() && !c.expect.empty());
  }
}

void testToml() {
  std::printf("\n(4) Fichiers de cas TOML (dossier %s)\n", casesDir().c_str());
  for (const CaseParams& c : allCases()) {
    const std::string t1 = caseToToml(c);
    CaseParams r;
    std::string err;
    const bool ok = readCaseString(t1, r, err, c.id);
    if (!ok) std::printf("    %s\n", err.c_str());
    expect(c.id + " : ecrire puis relire redonne le meme cas", ok && caseToToml(r) == t1);
    // le solveur construit depuis le fichier est le même
    Solver a, b;
    buildSolver(c, a);
    buildSolver(r, b);
    expect(c.id + " : meme solveur (reglages, particules, CL, vitesses)",
           settings(a) == settings(b) && a.p.size() == b.p.size() && a.p.v == b.p.v && a.p.bcType == b.p.bcType);
    // le fichier livré
    CaseParams f;
    const std::string path = casesDir() + "/" + c.id + ".toml";
    const bool okf = readCaseFile(path, f, err);
    if (!okf) std::printf("    %s\n", err.c_str());
    expect(c.id + " : " + path + " identique au cas du code", okf && caseToToml(f) == t1);
  }
  // Erreurs : message clair, et le cas n'est pas accepté
  struct Bad {
    const char* text;
    const char* want; // morceau attendu du message
  } bad[] = {{"[geometrie]\ndxx = 1e-3\n", "cle inconnue 'dxx'"},
             {"[methode]\nschema = \"SPH\"\n", "'schema' doit valoir"},
             {"[geometrie]\ndx = \"0.5\"\n", "'dx' doit etre un nombre"},
             {"dimension = 5\n", "cas reserve au calcul 5D"},
             {"[materiau]\nbase = \"acier\"\n", "materiau.base doit valoir"},
             {"[geometrie\ndx = 1\n", "ligne 1"}};
  for (const Bad& x : bad) {
    CaseParams c;
    std::string err;
    const bool ok = readCaseString(x.text, c, err, "essai");
    std::printf("    -> %s\n", err.c_str());
    expect(std::string("refuse avec un message clair : ") + x.want, !ok && err.find(x.want) != std::string::npos);
  }
  // Un fichier minimal : tout le reste prend la valeur par défaut
  CaseParams c;
  std::string err;
  expect("fichier minimal accepte, valeurs par defaut ailleurs",
         readCaseString("titre = \"mini\"\n[geometrie]\ndx = 1e-3\n", c, err) && c.geom.dx == 1e-3 &&
             c.method.smStep == MethodParams().smStep && !c.physics.bondFailure);
}

void testRampAndMirror() {
  std::printf("\n(5) Montee en vitesse progressive (t_rampe) et symetrie\n");
  CaseParams c = caseTraction();
  c.physics.bondFailure = false;
  const double tR = 1e-4;
  for (BCRule& r : c.bc.rules) r.tRamp = tR;
  c.bc.v0LinearAxis = -1; // départ au repos : seule la rampe met en mouvement
  Solver s;
  buildSolver(c, s);
  int K = -1; // la particule pilotée la plus à droite (vitesse finale +10 m/s selon x)
  for (int i = 0; i < s.p.size(); ++i)
    if (s.p.bcType[i] == BC_VELOCITY && (K < 0 || s.p.X0[i][0] > s.p.X0[K][0])) K = i;
  expect("au depart, les particules pilotees sont au repos", K >= 0 && s.p.v[K].norm() == 0);
  double vHalf = 0, tHalf = 0;
  bool got = false;
  while (s.time < 1.2 * tR) {
    const double dt = s.stableTimeStep();
    if (!got && s.time + dt > 0.5 * tR) {
      got = true;
      s.step(dt);
      vHalf = s.p.v[K][0];
      tHalf = s.time - 0.5 * dt; // milieu du pas
      continue;
    }
    s.step(dt);
  }
  const double expected = rampFactor(tHalf, tR) * 10.0;
  std::printf("    vitesse a t = %.3g s : %.4f m/s (profil 1 - cos : %.4f) ; a la fin : %.4f ; bilan %.2e\n", tHalf,
              vHalf, expected, s.p.v[K][0], s.energyBalance());
  expect("a mi-rampe, la vitesse suit le profil", std::abs(vHalf - expected) < 1e-9);
  expect("apres la rampe, vitesse finale atteinte", std::abs(s.p.v[K][0] - 10.0) < 1e-12);
  expect("bilan d'energie ferme avec le travail exterieur (< 1e-2)", std::abs(s.energyBalance()) < 1e-2);
  CaseParams back;
  std::string err;
  expect("t_rampe relu dans le fichier TOML", readCaseString(caseToToml(c), back, err) && back.bc.rules[0].tRamp == tR);

  CaseParams t = caseTaylor(true);
  t.method.mirrorWall = true;
  Solver m, w;
  buildSolver(t, m);
  buildSolver(caseTaylor(true), w);
  Vec P = Vec::Zero();
  for (int i = 0; i < m.p.size(); ++i) P += m.p.m[i] * m.p.v[i];
  std::printf("    symetrie : %d particules (barre seule %d), |qdm| / (M v0) = %.1e\n", m.p.size(), w.p.size(),
              P.norm() / (2 * 190.0 * [&] { double M = 0; for (double x : w.p.m) M += x; return M; }()));
  expect("symetrie : barre doublee", m.p.size() == 2 * w.p.size());
  expect("symetrie : le mur est remplace par le plan de symetrie", !m.wallEnabled);
  expect("symetrie : quantite de mouvement totale nulle", P.norm() < 1e-9 * 190.0 * m.p.size());
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_cases (DIM = %d) ===\n", DIM);
  testDefaults();
  testNoLeak();
  testEachCase();
  testToml();
  testRampAndMirror();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
