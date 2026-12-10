// =============================================================================
// test_regions.cpp — régions nommées, fonctions du temps, CL et CI par région
// (outils, phase 1 ; fiche docs/etapes/09_regions_CL_CI.md)
// =============================================================================
//   (1) Fonctions du temps : constante, rampe (1 − cos et linéaire), table
//       (interpolation linéaire, valeurs des bouts), sinus.
//   (2) Sélection des régions : boîte, sphère, cylindre, demi-espace, tranche,
//       combinaisons ou / et / sauf (comptées à la main) ; surface libre :
//       aire totale de chaque face = aire exacte, Σ a = 0 (surface fermée).
//   (3) Fichier TOML : écrire puis relire redonne le même cas ; un nom de
//       région inconnu donne une erreur claire.
//   (4) Compression d'un bloc sur appuis glissants (déplacement imposé en x
//       sur une face, rouleaux sur les faces opposées) : état UNIFORME
//       σ_xx = E' ε, autres contraintes ≈ 0 (E' = E en 3D, E/(1−ν²) en
//       déformations planes).
//   (5) Pression p sur une face : σ_xx = −p dans tout le bloc ; avec les
//       normales de la surface libre, force totale = p × aire.
//   (6) Force F imposée sur un bloc libre : variation de quantité de
//       mouvement = ∫ F dt (à la précision machine).
//   (7) Températures imposées aux deux bouts d'une barre (conduction seule) :
//       profil stationnaire linéaire.
//   (8) Barre pré-écrouie (ε̄p0) en traction : la plasticité démarre à
//       σ_VM = JC(ε̄p0) = A + B ε̄p0^n (et à A sans pré-écrouissage).
//   (9) Contraintes résiduelles non auto-équilibrées : avertissement.
// =============================================================================
#include "CaseIO.hpp"
#include "Material.hpp"
#include "Regions.hpp"
#include "Run.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace {

int failures = 0;

void expect(const std::string& what, bool ok) {
  std::printf("  [%s] %s\n", ok ? " OK " : "ECHEC", what.c_str());
  if (!ok) ++failures;
}
void expectNear(const std::string& what, double v, double ref, double tol) {
  const double e = std::abs(v - ref) / std::max(std::abs(ref), 1e-300);
  std::printf("  [%s] %-58s %12.5g  (attendu %.5g, ecart %.2e <= %.0e)\n", e <= tol ? " OK " : "ECHEC", what.c_str(), v,
              ref, e, tol);
  if (!(e <= tol)) ++failures;
}

// En-tête commun : bloc de cuivre élastique (fichier de cas minimal)
std::string head(double Lx, double Ly, double Lz, double dx, bool plastic = false) {
  char b[1200];
  std::snprintf(b, sizeof b,
                "id = \"test_regions\"\n"
                "[geometrie]\nforme = \"boite\"\nLx = %.17g\nLy = %.17g\nLz = %.17g\ndx = %.17g\ndx_2d = %.17g\n"
                "[materiau]\nbase = \"cuivre_OFHC\"\nplasticite = %s\nC = 0.0\n"
                "[methode]\ncinematique = \"grandes\"\n",
                Lx, Ly, Lz, dx, dx, plastic ? "true" : "false");
  return b;
}

bool load(const std::string& text, CaseParams& c) {
  std::string err;
  if (!readCaseString(text, c, err, "test")) {
    std::printf("  erreur de lecture : %s\n", err.c_str());
    ++failures;
    return false;
  }
  return true;
}

// Rouleaux sur les faces min (chaque face bloquée dans sa direction normale)
std::string rollers() {
  std::string s;
  const char* ax[3] = {"x", "y", "z"};
  for (int d = 0; d < DIM; ++d) {
    s += std::string("[[conditions.region]]\nnom = \"min_") + ax[d] + "\"\nforme = \"tranche\"\naxe = \"" + ax[d] +
         "\"\ncote = \"min\"\n";
    s += std::string("[[conditions.cl]]\nregion = \"min_") + ax[d] + "\"\ntype = \"encastre\"\ncomposantes = [\"" +
         ax[d] + "\"]\n";
  }
  return s;
}

// Contrainte moyenne et écart-type de σ_xx sur les particules INTÉRIEURES
// (hors couches pilotées x min / x max : leur contrainte est calculée avec un
// voisinage d'un seul côté, voir fiche 09 §6) ; ε_xx intérieure = pente de
// u_x(X) (moindres carrés)
void stressStats(const Solver& s, Eigen::Matrix3d& mean, double& sdxx, double& epsxx) {
  const int n = s.p.size();
  double lo = 1e9, hi = -1e9;
  for (const Vec& X : s.p.X0) lo = std::min(lo, X[0]), hi = std::max(hi, X[0]);
  auto inner = [&](int i) { return s.p.X0[i][0] > lo + 0.6 * s.p.dx && s.p.X0[i][0] < hi - 0.6 * s.p.dx; };
  mean.setZero();
  int m = 0;
  double sx = 0, su = 0, sxx = 0, sxu = 0;
  for (int i = 0; i < n; ++i)
    if (inner(i)) {
      mean += s.p.sigma[i];
      ++m;
      const double X = s.p.X0[i][0], u = s.p.x[i][0] - X;
      sx += X, su += u, sxx += X * X, sxu += X * u;
    }
  mean /= m;
  epsxx = (m * sxu - sx * su) / (m * sxx - sx * sx);
  double v = 0;
  for (int i = 0; i < n; ++i)
    if (inner(i)) v += std::pow(s.p.sigma[i](0, 0) - mean(0, 0), 2);
  sdxx = std::sqrt(v / m);
}

// -----------------------------------------------------------------------------
void testFunctions() {
  std::printf("\n(1) Fonctions du temps\n");
  TimeFunction c;
  c.kind = FuncKind::Constant;
  c.value = 2.5;
  expect("constante = 2.5", c.eval(7.0) == 2.5);
  TimeFunction r;
  r.kind = FuncKind::Ramp;
  r.duration = 2.0;
  expect("rampe 1-cos : f(0)=0, f(1)=0.5, f(2)=f(5)=1",
         r.eval(0) == 0 && std::abs(r.eval(1) - 0.5) < 1e-15 && r.eval(2) == 1 && r.eval(5) == 1);
  r.linear = true;
  expect("rampe lineaire : f(0.5) = 0.25", std::abs(r.eval(0.5) - 0.25) < 1e-15);
  TimeFunction t;
  t.kind = FuncKind::Table;
  t.t = {0.0, 1.0, 3.0};
  t.f = {0.0, 2.0, -2.0};
  expect("table : f(0.25)=0.5, f(2)=0, f(2.5)=-1", std::abs(t.eval(0.25) - 0.5) < 1e-15 &&
                                                       std::abs(t.eval(2.0)) < 1e-15 &&
                                                       std::abs(t.eval(2.5) + 1.0) < 1e-15);
  expect("table : bouts f(-1)=0, f(1)=2 (noeud), f(9)=-2", t.eval(-1) == 0 && t.eval(1.0) == 2.0 && t.eval(9) == -2);
  TimeFunction s;
  s.kind = FuncKind::Sine;
  s.amp = 3;
  s.freq = 50;
  s.offset = 1;
  expect("sinus : f(1/200 s) = 1 + 3 = 4", std::abs(s.eval(1.0 / 200) - 4.0) < 1e-12);
}

// -----------------------------------------------------------------------------
void testSelection() {
  std::printf("\n(2) Selection des regions\n");
  const double dx = 1e-3;
  CaseParams c;
  if (!load(head(10e-3, 6e-3, 6e-3, dx) +
                "[[conditions.region]]\nnom = \"b\"\nforme = \"boite\"\nmin = [0.0, 0.0, 0.0]\nmax = [3e-3, 2e-3, 2e-3]\n"
                "[[conditions.region]]\nnom = \"s\"\nforme = \"sphere\"\ncentre = [5e-3, 3e-3, 3e-3]\nrayon = 2.2e-3\n"
                "[[conditions.region]]\nnom = \"c\"\nforme = \"cylindre\"\ncentre = [5e-3, 3e-3, 3e-3]\nrayon = 1.6e-3\n"
                "axe = \"x\"\nhauteur = 4e-3\n"
                "[[conditions.region]]\nnom = \"h\"\nforme = \"demi_espace\"\npoint = [7e-3, 0.0, 0.0]\nnormale = [1.0, 0.0, 0.0]\n"
                "[[conditions.region]]\nnom = \"t\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\nepaisseur_dx = 1.5\n"
                "[[conditions.region]]\nnom = \"b_ou_h\"\nforme = \"boite\"\nmin = [1, 1, 1]\nmax = [0, 0, 0]\nou = [\"b\", \"h\"]\n"
                "[[conditions.region]]\nnom = \"h_sauf_t\"\nforme = \"tout\"\net = \"h\"\nsauf = \"t\"\n"
                "[[conditions.region]]\nnom = \"boucle\"\nforme = \"tout\"\nsauf = \"boucle\"\n"
                "[[conditions.region]]\nnom = \"surf\"\nforme = \"surface_libre\"\n",
            c))
    return;
  Solver s;
  buildSolver(c, s);
  const ParticleSet& p = s.p;
  const int n = p.size();
  std::vector<Vec> areas;
  auto count = [&](const std::string& name) {
    std::vector<char> sel;
    std::string err;
    if (!selectRegion(c.bc.regions, name, p, areas, sel, err)) return -1;
    return (int)std::count(sel.begin(), sel.end(), 1);
  };
  // comptes à la main sur X0
  int nb = 0, ns = 0, nc = 0, nh = 0, nt = 0, nbh = 0, nhst = 0, nsurf = 0;
  Vec lo = p.X0[0], hi = p.X0[0];
  for (const Vec& X : p.X0) lo = lo.cwiseMin(X), hi = hi.cwiseMax(X);
  Vec ctr = Vec::Constant(3e-3);
  ctr[0] = 5e-3;
  for (const Vec& X : p.X0) {
    const bool b = X[0] <= 3e-3 && X[1] <= 2e-3 && (DIM == 2 || X[DIM - 1] <= 2e-3) && X.minCoeff() >= 0;
    nb += b;
    ns += (X - ctr).norm() <= 2.2e-3;
    Vec d = X - ctr;
    if (DIM == 3) {
      const double al = d[0];
      d[0] = 0;
      nc += d.norm() <= 1.6e-3 && std::abs(al) <= 2e-3;
    } else {
      nc += d.norm() <= 1.6e-3;
    }
    const bool h = X[0] >= 7e-3, t = X[0] > hi[0] - 1.5 * dx;
    nh += h;
    nt += t;
    nbh += b || h;
    nhst += h && !t;
    bool surf = false;
    for (int k = 0; k < DIM; ++k) surf = surf || X[k] < lo[k] + 0.5 * dx || X[k] > hi[k] - 0.5 * dx;
    nsurf += surf;
  }
  std::printf("    %d particules ; boite %d, sphere %d, cylindre %d, demi-espace %d, tranche %d\n", n, nb, ns, nc, nh, nt);
  expect("boite", count("b") == nb && nb > 0);
  expect("sphere", count("s") == ns && ns > 0);
  expect("cylindre", count("c") == nc && nc > 0);
  expect("demi-espace", count("h") == nh && nh > 0);
  expect("tranche (1.5 dx : deux couches)", count("t") == nt && nt > 0);
  expect("ou", count("b_ou_h") == nbh);
  expect("et + sauf", count("h_sauf_t") == nhst && nhst > 0);
  {
    std::vector<char> sel;
    std::string err;
    const bool ok = selectRegion(c.bc.regions, "boucle", p, areas, sel, err);
    expect("region qui s'utilise elle-meme : erreur (" + err + ")", !ok && !err.empty());
  }
  const int cs = count("surf");
  std::printf("    surface libre : %d particules detectees, %d sur la couche exterieure\n", cs, nsurf);
  expect("surface libre = couche exterieure", cs == nsurf);
  // aires : chaque face, Σ a·e (particules de la face) = aire exacte ; Σ a = 0
  areas = surfaceAreaVectors(p);
  Vec tot = Vec::Zero();
  double maxRel = 0;
  for (int k = 0; k < DIM; ++k)
    for (int side = 0; side < 2; ++side) {
      double A = 0;
      for (int i = 0; i < n; ++i) {
        const double ai = areas[i][k] * (side ? 1 : -1);
        if (ai > 0) A += ai;
      }
      double exact = 1;
      for (int j = 0; j < DIM; ++j)
        if (j != k) exact *= (hi[j] - lo[j] + dx);
      maxRel = std::max(maxRel, std::abs(A - exact) / exact);
    }
  double Atot = 0;
  for (const Vec& a : areas) tot += a, Atot += a.norm();
  std::printf("    aire de chaque face : ecart max %.2f %% ; |somme a| / somme |a| = %.1e\n", 100 * maxRel,
              tot.norm() / Atot);
  expect("aire de chaque face a 5 % pres", maxRel < 0.05);
  expect("surface fermee : somme des vecteurs aire = 0", tot.norm() < 1e-9 * Atot);
}

// -----------------------------------------------------------------------------
void testToml() {
  std::printf("\n(3) Fichier TOML : ecrire puis relire\n");
  CaseParams c;
  const std::string text = head(10e-3, 4e-3, 4e-3, 1e-3) + rollers() +
                           "[[conditions.region]]\nnom = \"bout\"\nforme = \"boite\"\nmin = [9e-3, 0, 0]\nmax = [1, 1, 1]\n"
                           "[[conditions.region]]\nnom = \"peau\"\nforme = \"surface_libre\"\nsauf = [\"bout\"]\n"
                           "[[conditions.fonction]]\nnom = \"monte\"\ntype = \"table\"\nt = [0.0, 1e-5, 2e-5]\nf = [0.0, 1.0, 0.5]\n"
                           "[[conditions.fonction]]\nnom = \"vib\"\ntype = \"sinus\"\namplitude = 2.0\nfrequence = 1000.0\n"
                           "[[conditions.cl]]\nregion = \"bout\"\ntype = \"vitesse\"\nvitesse = [1.0, 0.0, 0.0]\n"
                           "composantes = [\"x\"]\nfonction = \"monte\"\n"
                           "[[conditions.cl]]\nregion = \"peau\"\ntype = \"pression\"\npression = 1e6\nfonction = \"vib\"\n"
                           "[[conditions.ci]]\nregion = \"bout\"\ntemperature = 400.0\nepsp = 0.2\n"
                           "contrainte = [1e6, 0, 0, 0, 0, 0]\n";
  if (!load(text, c)) return;
  expect("4 regions lues + rouleaux", (int)c.bc.regions.size() == DIM + 2);
  expect("2 fonctions, CL et CI", c.bc.functions.size() == 2 && (int)c.bc.regionBCs.size() == DIM + 2 &&
                                      c.bc.regionICs.size() == 1);
  const std::string w1 = caseToToml(c);
  CaseParams c2;
  std::string err;
  const bool ok = readCaseString(w1, c2, err, "relu");
  expect("relecture sans erreur " + err, ok);
  expect("ecrire(relire(ecrire(cas))) = ecrire(cas)", ok && caseToToml(c2) == w1);
  CaseParams bad;
  expect("region inconnue : erreur claire",
         !readCaseString(head(1e-2, 4e-3, 4e-3, 1e-3) + "[[conditions.cl]]\nregion = \"nulle_part\"\ntype = \"encastre\"\n",
                         bad, err, "x") &&
             err.find("nulle_part") != std::string::npos);
  expect("fonction inconnue : erreur claire",
         !readCaseString(head(1e-2, 4e-3, 4e-3, 1e-3) +
                             "[[conditions.region]]\nnom = \"a\"\nforme = \"tout\"\n"
                             "[[conditions.cl]]\nregion = \"a\"\ntype = \"encastre\"\nfonction = \"f\"\n",
                         bad, err, "x") &&
             err.find("fonction inconnue") != std::string::npos);
}

// -----------------------------------------------------------------------------
// Bloc élastique, chargement lent (rampe sur ~25 allers-retours d'onde) puis
// maintien ; on moyenne l'état sur la fin du maintien
struct Quasi {
  Eigen::Matrix3d mean;
  double sd = 0, L = 0, eps = 0;
  double Eeff = 0;
};
Quasi quasiStatic(const std::string& extra, double dx, double tRamp, double tEnd) {
  Quasi q;
  CaseParams c;
  if (!load(head(8e-3, 4e-3, 4e-3, dx) + rollers() + extra + "[simulation]\nt_final = " + std::to_string(tEnd) + "\n",
            c))
    return q;
  (void)tRamp;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  Eigen::Matrix3d acc = Eigen::Matrix3d::Zero();
  double accSd = 0, accEps = 0;
  int na = 0;
  while (!run.done()) {
    run.step();
    if (s.time > 0.75 * tEnd) {
      Eigen::Matrix3d m;
      double sd, e;
      stressStats(s, m, sd, e);
      acc += m;
      accEps += e;
      accSd += sd;
      ++na;
    }
  }

  q.mean = acc / std::max(na, 1);
  q.sd = accSd / std::max(na, 1);
  q.eps = accEps / std::max(na, 1);
  double lo = 1e9, hi = -1e9;
  for (const Vec& X : s.p.X0) lo = std::min(lo, X[0]), hi = std::max(hi, X[0]);
  q.L = hi - lo;
  const double E = s.mat.E, nu = s.mat.nu;
  q.Eeff = DIM == 3 ? E : E / (1 - nu * nu);
  return q;
}

void testCompression() {
  std::printf("\n(4) Compression sur appuis glissants : etat uniforme\n");
  const double u = 4e-6, dx = 0.5e-3;
  const std::string extra = "[[conditions.region]]\nnom = \"max_x\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\n"
                            "[[conditions.fonction]]\nnom = \"r\"\ntype = \"rampe\"\nduree = 2e-5\n"
                            "[[conditions.cl]]\nregion = \"max_x\"\ntype = \"deplacement\"\ndeplacement = [-4e-6, 0.0, 0.0]\n"
                            "composantes = [\"x\"]\nfonction = \"r\"\n";
  const Quasi q = quasiStatic(extra, dx, 2e-5, 3e-5);
  const double eps = q.eps, ref = q.Eeff * eps;
  std::printf("    eps impose (moyen) = %.3e ; eps interieur = %.3e\n", -u / q.L, eps);
  std::printf("    eps = %.3e ; sigma moyen xx = %.4g, yy = %.3g, zz = %.3g, xy = %.3g MPa\n", eps, q.mean(0, 0) / 1e6,
              q.mean(1, 1) / 1e6, q.mean(2, 2) / 1e6, q.mean(0, 1) / 1e6);
  expectNear("sigma_xx interieur = E' eps_xx interieur", q.mean(0, 0), ref, 0.02);
  expectNear("eps interieur ~ eps impose (couches d'extremite comprises)", eps, -u / q.L, 0.06);
  expect("sigma_yy, sigma_xy ~ 0 (< 3 % de sigma_xx)",
         std::abs(q.mean(1, 1)) < 0.03 * std::abs(ref) && std::abs(q.mean(0, 1)) < 0.03 * std::abs(ref));
  if (DIM == 3) expect("sigma_zz ~ 0", std::abs(q.mean(2, 2)) < 0.03 * std::abs(ref));
  std::printf("    uniformite : ecart-type de sigma_xx / |sigma_xx| = %.2f %%\n", 100 * q.sd / std::abs(ref));
  expect("etat uniforme (ecart-type < 3 %)", q.sd < 0.03 * std::abs(ref));
}

void testPressure() {
  std::printf("\n(5) Pression sur une face : sigma_xx = -p\n");
  const double P = 20e6, dx = 0.5e-3;
  const std::string extra = "[[conditions.region]]\nnom = \"face\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\n"
                            "[[conditions.fonction]]\nnom = \"r\"\ntype = \"rampe\"\nduree = 2e-5\n"
                            "[[conditions.cl]]\nregion = \"face\"\ntype = \"pression\"\npression = 2e7\n"
                            "normale = [1.0, 0.0, 0.0]\nfonction = \"r\"\n";
  const Quasi q = quasiStatic(extra, dx, 2e-5, 3e-5);
  std::printf("    sigma moyen xx = %.4g MPa (p = %.4g MPa), ecart-type %.2f %%\n", q.mean(0, 0) / 1e6, P / 1e6,
              100 * q.sd / P);
  expectNear("sigma_xx moyen = -p", q.mean(0, 0), -P, 0.03);
  // normales de la surface libre : force totale sur la face x max = p × aire
  CaseParams c;
  if (!load(head(8e-3, 4e-3, 4e-3, dx) + extra.substr(0, extra.find("normale")) + "fonction = \"r\"\n", c)) return;
  Solver s;
  buildSolver(c, s);
  Vec F = Vec::Zero();
  for (const auto& L : s.loads)
    for (const Vec& w : L.w) F += w;
  double lo = 1e9, hi = -1e9, A = 1;
  for (int k = 1; k < DIM; ++k) {
    lo = 1e9, hi = -1e9;
    for (const Vec& X : s.p.X0) lo = std::min(lo, X[k]), hi = std::max(hi, X[k]);
    A *= hi - lo + dx;
  }
  std::printf("    normales de la surface libre : force totale (%.4g, %.3g) N, p A = %.4g N\n", F[0], F[1], P * A);
  expectNear("force totale selon x = -p A (normales detectees)", F[0], -P * A, 0.05);
}

void testForce() {
  std::printf("\n(6) Force imposee : variation de quantite de mouvement = integrale de F dt\n");
  CaseParams c;
  if (!load(head(6e-3, 3e-3, 3e-3, 0.5e-3) +
                "[[conditions.region]]\nnom = \"bout\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\n"
                "[[conditions.fonction]]\nnom = \"s\"\ntype = \"sinus\"\namplitude = 1.0\nfrequence = 2e5\ndecalage = 1.0\n"
                "[[conditions.cl]]\nregion = \"bout\"\ntype = \"force\"\nforce = [100.0, 30.0, 0.0]\nfonction = \"s\"\n"
                "[simulation]\nt_final = 1e-5\n",
            c))
    return;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  // saute-mouton : la force F(t^n) fait passer û̇ de t^{n−1/2} à t^{n+1/2}
  // (premier pas : demi-pas, de 0 à Δt/2) ; Σ F(t^n) Δt^n est l'impulsion exacte
  // du schéma, ∫ F dt celle du problème continu (écart en O(Δt))
  const Vec F0 = Vec::UnitX() * 100.0 + Vec::UnitY() * 30.0;
  auto f = [](double t) { return 1.0 + std::sin(2 * M_PI * 2e5 * t); };
  Vec I = Vec::Zero();
  double tEnd = 0;
  while (!run.done()) {
    const double dt = run.timeStep();
    I += (s.stepCount == 0 ? 0.5 * dt : dt) * f(s.time) * F0;
    run.step();
    tEnd = s.time - 0.5 * dt; // instant de la vitesse û̇
  }
  const double w = 2 * M_PI * 2e5;
  const Vec Iex = (tEnd + (1 - std::cos(w * tEnd)) / w) * F0;
  Vec P = Vec::Zero();
  for (int i = 0; i < s.p.size(); ++i) P += s.dyn.mhat[i] * s.dyn.vhat[i]; // P = Σ m̂ û̇ (MC-SPG)
  std::printf("    P = Σ m̂ û̇ = (%.8g, %.8g) ; Σ F Δt = (%.8g, %.8g) ; ∫ F dt = (%.8g, %.8g) N s\n", P[0], P[1], I[0], I[1],
              Iex[0], Iex[1]);
  expect("P = Σ F(t^n) Δt (a 1e-9 pres : aucune quantite de mouvement perdue)", (P - I).norm() < 1e-9 * I.norm());
  expect("P = ∫ F dt a 0.1 % pres", (P - Iex).norm() < 1e-3 * Iex.norm());
}

void testTemperature() {
  std::printf("\n(7) Temperatures imposees aux deux bouts : profil lineaire\n");
  // erreur en O(dx) (escalier pair / impair de l'intégration nodale, fiche 09 §6) :
  // on vérifie qu'elle est divisée par ~2 quand dx l'est, et < 4 % à dx = L/20
  double errs[2];
  int k = 0;
  for (double dx : {0.5e-3, 0.25e-3}) {
  const double L = 5e-3;
  CaseParams c;
  if (!load(head(L, 2e-3, 2e-3, dx) +
                "[physique]\nconduction = true\n"
                "[[conditions.region]]\nnom = \"g\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"min\"\n"
                "[[conditions.region]]\nnom = \"d\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\n"
                "[[conditions.fonction]]\nnom = \"chauffe\"\ntype = \"table\"\nt = [0.0, 0.2]\nf = [0.6, 1.0]\n"
                "[[conditions.cl]]\nregion = \"g\"\ntype = \"temperature\"\ntemperature = 500.0\nfonction = \"chauffe\"\n"
                "[[conditions.cl]]\nregion = \"d\"\ntype = \"temperature\"\ntemperature = 300.0\n"
                "[simulation]\nthermique_seule = true\nt_final = 0.8\n",
            c))
    return;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  run.runToEnd();
  double lo = 1e9, hi = -1e9;
  for (const Vec& X : s.p.X0) lo = std::min(lo, X[0]), hi = std::max(hi, X[0]);
  double err = 0;
  for (int i = 0; i < s.p.size(); ++i) {
    const double ex = 500.0 - 200.0 * (s.p.X0[i][0] - lo) / (hi - lo);
    err = std::max(err, std::abs(s.p.T[i] - ex));
  }
  std::printf("    dx = %.3g mm, t = %.2f s (%ld pas) : ecart max au profil lineaire = %.3f K (sur 200 K)\n", dx * 1e3,
              s.time, s.stepCount, err);
  errs[k++] = err;
  }
  const double order = std::log2(errs[0] / errs[1]);
  std::printf("    ordre de convergence = %.2f\n", order);
  expect("ecart en O(dx) (ordre >= 0.8)", order >= 0.8);
  expect("ecart < 4 % de Delta T a dx = L/20", errs[1] < 8.0);
}

// Traction lente ; renvoie σ_VM max au DERNIER pas élastique (juste avant que
// ε̄p n'augmente quelque part) : la limite d'élasticité, approchée par en dessous
// (au premier pas plastique, σ_VM = A + B Δε̄p^n dépasse déjà A de ~ B Δε̄p^0.31)
double yieldOnset(double epsp0) {
  CaseParams c;
  std::string ic;
  if (epsp0 > 0) ic = "[[conditions.ci]]\nregion = \"tout\"\nepsp = " + std::to_string(epsp0) + "\n";
  if (!load(head(8e-3, 4e-3, 4e-3, 0.5e-3, true) + rollers() +
                "[[conditions.region]]\nnom = \"tout\"\nforme = \"tout\"\n"
                "[[conditions.region]]\nnom = \"max_x\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"max\"\n"
                "[[conditions.fonction]]\nnom = \"r\"\ntype = \"rampe\"\nduree = 6e-5\nprofil = \"lineaire\"\n"
                "[[conditions.cl]]\nregion = \"max_x\"\ntype = \"deplacement\"\ndeplacement = [3e-5, 0.0, 0.0]\n"
                "composantes = [\"x\"]\nfonction = \"r\"\n" +
                ic + "[simulation]\nt_final = 6e-5\n",
            c))
    return 0;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  double last = 0;
  while (!run.done()) {
    run.step();
    double vm = 0;
    bool yielded = false;
    for (int i = 0; i < s.p.size(); ++i) {
      if (s.p.epsp[i] > epsp0 + 1e-12) yielded = true;
      vm = std::max(vm, vonMises(s.p.sigma[i]));
    }
    if (yielded) return last;
    last = vm;
  }
  return 0;
}

void testPrestrain() {
  std::printf("\n(8) Barre pre-ecrouie : la plasticite demarre a JC(eps_p0)\n");
  const Material m = cuivreOFHC();
  const double e0 = 0.1;
  const double jc0 = m.A, jc1 = m.A + m.B * std::pow(e0, m.n);
  const double y0 = yieldOnset(0.0), y1 = yieldOnset(e0);
  std::printf("    sans pre-ecrouissage : sigma_VM au seuil %.4g MPa (A = %.4g)\n", y0 / 1e6, jc0 / 1e6);
  std::printf("    eps_p0 = %.2f        : sigma_VM au seuil %.4g MPa (JC = %.4g)\n", e0, y1 / 1e6, jc1 / 1e6);
  expectNear("seuil sans pre-ecrouissage = A", y0, jc0, 0.03);
  expectNear("seuil pre-ecroui = A + B eps_p0^n", y1, jc1, 0.03);
}

void testResidual() {
  std::printf("\n(9) Contraintes residuelles non auto-equilibrees : avertissement\n");
  CaseParams c;
  if (!load(head(4e-3, 2e-3, 2e-3, 0.5e-3) +
                "[[conditions.region]]\nnom = \"tout\"\nforme = \"tout\"\n"
                "[[conditions.ci]]\nregion = \"tout\"\ncontrainte = [1e8, 0, 0, 0, 0, 0]\n"
                "[simulation]\nt_final = 1e-7\n",
            c))
    return;
  Solver s;
  buildSolver(c, s);
  s.step(1e-9);
  bool warned = false;
  for (const std::string& w : s.warnings) warned = warned || w.find("auto-equilibrees") != std::string::npos;
  std::printf("    desequilibre = %.0f %% de |sigma| dx^(d-1)\n", 100 * s.residualImbalance);
  expect("sigma uniforme (sigma n != 0 au bord) : avertissement", warned);
  expect("sigma initiale bien posee", std::abs(s.p.sigma[0](0, 0) - 1e8) < 1e8 * 0.01);
}

} // namespace

int main() {
  std::printf("=== test_regions (DIM = %d) ===\n", DIM);
  testFunctions();
  testSelection();
  testToml();
  testCompression();
  testPressure();
  testForce();
  testTemperature();
  testPrestrain();
  testResidual();
  std::printf("\n%s (%d echec%s)\n", failures ? "ECHEC" : "TOUT OK", failures, failures > 1 ? "s" : "");
  return failures ? 1 : 0;
}
