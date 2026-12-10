// =============================================================================
// test_tools.cpp — outils rigides analytiques et contact (fiche 10)
// =============================================================================
//   (1) Distances signées φ des six formes en des points connus, normales
//       unitaires (plan, sphère, cylindre, poinçon à bord arrondi, cône, matrice).
//   (2) Le mur plan [conditions.mur] et un outil plan [[outil]] à la même place
//       donnent EXACTEMENT le même calcul (barre de Taylor, particules au bit près).
//   (3) Hertz (3D) : sphère rigide sur un demi-espace élastique, quart de modèle
//       (plans de symétrie = appuis glissants de la fiche 09) :
//       F = 4/3 E* √R δ^{3/2}, E* = E / (1 − ν²) ; exposant 3/2.
//   (4) Poinçon plat cylindrique (3D) : F = 2 a E* δ (raideur de contact).
//   (5) Bloc qui glisse sur un plan avec frottement : effort tangentiel = μ × effort
//       normal ; décélération μ g.
//   (6) Non-pénétration : aucune particule libre dans un outil en fin de pas.
//   (7) Bilan d'énergie : travail de l'outil = énergie élastique stockée (Hertz :
//       W = 2/5 F δ) ; avec frottement, le bilan reste fermé.
// =============================================================================
#include "CaseIO.hpp"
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

bool load(const std::string& text, CaseParams& c) {
  std::string err;
  if (!readCaseString(text, c, err, "test")) {
    std::printf("  erreur de lecture : %s\n", err.c_str());
    ++failures;
    return false;
  }
  return true;
}

std::string num(double x) {
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", x);
  return b;
}
std::string vec3(double a, double b, double c) { return "[" + num(a) + ", " + num(b) + ", " + num(c) + "]"; }

// -----------------------------------------------------------------------------
void testShapes() {
  std::printf("\n(1) Distances signees des formes\n");
  auto mk = [](ToolShape s) {
    Tool T;
    T.shape = s;
    T.pos0 = Vec::Zero();
    T.axis = Vec::Zero();
    T.axis[DIM - 1] = 1.0; // e = axe long, vers la matière (z > 0)
    T.radius = 1.0;
    T.edgeRadius = 0.2;
    T.length = 3.0;
    T.innerRadius = 1.0;
    T.halfAngle = 45.0;
    T.h = 1e-6;
    T.reset();
    return T;
  };
  auto P = [](double lat, double z) {
    Vec x = Vec::Zero();
    x[0] = lat;
    x[DIM - 1] = z;
    return x;
  };
  double err = 0;
  auto chk = [&](const Tool& T, const Vec& x, double ref) {
    const double e = std::abs(T.sdf(x) - ref);
    if (e > 1e-12) std::printf("    %s en (%g, %g) : phi = %.6g, attendu %.6g\n", toolShapeName(T.shape), x[0], x[DIM - 1], T.sdf(x), ref);
    err = std::max(err, e);
  };
  const Tool pl = mk(ToolShape::Plane), sp = mk(ToolShape::Sphere), pu = mk(ToolShape::FlatPunch),
             co = mk(ToolShape::Cone), di = mk(ToolShape::Die);
  chk(pl, P(5, 0.3), 0.3);
  chk(pl, P(-2, -0.4), -0.4);
  chk(sp, P(0, 2.5), 1.5);
  chk(sp, P(0.6, 0.8), 0.0);
  chk(pu, P(0, 0.5), 0.5);        // devant la face plane
  chk(pu, P(0.5, -0.1), -0.1);    // dans le poinçon, près de la face
  chk(pu, P(1.5, -1.5), 0.5);     // à côté du corps
  chk(pu, P(1.0, 0.0), std::sqrt(2.0) * 0.2 - 0.2); // coin arrondi (r_b = 0.2)
  chk(co, P(0, 0.5), 0.5);        // devant la pointe
  chk(co, P(1.0, -1.0), 0.0);     // sur la génératrice (45°)
  chk(di, P(1.6, 0.5), 0.5);      // au-dessus de la face d'appui
  chk(di, P(0.0, -1.0), 1.0);     // au centre du trou : à R_i de la paroi
  chk(di, P(1.5, -1.0), -0.5);    // dans la matrice
  std::printf("    ecart max aux distances exactes : %.2e\n", err);
  expect("distances signees exactes (1e-12)", err < 1e-12);
  double nerr = 0;
  for (const Tool* T : {&sp, &pu, &co, &di})
    for (double a : {0.3, 1.1, 2.0})
      for (double z : {-0.7, 0.2, 0.9}) nerr = std::max(nerr, std::abs(T->normal(P(a, z)).norm() - 1.0));
  // arête de coupe (fiche 11) : e = −x (vitesse de coupe), copeau vers l'axe long ;
  // γ = 10°, α = 7°, faces de longueur 1. Distances aux faces calculées à la main.
  {
    Tool ed = mk(ToolShape::Edge);
    ed.axis = -Vec::UnitX();
    ed.rakeAngle = 10.0;
    ed.clearanceAngle = 7.0;
    ed.length = 1.0;
    ed.clearanceLength = 1.0;
    ed.edgeRadius = 0.0;
    ed.reset();
    const double g = 10 * M_PI / 180, a = 7 * M_PI / 180;
    // lat = x, z = axe long ; s = −x
    chk(ed, P(-0.3, 0.0), 0.3);                                                    // devant la pointe
    chk(ed, P(0.5, -0.2), std::abs(-0.5 * std::sin(a) - 0.2 * std::cos(a)));      // sous la face de dépouille
    chk(ed, P(-0.1, 0.5), 0.1 * std::cos(g) + 0.5 * std::sin(g));                 // devant la face de coupe
    ed.edgeRadius = 0.05; // l'arrondi ne déplace pas les faces
    chk(ed, P(0.5, -0.2), std::abs(-0.5 * std::sin(a) - 0.2 * std::cos(a)));
    chk(ed, P(-0.1, 0.5), 0.1 * std::cos(g) + 0.5 * std::sin(g));
    // fraise : pointe de la dent 1 sur le cercle de rayon R (dans le plan x, axe long en 2D)
    Tool fr = mk(ToolShape::Cutter);
    fr.radius = 1.0;
    fr.teeth = 3;
    fr.length = 0.2; // face de coupe de la dent (noyau de rayon R − 0.7 × 0.2)
    fr.edgeRadius = 0.0;
    fr.angle0 = 0.0;
    if (DIM == 3) fr.axis = Vec::UnitY(); // axe de rotation : y ; plan de coupe (z, x) pour planeFrame
    fr.reset();
    if (DIM == 2) {
      chk(fr, P(1.0, 0.0), 0.0); // pointe de la dent 1 (angle 0)
      chk(fr, P(1.2, 0.0), 0.2); // devant la pointe, radialement
    }
    {
      Vec q0 = Vec::Zero(); // (3D : la face de bout est en z = 0, on prend un point du corps)
      if (DIM == 3) q0 = -0.1 * fr.axis;
      expect("fraise : centre dans l'outil", fr.sdf(q0) < 0);
    }
    if (DIM == 3) {
      // fraise 3D (fiche 11) : extrudée de la face de bout (z = d·e = 0) à z = −H, H = 2 R
      // par défaut. Axe e = y ici : devant la face de bout, φ = distance à la face ;
      // derrière la queue, φ = z − (−H) ; sur le côté, la section.
      Vec q = Vec::Zero();
      q[1] = 0.3;
      chk(fr, q, 0.3); // 0.3 devant la face de bout, sur l'axe
      q[1] = -2.0 - 0.4;
      chk(fr, q, 0.4); // 0.4 derrière la queue
      q[1] = -1.0;
      Vec p1, p2;
      planeFrame(fr.axis, p1, p2);
      chk(fr, q + 1.2 * p1, 0.2); // 0.2 devant la pointe de la dent 1, à mi-hauteur
    }
    std::printf("    arete et fraise : ecart max %.2e\n", err);
    expect("arete (faces, pointe, arrondi) et fraise : distances exactes (1e-12)", err < 1e-12);
  }
  const Vec nf = pu.normal(P(0.3, 0.1));
  expect("normales unitaires ; normale de la face du poincon = axe",
         nerr < 1e-9 && std::abs(nf[DIM - 1] - 1.0) < 1e-6);
}

// -----------------------------------------------------------------------------
void testWallEqualsTool() {
  std::printf("\n(2) Mur plan = outil plan (barre de Taylor, au bit pres)\n");
  std::string err;
  CaseParams a, b;
  if (!readCaseFile(findCase("taylor_cuivre"), a, err)) {
    std::printf("  %s\n", err.c_str());
    ++failures;
    return;
  }
  a.out.autoExport = false;
  b = a;
  b.bc.wall = false;
  Tool T;
  T.name = "enclume";
  T.shape = ToolShape::Plane;
  T.pos0 = Vec::Zero();
  T.pos0[a.bc.wallAxis] = a.bc.wallPos;
  T.axis = Vec::Unit(a.bc.wallAxis);
  T.mu = a.bc.wallMu;
  T.reset();
  b.tools.push_back(T);
  Solver sa, sb;
  buildSolver(a, sa);
  buildSolver(b, sb);
  CaseRun ra(a, sa), rb(b, sb);
  ra.runToEnd();
  rb.runToEnd();
  bool same = sa.p.size() == sb.p.size();
  for (int i = 0; same && i < sa.p.size(); ++i) same = sa.p.x[i] == sb.p.x[i] && sa.p.epsp[i] == sb.p.epsp[i];
  std::printf("    %ld pas ; bilan d'energie : mur %.4e, outil %.4e\n", sa.stepCount, sa.energyBalance(),
              sb.energyBalance());
  expect("positions et eps_p identiques au bit pres", same);
  expect("meme bilan d'energie", std::abs(sa.energyBalance() - sb.energyBalance()) < 1e-12);
}

// -----------------------------------------------------------------------------
// Quart de modèle 3D (plans de symétrie x = 0 et y = 0, fond sur appui glissant)
// indenté par un outil (sphère ou poinçon plat) d'axe −z, déplacement imposé
// linéaire en t_charge puis maintien. Renvoie les efforts moyens (quart × 4).
struct Indent {
  std::vector<double> d, F; // course [m], effort total [N] (moyennes par fenêtre)
  double W = 0, Eint = 0, bilan = 0, pen = 0, minPhi = 0, E = 0, nu = 0;
};
Indent indent(const std::string& toolBlock, double W, double H, double dx, double delta, double tLoad) {
  Indent r;
  const std::string text =
      "id = \"indent\"\n[geometrie]\nforme = \"boite\"\nLx = " + num(W) + "\nLy = " + num(W) + "\nLz = " + num(H) +
      "\ndx = " + num(dx) + "\n[materiau]\nbase = \"cuivre_OFHC\"\nplasticite = false\n[methode]\ncinematique = \"grandes\"\n"
      "[[conditions.region]]\nnom = \"sx\"\nforme = \"tranche\"\naxe = \"x\"\ncote = \"min\"\n"
      "[[conditions.region]]\nnom = \"sy\"\nforme = \"tranche\"\naxe = \"y\"\ncote = \"min\"\n"
      "[[conditions.region]]\nnom = \"fond\"\nforme = \"tranche\"\naxe = \"z\"\ncote = \"min\"\n"
      "[[conditions.cl]]\nregion = \"sx\"\ntype = \"encastre\"\ncomposantes = [\"x\"]\n"
      "[[conditions.cl]]\nregion = \"sy\"\ntype = \"encastre\"\ncomposantes = [\"y\"]\n"
      "[[conditions.cl]]\nregion = \"fond\"\ntype = \"encastre\"\ncomposantes = [\"z\"]\n"
      "[[conditions.fonction]]\nnom = \"charge\"\ntype = \"table\"\nt = [0.0, " + num(tLoad) + ", " + num(1.3 * tLoad) +
      "]\nf = [0.0, 1.0, 1.0]\n" + toolBlock + "deplacement = [0.0, 0.0, " + num(-delta) +
      "]\nfonction = \"charge\"\n[simulation]\nt_final = " + num(1.3 * tLoad) + "\n";
  CaseParams c;
  if (!load(text, c)) return r;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  run.recordEvery = 10;
  run.runToEnd();
  const auto& h = run.curveHeader;
  const size_t kc = std::find(h.begin(), h.end(), c.tools[0].name + "_course") - h.begin();
  for (const auto& row : run.curves) {
    r.d.push_back(row[kc]); // course selon l'axe e = −z : positive en enfonçant
    r.F.push_back(4.0 * row[kc + 1]);
  }
  const Tool& T = s.dyn.tools[0];
  r.W = 4 * T.work;
  r.Eint = 4 * s.dyn.internalWork;
  r.bilan = s.energyBalance();
  r.pen = T.maxPenetration / dx;
  r.minPhi = 1e30;
  for (int i = 0; i < s.p.size(); ++i) r.minPhi = std::min(r.minPhi, T.sdf(s.p.x[i]));
  r.E = s.mat.E;
  r.nu = s.mat.nu;
  std::printf("    %d particules, %ld pas\n", s.p.size(), s.stepCount);
  if (s.diverged) std::printf("    %s\n", s.divergenceMessage.c_str());
  for (const std::string& w : s.warnings) std::printf("    avertissement : %s\n", w.c_str());
  return r;
}

// effort moyen (sur les fenêtres) pour une course proche de d
double forceAt(const Indent& r, double d) {
  double best = 1e30, F = 0;
  for (size_t k = 0; k < r.d.size(); ++k)
    if (std::abs(r.d[k] - d) < best) best = std::abs(r.d[k] - d), F = r.F[k];
  return F;
}

void testHertz() {
  std::printf("\n(3) Hertz : sphere rigide sur un demi-espace elastique (quart de modele)\n");
  const double R = 10e-3, dx = 0.125e-3, delta = 40e-6, W = 4e-3, H = 3e-3;
  const double ztop = H - 0.5 * dx; // centres de la couche du dessus : la surface de contact des particules
  const std::string tool = "[[outil]]\nnom = \"bille\"\nforme = \"sphere\"\nposition = " + vec3(0, 0, ztop + R) +
                           "\naxe = \"-long\"\nrayon = " + num(R) + "\n";
  const Indent r = indent(tool, W, H, dx, delta, 20e-6);
  const double Es = r.E / (1 - r.nu * r.nu);
  auto hertz = [&](double d) { return 4.0 / 3.0 * Es * std::sqrt(R) * std::pow(d, 1.5); };
  const double F1 = forceAt(r, delta), F05 = forceAt(r, 0.5 * delta);
  std::printf("    delta = %.0f um : F = %.4g N (Hertz %.4g) ; delta/2 : %.4g N (Hertz %.4g) ; a = %.2f mm = %.1f dx\n",
              delta * 1e6, F1, hertz(delta), F05, hertz(0.5 * delta), std::sqrt(R * delta) * 1e3,
              std::sqrt(R * delta) / dx);
  expectNear("F(delta) = 4/3 E* sqrt(R) delta^1.5", F1, hertz(delta), 0.15);
  const double expo = std::log(F1 / F05) / std::log(2.0);
  expectNear("exposant log F / log delta = 3/2", expo, 1.5, 0.12);
  std::printf("    travail de l'outil %.4g J ; energie interne %.4g J ; Hertz 2/5 F delta = %.4g J ; bilan %.2e\n", r.W,
              r.Eint, 0.4 * F1 * delta, r.bilan);
  expectNear("travail de l'outil = energie elastique stockee", r.W, r.Eint, 0.05);
  expect("bilan d'energie < 2 %", std::abs(r.bilan) < 0.02);
  std::printf("    penetration max avant correction %.3f dx ; min phi en fin de calcul %.2e m\n", r.pen, r.minPhi);
  expect("non-penetration : aucune particule dans l'outil en fin de pas", r.minPhi > -1e-12);
}

void testFlatPunch() {
  std::printf("\n(4) Poincon plat cylindrique : F = 2 a E* delta\n");
  const double a = 1e-3, dx = 0.125e-3, delta = 4e-6, W = 4e-3, H = 3e-3;
  const double ztop = H - 0.5 * dx;
  const std::string tool = "[[outil]]\nnom = \"poincon\"\nforme = \"poincon\"\nposition = " + vec3(0, 0, ztop) +
                           "\naxe = \"-long\"\nrayon = " + num(a) + "\nrayon_bord = 0.0\n";
  const Indent r = indent(tool, W, H, dx, delta, 20e-6);
  const double Es = r.E / (1 - r.nu * r.nu);
  const double F1 = forceAt(r, delta);
  // Rayon de contact discret : les particules touchées vont jusqu'à a + dx/2
  // (chacune porte un carré de côté dx). Le domaine fini (épaisseur 3a, appui
  // glissant au fond) raidit encore de ~10 % : tolérance 15 %.
  const double aEff = a + 0.5 * dx;
  std::printf("    F = %.4g N ; 2 a E* delta = %.4g N (a = %.3g mm) ; avec a + dx/2 : %.4g N\n", F1, 2 * a * Es * delta,
              a * 1e3, 2 * aEff * Es * delta);
  expectNear("F = 2 a E* delta (a + dx/2, domaine fini)", F1, 2 * aEff * Es * delta, 0.15);
  expect("non-penetration", r.minPhi > -1e-12);
}

void testFriction() {
  std::printf("\n(5) Bloc qui glisse avec frottement : Ft = mu N, deceleration mu g\n");
  const double dx = 0.125e-3, mu = 0.3, g = 2e5, v0 = 2.0;
  const double tStop = v0 / (mu * g);
  const std::string text =
      "id = \"glisse\"\n[geometrie]\nforme = \"boite\"\nLx = 2e-3\nLy = 1e-3\nLz = 1e-3\ndx = " + num(dx) +
      "\n[materiau]\nbase = \"cuivre_OFHC\"\nplasticite = false\n[methode]\ncinematique = \"grandes\"\n"
      "[conditions]\nvitesse_initiale = [" + num(v0) + ", 0.0, 0.0]\ngravite = [0.0, 0.0, 0.0]\ngravite_axe_long = " +
      num(-g) + "\n[[outil]]\nnom = \"sol\"\nforme = \"plan\"\nposition = [0.0, 0.0, 0.0]\nposition_axe_long = " +
      num(0.5 * dx) + "\naxe = \"long\"\nfrottement = " + num(mu) + "\n[simulation]\nt_final = " + num(0.5 * tStop) + "\n";
  CaseParams c;
  if (!load(text, c)) return;
  Solver s;
  buildSolver(c, s);
  CaseRun run(c, s);
  run.recordEvery = 10;
  run.runToEnd();
  const auto& h = run.curveHeader;
  const size_t k = std::find(h.begin(), h.end(), "sol_F") - h.begin();
  double sN = 0, sT = 0;
  for (const auto& row : run.curves)
    if (row[0] > 0.1 * tStop) sN += row[k], sT += row[k + 1];
  double M = 0;
  Vec P = Vec::Zero();
  for (int i = 0; i < s.p.size(); ++i) M += s.dyn.mhat[i], P += s.dyn.mhat[i] * s.dyn.vhat[i];
  const double vx = P[0] / M, vex = v0 - mu * g * s.time;
  std::printf("    Ft / N moyen = %.4f (mu = %.2f) ; vitesse du bloc a t = %.2e s : %.4f m/s (exact %.4f) ; bilan %.2e\n",
              sT / sN, mu, s.time, vx, vex, s.energyBalance());
  expectNear("effort tangentiel / effort normal = mu", sT / sN, mu, 0.02);
  expectNear("vitesse v0 - mu g t", vx, vex, 0.02);
  expect("bilan d'energie avec frottement < 2 %", std::abs(s.energyBalance()) < 0.02);
}

// (6) Garde-fou : outil dans la matière au départ (fiche 11). Pièce 2 x 2 (x 2) mm,
// dx = 0.125 mm ; poinçon plat (et fraise en 3D) d'axe -long.
void testOverlapGuard() {
  std::printf("\n(6) Garde-fou : outil qui chevauche la matiere au depart ; pre-trou\n");
  const double dx = 0.125e-3, L = 2e-3;
  auto text = [&](const std::string& outil) {
    return "id = \"chevauche\"\n[geometrie]\nforme = \"boite\"\nLx = " + num(L) + "\nLy = " + num(L) + "\nLz = " +
           num(L) + "\ndx = " + num(dx) + "\n[materiau]\nbase = \"cuivre_OFHC\"\n[methode]\ncinematique = \"grandes\"\n" +
           outil + "[simulation]\nt_final = 1e-9\n";
  };
  auto run = [&](const std::string& outil, Solver& s, CaseParams& c) {
    if (!load(text(outil), c)) return false;
    buildSolver(c, s);
    return true;
  };
  // poinçon de rayon 0.5 mm centré sur le dessus ; face plane à la hauteur zf
  auto punch = [&](double zf, bool pre) {
    return "[[outil]]\nnom = \"p\"\nforme = \"poincon\"\nposition = " + vec3(0.5 * L, DIM == 3 ? 0.5 * L : 0.0, 0.0) +
           "\nposition_axe_long = " + num(zf) + "\naxe = \"-long\"\nrayon = 5e-4\n" + (pre ? "pre_trou = true\n" : "");
  };
  {
    Solver s;
    CaseParams c;
    if (run(punch(L - 0.5 * dx, false), s, c)) // face sur les centres de la couche du dessus : admis
      expect("poincon pose sur la surface (phi = 0) : calcul accepte", !s.diverged);
  }
  int n0 = 0;
  {
    Solver s;
    CaseParams c;
    if (run(punch(L - 0.3e-3, false), s, c)) { // 0.3 mm dans la matière : refusé
      n0 = s.p.size();
      std::printf("    message : %.160s...\n", s.divergenceMessage.c_str());
      expect("poincon enfonce de 0.3 mm : calcul REFUSE", s.diverged && s.divergenceMessage.find("REFUSE") != std::string::npos);
      expect("le message donne l'outil et une position conseillee",
             s.divergenceMessage.find("'p'") != std::string::npos && s.divergenceMessage.find("position c0") != std::string::npos);
    }
  }
  {
    Solver s;
    CaseParams c;
    if (run(punch(L - 0.3e-3, true), s, c)) { // même chose avec pre_trou : particules retirées
      int inside = 0;
      for (int i = 0; i < s.p.size(); ++i) inside += s.tools[0].sdf(s.p.x[i]) < 0;
      std::printf("    pre-trou : %d -> %d particules, %d dans l'outil\n", n0, s.p.size(), inside);
      expect("pre-trou : accepte, particules dans l'outil retirees", !s.diverged && inside == 0 && s.p.size() < n0);
    }
  }
  if (DIM == 3) {
    // fraise 3D (réglages du bloc de Mathys, à l'échelle) : face de bout posée sur le dessus,
    // corps au-dessus de la pièce -> accepté ; enfoncée de 0.5 mm -> refusé
    auto mill = [&](double zf) {
      return "[[outil]]\nnom = \"f\"\nforme = \"fraise\"\nposition = " + vec3(0.5 * L, 0.5 * L, 0.0) + "\nposition_axe_long = " + num(zf) +
             "\naxe = \"-long\"\nrayon = 5e-4\ndents = 2\nvitesse_rotation = 640.0\n";
    };
    {
      Solver s;
      CaseParams c;
      if (run(mill(L), s, c)) expect("fraise 3D posee sur le dessus : acceptee (pas de trou instantane)", !s.diverged);
    }
    {
      Solver s;
      CaseParams c;
      if (run(mill(L - 0.5e-3), s, c)) expect("fraise 3D enfoncee de 0.5 mm : REFUSEE", s.diverged);
    }
  }
}

} // namespace

int main() {
  std::printf("=== test_tools (DIM = %d) ===\n", DIM);
  testShapes();
  testWallEqualsTool();
  if (DIM == 3) {
    testHertz();
    testFlatPunch();
  } else {
    std::printf("\n(3)-(4) Hertz et poincon plat : en 3D seulement (pas de formule F(delta) en 2D)\n");
  }
  testFriction();
  testOverlapGuard();
  std::printf("\n%s (%d echec%s)\n", failures ? "ECHEC" : "TOUT OK", failures, failures > 1 ? "s" : "");
  return failures ? 1 : 0;
}
