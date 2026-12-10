// =============================================================================
//  test_large.cpp — grandes transformations, lagrangien actualisé (étape 5)
//
//    1. rotation rigide de 90° imposée : contrainte ≈ 0 (objectivité),
//       volume conservé ; comparaison avec les petites déformations
//    2. extension uniaxiale (déformation uniaxiale) imposée jusqu'à 100 % :
//       σ contre la solution hypoélastique exacte (Jaumann : σ = C ln λ)
//    3. barre tirée dynamiquement à +3 % (contrainte uniaxiale, bords
//       latéraux libres) : σ_xx contre E' ln λ ; effet de SMSTEP (0, 1, 5,
//       15, 30) sur l'erreur et sur le coût ; +10 % et +50 % affichés
//    4. bloc libre en rotation (quart de tour) : moment cinétique, saut de
//       quantité de mouvement aux recalculs, contrainte parasite
//    5. mur rigide : variation de quantité de mouvement = impulsion du mur
//    6. stabilité du recalcul du noyau sous précontrainte σ0/E = 0.003 à
//       0.05, DNI contre MC-SPG (fiche 05 §6)
//
//  Matériau "numérique" : E = 100 Pa, ν = 0.3 (sauf mention), ρ = 100 kg/m³.
// =============================================================================
#include "Dynamics.hpp"
#include "Elasticity.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"

#include <chrono>
#include <random>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

int failures = 0;

#ifdef NDEBUG
constexpr bool kRelease = true;
#else
constexpr bool kRelease = false;
#endif

void expect(const char* name, double v, double tol, bool lessThan = true) {
  const bool ok = lessThan ? (v <= tol) : (v >= tol);
  std::printf("    %-58s %10.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

ParticleSet box(const Vec& lo, const Vec& hi, double dx, double rho0) {
  int n[DIM];
  for (int c = 0; c < DIM; ++c) n[c] = (int)std::lround((hi[c] - lo[c]) / dx) + 1;
  ParticleSet p;
  makeNodeGrid(lo, hi, n, false, rho0, p);
  return p;
}

void prepare(ParticleSet& p, double d) {
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
}

ExplicitDynamics makeDyn(ParticleSet& p, Kinematics kin, DynScheme sch, double nu, int smStep = 15) {
  ExplicitDynamics dyn;
  dyn.scheme = sch;
  dyn.kin = kin;
  dyn.mat.E = 100;
  dyn.mat.nu = nu;
  dyn.supportFactor = 1.8;
  dyn.smStep = smStep;
  dyn.setup(p);
  dyn.initState(p);
  return dyn;
}

double maxAbs(const Eigen::Matrix3d& s) { return s.cwiseAbs().maxCoeff(); }

// Rotation d'angle th autour de z (en 2D : la matrice 2x2)
Mat rotation(double th) {
  Eigen::Matrix3d R3 = Eigen::AngleAxisd(th, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  return R3.topLeftCorner<DIM, DIM>();
}

// -----------------------------------------------------------------------------
// (1) Rotation rigide imposée
//   Toutes les particules sont pilotées : u̇^{n+1/2} = (R(ωΔt) - I) x^n / Δt,
//   ce qui fait tourner EXACTEMENT chaque particule de ωΔt par pas.
//   Objectivité : un mouvement de corps rigide ne doit créer aucune contrainte.
// -----------------------------------------------------------------------------
void testRotation() {
  std::printf("\n(1) Rotation rigide de 90 deg imposee (bloc 1 x 1, 200 pas)\n");
  const double dx = (DIM == 2) ? 0.05 : 0.1;
  for (int k = 0; k < 2; ++k) {
    const Kinematics kin = k ? Kinematics::LARGE : Kinematics::SMALL;
    ParticleSet p = box(Vec::Constant(-0.5), Vec::Constant(0.5), dx, 100.0);
    prepare(p, 1.8);
    for (int i = 0; i < p.size(); ++i) p.bcType[i] = BC_VELOCITY;
    ExplicitDynamics dyn = makeDyn(p, kin, DynScheme::MCSPG, 0.3);
    const int N = 200;
    const double dt = 0.01, dth = 0.5 * M_PI / N;
    const Mat A = (rotation(dth) - Mat::Identity()) / dt;
    for (int s = 0; s < N; ++s) {
      for (int i = 0; i < p.size(); ++i) {
        p.bcValue[i] = A * p.x[i];
        p.v[i] = p.bcValue[i];
      }
      dyn.step(p, dt);
    }
    double smax = 0, V = 0, V0 = 0, dJ = 0, posErr = 0;
    const Mat R = rotation(0.5 * M_PI);
    for (int i = 0; i < p.size(); ++i) {
      smax = std::max(smax, maxAbs(p.sigma[i]));
      V += dyn.volume(p, i);
      V0 += p.V0[i];
      if (kin == Kinematics::LARGE) dJ = std::max(dJ, std::abs(dyn.totalF(i).determinant() - 1));
      posErr = std::max(posErr, (p.x[i] - R * p.X0[i]).norm() / dx);
    }
    std::printf("  %-26s : max|sigma| / E = %.2e ; volume / V0 - 1 = %.1e ; recalculs = %d\n",
                kinematicsName(kin), smax / 100, V / V0 - 1, dyn.resets);
    if (kin == Kinematics::LARGE) {
      expect("max |sigma| / E (doit etre ~0)", smax / 100, 1e-10);
      expect("max |det F - 1|", dJ, 1e-10);
      expect("|V / V0 - 1|", std::abs(V / V0 - 1), 1e-10);
      expect("position / rotation exacte (en dx)", posErr, 1e-10);
    } else {
      std::printf("    (petites deformations : eps = sym(R - I) != 0 -> contrainte parasite ~ E, attendu)\n");
    }
  }
}

// -----------------------------------------------------------------------------
// (2) Déformation uniaxiale imposée : x(t) = X e^{ε̇ t} selon x, rien selon y (z)
//   D = diag(ε̇, 0, 0) constant, W = 0 : la loi hypoélastique s'intègre
//   exactement :  σ_xx = (λ + 2G) ln λ ,  σ_yy = σ_zz = λ ln λ   (λ = étirement)
// -----------------------------------------------------------------------------
void testUniaxialStrain() {
  std::printf("\n(2) Deformation uniaxiale imposee jusqu'a 100 %% (lambda = 2), nu = 0.3\n");
  const double dx = (DIM == 2) ? 0.05 : 0.1, E = 100, nu = 0.3;
  const double lam = E * nu / ((1 + nu) * (1 - 2 * nu)), mu = E / (2 * (1 + nu));
  for (int adaptive = 1; adaptive >= 0; --adaptive) {
    ParticleSet p = box(Vec::Zero(), Vec::Constant(1.0), dx, 100.0);
    prepare(p, 1.8);
    for (int i = 0; i < p.size(); ++i) p.bcType[i] = BC_VELOCITY;
    ExplicitDynamics dyn = makeDyn(p, Kinematics::LARGE, DynScheme::MCSPG, nu);
    dyn.adaptiveSupport = adaptive;
    const int N = 400;
    const double dt = 0.01, h = std::log(2.0) / N; // ε̇ Δt
    int maxDegen = 0;
    for (int s = 0; s < N; ++s) {
      for (int i = 0; i < p.size(); ++i) {
        p.bcValue[i].setZero();
        p.bcValue[i][0] = (std::exp(h) - 1) * p.x[i][0] / dt;
        p.v[i] = p.bcValue[i];
      }
      dyn.step(p, dt);
      maxDegen = std::max(maxDegen, dyn.rkDegenerateLast);
    }
    const double l2 = std::log(2.0);
    double exx = 0, eyy = 0;
    for (int i = 0; i < p.size(); ++i) {
      exx = std::max(exx, std::abs(p.sigma[i](0, 0) - (lam + 2 * mu) * l2) / ((lam + 2 * mu) * l2));
      eyy = std::max(eyy, std::abs(p.sigma[i](1, 1) - lam * l2) / (lam * l2));
    }
    std::printf("  support %s : sigma_xx = %.4f (exact %.4f), %d recalculs, RK degenere max %d\n",
                adaptive ? "adaptatif" : "fixe     ", p.sigma[p.size() / 2](0, 0), (lam + 2 * mu) * l2, dyn.resets,
                maxDegen);
    if (adaptive) {
      expect("erreur relative max sigma_xx", exx, 1e-4);
      expect("erreur relative max sigma_yy", eyy, 1e-4);
      expect("particules RK degenerees (support etire)", maxDegen, 0);
    } else {
      std::printf("    (support fixe : a = 1.8 dx < 2 dx -> plus de voisin selon x, RK degenere : "
                  "d'ou le support adaptatif)\n");
    }
  }
}

// -----------------------------------------------------------------------------
// (3) Barre tirée dynamiquement (contrainte uniaxiale, latéralement libre)
//   Barre L x W (x W), face x = 0 encastrée, face x = L tirée à vitesse
//   constante jusqu'à +strain, lentement (temps de traction >> L/c : quasi
//   statique). Au centre, loin des extrémités : σ_xx ≈ E' ln λ_local avec
//   E' = E en 3D et E / (1 - ν²) en 2D (déformations planes) ; λ_local est
//   mesuré sur le tronçon central. kernelSteps = SMSTEP (0 : jamais de
//   recalcul = lagrangien total, pour comparaison).
// -----------------------------------------------------------------------------
struct PullResult {
  double err = 0, cpu = 0, sig = 0, ex = 0, lam = 0;
  int resets = 0, degen = 0;
  bool diverged = false;
};

PullResult pullBar(int smStep, double strain, DynScheme sch = DynScheme::MCSPG) {
  const double E = 100, nu = 0.3, rho = 100;
  const double L = 4.0, W = 0.6, dx = (DIM == 2) ? 0.1 : (kRelease ? 0.1 : 0.2);
  Vec hi = Vec::Constant(W);
  hi[0] = L;
  ParticleSet p = box(Vec::Zero(), hi, dx, rho);
  prepare(p, 1.8);
  const double T = 60.0, vEnd = strain * L / T;
  for (int i = 0; i < p.size(); ++i) {
    if (p.X0[i][0] < 1e-9) p.bcType[i] = BC_FIXED;
    if (p.X0[i][0] > L - 1e-9) {
      p.bcType[i] = BC_VELOCITY;
      p.bcValue[i].setZero();
      p.bcValue[i][0] = vEnd;
    }
    p.v[i].setZero();
    p.v[i][0] = vEnd * p.X0[i][0] / L; // vitesse initiale linéaire (pas de choc)
  }
  ExplicitDynamics dyn = makeDyn(p, Kinematics::LARGE, sch, nu, smStep > 0 ? smStep : 1 << 30);
  if (smStep <= 0) dyn.resetDetMin = 0, dyn.resetDevMax = 1e30; // lagrangien total
  PullResult r;
  const auto t0 = std::chrono::steady_clock::now();
  double t = 0;
  while (t < T) {
    const double dt = dyn.stableTimeStep(p, 0.5);
    dyn.step(p, dt);
    t += dt;
    r.degen = std::max(r.degen, dyn.rkDegenerateLast);
    if (!(dyn.energy.kinetic < 1e3)) { r.diverged = true; break; }
  }
  r.cpu = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  double xa = 0, xb = 0, s = 0;
  int na = 0, nb = 0, ns = 0;
  for (int i = 0; i < p.size(); ++i) {
    const double X = p.X0[i][0];
    if (std::abs(X - 0.375 * L) < 0.5 * dx) { xa += p.x[i][0]; ++na; }
    if (std::abs(X - 0.625 * L) < 0.5 * dx) { xb += p.x[i][0]; ++nb; }
    if (X > 0.375 * L && X < 0.625 * L) { s += p.sigma[i](0, 0); ++ns; }
  }
  r.lam = (xb / nb - xa / na) / (0.25 * L);
  const double Ep = (DIM == 2) ? E / (1 - nu * nu) : E;
  r.ex = Ep * std::log(r.lam);
  r.sig = s / ns;
  r.err = std::abs(r.sig - r.ex) / std::abs(r.ex);
  r.resets = dyn.resets;
  return r;
}

void testPull() {
  std::printf("\n(3) Barre tiree a +3 %% (contrainte uniaxiale), effet de SMSTEP (0 = lagrangien total)\n");
  for (int sm : {0, 1, 5, 15, 30}) {
    const PullResult r = pullBar(sm, 0.03);
    std::printf("  SMSTEP = %2d : lambda centre = %.4f, sigma_xx = %.3f (E' ln lambda = %.3f, ecart %.2f %%), "
                "%4d recalculs, %.2f s%s\n",
                sm, r.lam, r.sig, r.ex, 100 * r.err, r.resets, r.cpu, r.diverged ? "  DIVERGE" : "");
    if (sm == 15) {
      expect("SMSTEP 15 : |sigma_xx - E' ln lambda| / (E' ln lambda)", r.err, 0.02);
      expect("SMSTEP 15 : particules RK degenerees", r.degen, 0);
    }
  }
  std::printf("  Meme barre tiree a +10 %% et +50 %% (sigma/E = 0.1 et 0.45 : elastique irrealiste) :\n");
  for (double st : {0.10, 0.50})
  for (int sm : {0, 5, 15}) {
    const PullResult r = pullBar(sm, st);
    std::printf("  +%2.0f %%", 100 * st);
    std::printf(" SMSTEP = %2d : %-42s lambda centre %.3f, sigma_xx %8.2f, E' ln lambda %.2f\n", sm,
                r.diverged ? "DIVERGE (instabilite de recalcul, voir (6))"
                : (std::abs(r.lam - 1 - st) > 0.1 * st ? "INSTABLE (resultat faux, voir (6))" : "stable"),
                r.lam, r.sig, r.ex);
  }
}

// -----------------------------------------------------------------------------
// (4) Bloc libre en rotation : un quart de tour
//   v = ω × (X - centre), ω petit (contrainte centrifuge ρ ω² R² << E). En
//   petites déformations, la rotation fabrique une fausse déformation
//   sym(R - I) ~ θ² / 2 et donc des forces parasites ; en grandes
//   transformations, le bloc doit tourner sans se déformer.
// -----------------------------------------------------------------------------
void testFreeRotation() {
  std::printf("\n(4) Bloc libre en rotation (quart de tour), MC-SPG\n");
  const double dx = (DIM == 2) ? 0.05 : 0.1;
  const double w = 2 * M_PI / 100.0; // 1 tour en 100 s : ρ ω² R² ≈ 0.1 Pa << E
  for (int k = 0; k < 2; ++k) {
    const Kinematics kin = k ? Kinematics::LARGE : Kinematics::SMALL;
    ParticleSet p = box(Vec::Constant(-0.5), Vec::Constant(0.5), dx, 100.0);
    prepare(p, 1.8);
    for (int i = 0; i < p.size(); ++i) {
      p.v[i].setZero();
      p.v[i][0] = -w * p.X0[i][1];
      p.v[i][1] = w * p.X0[i][0];
    }
    ExplicitDynamics dyn = makeDyn(p, kin, DynScheme::MCSPG, 0.3);
    const Eigen::Vector3d L0 = dyn.angularMomentum(p);
    const Vec P0 = dyn.linearMomentum(p);
    double t = 0, smax = 0;
    const double dt = dyn.stableTimeStep(p, 0.5);
    while (t < 25.0) {
      dyn.step(p, dt);
      t += dt;
    }
    for (int i = 0; i < p.size(); ++i) smax = std::max(smax, maxAbs(p.sigma[i]));
    const double dL = (dyn.angularMomentum(p) - L0).norm() / L0.norm();
    double ref = 0;
    for (int i = 0; i < p.size(); ++i) ref += dyn.massOf(i) * p.v[i].norm();
    const double dP = (dyn.linearMomentum(p) - P0).norm() / ref;
    std::printf("  %-26s : |dL| / L0 = %.2e ; max|sigma| = %.2e Pa (centrifuge ~ %.2f Pa) ; "
                "recalculs %d, saut de qdm max au recalcul %.1e\n",
                kinematicsName(kin), dL, smax, 100 * w * w * 0.25, dyn.resets, dyn.resetMomentumJump);
    if (kin == Kinematics::LARGE) {
      expect("derive du moment cinetique |dL| / L0", dL, 1e-2);
      expect("quantite de mouvement |dP| / sum m|v|", dP, 1e-12);
      expect("saut de qdm au recalcul (doit etre ~0)", dyn.resetMomentumJump, 1e-12);
      expect("contrainte max / contrainte centrifuge", smax / (100 * w * w * 0.25), 3.0);
    }
  }
}

// -----------------------------------------------------------------------------
// (5) Mur rigide : la quantité de mouvement Σ m̂ û̇ ne change que par
//     l'impulsion du mur (les efforts intérieurs se compensent exactement)
// -----------------------------------------------------------------------------
void testWallImpulse() {
  std::printf("\n(5) Mur rigide : variation de quantite de mouvement = impulsion du mur\n");
  for (int sc = 0; sc < 2; ++sc) {
    const double dx = (DIM == 2) ? 0.1 : 0.2;
    Vec hi = Vec::Constant(1.0);
    hi[DIM - 1] = 3.0;
    ParticleSet p = box(Vec::Zero(), hi, dx, 100.0);
    prepare(p, 1.8);
    for (int i = 0; i < p.size(); ++i) p.v[i][DIM - 1] = -0.05;
    ExplicitDynamics dyn = makeDyn(p, Kinematics::LARGE, static_cast<DynScheme>(sc), 0.3);
    dyn.wall.enabled = true;
    dyn.wall.axis = DIM - 1;
    dyn.wall.pos = 0.0;
    auto Phat = [&]() {
      Vec P = Vec::Zero();
      for (int i = 0; i < p.size(); ++i) P += dyn.mhat[i] * (sc ? dyn.vhat[i] : p.v[i]);
      return P;
    };
    const Vec P0 = Phat();
    double t = 0, ref = 0;
    for (int i = 0; i < p.size(); ++i) ref += dyn.mhat[i] * 0.05;
    while (t < 10.0) {
      const double dt = dyn.stableTimeStep(p, 0.5);
      dyn.step(p, dt);
      t += dt;
    }
    const double err = (Phat() - P0 - dyn.wallImpulse).norm() / ref;
    std::printf("  %s : impulsion du mur = %.4f m0 v0 (rebond elastique ideal : 2), %d recalculs\n",
                dynSchemeName(dyn.scheme), dyn.wallImpulse[DIM - 1] / ref, dyn.resets);
    expect("|P(t) - P(0) - impulsion du mur| / (m v0)", err, 1e-10);
  }
}


// -----------------------------------------------------------------------------
// (6) Stabilité du recalcul du noyau sous contrainte
//   Bloc carré, bord encastré, PRÉCONTRAINTE uniforme σ0 (hydrostatique), petite
//   vitesse aléatoire (1e-4). Sans recalcul (lagrangien total), rien ne se
//   passe. Avec recalcul, la grille de référence hérite des petits défauts de
//   position ; sur une grille irrégulière l'intégration nodale ne voit plus
//   une contrainte uniforme comme équilibrée (défaut d'intégration, étape 4 §6) :
//   force parasite ∝ σ0 × défaut, qui creuse le défaut au recalcul suivant.
//   C'est une instabilité ∝ σ0/E : on mesure la croissance de l'énergie cinétique.
// -----------------------------------------------------------------------------
double prestressGrowth(double s0, int sm, DynScheme sch) {
  ParticleSet p = box(Vec::Zero(), Vec::Constant(1.0), (DIM == 2) ? 0.05 : 0.1, 100.0);
  prepare(p, 1.8);
  std::mt19937 g(1);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int i = 0; i < p.size(); ++i) {
    bool bd = false;
    for (int c = 0; c < DIM; ++c) bd = bd || p.X0[i][c] < 1e-9 || p.X0[i][c] > 1 - 1e-9;
    if (bd) p.bcType[i] = BC_FIXED;
    else
      for (int c = 0; c < DIM; ++c) p.v[i][c] = 1e-4 * U(g);
  }
  ExplicitDynamics dyn = makeDyn(p, Kinematics::LARGE, sch, 0.3, sm > 0 ? sm : 1 << 30);
  if (sm <= 0) dyn.resetDetMin = 0, dyn.resetDevMax = 1e30;
  for (int i = 0; i < p.size(); ++i) p.sigma[i] = s0 * Eigen::Matrix3d::Identity();
  double Ek0 = -1, t = 0;
  while (t < 100.0) {
    dyn.step(p, dyn.stableTimeStep(p, 0.5));
    t += dyn.stableTimeStep(p, 0.5);
    if (Ek0 < 0) Ek0 = dyn.energy.kinetic;
    if (!(dyn.energy.kinetic < 1e3)) return 1e30;
  }
  return dyn.energy.kinetic / Ek0;
}

void testResetStability() {
  std::printf("\n(6) Stabilite du recalcul sous precontrainte sigma0 (croissance de E cinetique sur 100 s)\n");
  std::printf("  %-8s %-8s %12s %12s %12s\n", "sigma0/E", "schema", "lagr. total", "SMSTEP 5", "SMSTEP 15");
  for (double s0 : {0.3, 1.0, 5.0})
    for (int sc = 0; sc < 2; ++sc) {
      const DynScheme sch = static_cast<DynScheme>(sc);
      double g[3];
      const int sms[3] = {0, 5, 15};
      for (int k = 0; k < 3; ++k) g[k] = prestressGrowth(s0, sms[k], sch);
      std::printf("  %-8.3f %-8s", s0 / 100, dynSchemeName(sch));
      for (int k = 0; k < 3; ++k) {
        if (g[k] > 1e29) std::printf(" %12s", "DIVERGE");
        else std::printf(" %12.2e", g[k]);
      }
      std::printf("\n");
      if (s0 == 0.3 && sch == DynScheme::MCSPG) expect("sigma0/E = 0.003 (metal), MC-SPG, SMSTEP 15 : croissance", g[2], 10.0);
    }
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_large (DIM = %d, %s) ===\n", DIM, kRelease ? "Release" : "Debug");
  testRotation();
  testUniaxialStrain();
  testPull();
  testFreeRotation();
  testWallImpulse();
  testResetStability();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
