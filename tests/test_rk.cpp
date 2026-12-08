// =============================================================================
//  test_rk.cpp — tests des fonctions de forme RK (étape 1)
//
//  Lancer :  ctest --test-dir build --output-on-failure
//     ou :   ./build/test_rk_3d   (et ./build/test_rk_2d)
//
//  Ce que l'on vérifie, pour chaque particule K (bords compris) :
//    (1) Σ_J Psi_J(X_K)              = 1   partition de l'unité
//    (2) Σ_J Psi_J(X_K) X_J          = X_K reproduction linéaire
//    (3) Σ_J grad Psi_J(X_K)         = 0   (dérivée de (1))
//    (4) Σ_J X_J ⊗ grad Psi_J(X_K)   = I   (dérivée de (2))
//  sur (a) une grille régulière et (b) une grille perturbée au hasard.
//  Puis (c) l'ordre de convergence pour u = x², (d) un champ affine dont le
//  gradient doit être retrouvé exactement, (e) les gradients comparés à des
//  différences finies.
// =============================================================================
#include "Geometry.hpp"
#include "Kernel.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"

#include <cmath>
#include <cstdio>
#include <random>

namespace {

constexpr double kTol = 1e-10;
int failures = 0;

void expectSmall(const char* name, double err, double tol = kTol) {
  const bool ok = err <= tol;
  std::printf("    %-38s %10.2e   %s\n", name, err, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

// Boîte de côté L [m] remplie avec un pas dx
ParticleSet makeBox(double L, double dx) {
  GeometryParams g;
  g.shape = Shape::Box;
  g.Lx = g.Ly = g.Lz = L;
  g.dx = dx;
  ParticleSet p;
  generateParticles(g, 1000.0, p);
  return p;
}

// Voisins + RK pour un facteur de support d
RKStats prepare(ParticleSet& p, double d) {
  buildNeighbors(p, d * p.dx);
  return computeRK(p, d * p.dx);
}

// allowDegenerate : vrai si l'on s'attend à quelques particules dégénérées
void reportConsistency(const RKStats& s, bool allowDegenerate = false) {
  std::printf("    particules degenerees (repli Shepard) : %d   min λmin/λmax(M) = %.3e\n", s.degenerate,
              s.minRcond);
  if (s.degenerate > 0 && !allowDegenerate) {
    std::printf("    ECHEC : aucune particule degeneree attendue ici\n");
    ++failures;
  } else if (s.degenerate > 0) {
    std::printf("    (attendu : support spherique d = 1.5 trop petit pour une grille irreguliere ;\n"
                "     les erreurs ci-dessous portent sur les autres particules)\n");
  }
  expectSmall("(1) max |Σ Psi - 1|", s.maxSumPsiErr);
  expectSmall("(2) max |Σ Psi X_J - X_K| / dx", s.maxLinErr);
  expectSmall("(3) max |Σ grad Psi| * dx", s.maxSumGradErr);
  expectSmall("(4) max |Σ X_J ⊗ grad Psi - I|", s.maxGradLinErr);
}

// (a) grille régulière
void testRegular(double d) {
  std::printf("\n(a) Grille reguliere %dD, boite 5 mm, dx = 0.5 mm, d = %.1f\n", DIM, d);
  ParticleSet p = makeBox(5e-3, 0.5e-3);
  const RKStats s = prepare(p, d);
  std::printf("    %d particules, %.1f voisins en moyenne (elle-meme comprise)\n", p.size(),
              double(p.nbr.size()) / p.size());
  reportConsistency(s);
}

// (b) grille perturbée de ±0.3 dx (graine fixe : résultat reproductible)
void testPerturbed(double d) {
  std::printf("\n(b) Grille perturbee de +-0.3 dx, d = %.1f\n", d);
  ParticleSet p = makeBox(5e-3, 0.5e-3);
  std::mt19937 rng(12345);
  std::uniform_real_distribution<double> U(-0.3, 0.3);
  for (int i = 0; i < p.size(); ++i) {
    for (int k = 0; k < DIM; ++k) p.X0[i][k] += U(rng) * p.dx;
    p.x[i] = p.X0[i];
  }
  const RKStats s = prepare(p, d);
  std::printf("    %d particules, %.1f voisins en moyenne\n", p.size(), double(p.nbr.size()) / p.size());
  reportConsistency(s, /*allowDegenerate=*/d < 2.0);
}

// (c) convergence pour u = x² : l'erreur d'interpolation doit être en O(dx²)
void testConvergence(double d) {
  std::printf("\n(c) Approximation de u = x^2, d = %.1f (erreur max sur toutes les particules)\n", d);
  std::printf("    %10s %14s %8s\n", "dx [m]", "erreur max", "ordre");
  double prevErr = 0.0;
  bool first = true;
  double lastOrder = 0.0;
  for (double dx : {1e-3, 0.5e-3, 0.25e-3}) {
    ParticleSet p = makeBox(8e-3, dx);
    prepare(p, d);
    double err = 0.0;
    for (int K = 0; K < p.size(); ++K) {
      double uh = 0.0; // Σ Psi_J u_J
      for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
        const double xJ = p.X0[p.nbr[e]][0];
        uh += p.psi[e] * xJ * xJ;
      }
      const double xK = p.X0[K][0];
      err = std::max(err, std::abs(uh - xK * xK));
    }
    if (first) {
      std::printf("    %10.2e %14.4e %8s\n", dx, err, "-");
    } else {
      lastOrder = std::log(prevErr / err) / std::log(2.0);
      std::printf("    %10.2e %14.4e %8.3f\n", dx, err, lastOrder);
    }
    prevErr = err;
    first = false;
  }
  const bool ok = std::abs(lastOrder - 2.0) < 0.1;
  std::printf("    ordre mesure %.3f (attendu 2)   %s\n", lastOrder, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

// (d) gradient d'un champ affine u = c + G X : doit redonner G exactement
void testAffineGradient(double d) {
  std::printf("\n(d) Gradient d'un champ affine u = c + G X (grille perturbee), d = %.1f\n", d);
  ParticleSet p = makeBox(5e-3, 0.5e-3);
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> U(-0.3, 0.3);
  for (int i = 0; i < p.size(); ++i)
    for (int k = 0; k < DIM; ++k) p.X0[i][k] += U(rng) * p.dx;
  prepare(p, d);
  Mat G;
  for (int r = 0; r < DIM; ++r)
    for (int c = 0; c < DIM; ++c) G(r, c) = 0.1 * (r + 1) - 0.07 * c; // valeurs quelconques
  Vec c0 = Vec::Constant(1e-3);
  std::vector<Vec> u(p.size());
  for (int i = 0; i < p.size(); ++i) u[i] = c0 + G * p.X0[i];
  double err = 0.0;
  for (int K = 0; K < p.size(); ++K) err = std::max(err, (gradientAt(p, K, u) - G).cwiseAbs().maxCoeff());
  expectSmall("max |grad u - G|", err);
}

// (e) dérivées analytiques comparées aux différences finies centrées
void testFiniteDifference(double d) {
  std::printf("\n(e) grad Psi analytique vs differences finies, d = %.1f\n", d);
  ParticleSet p = makeBox(5e-3, 0.5e-3);
  buildNeighbors(p, d * p.dx);
  const double a = d * p.dx;
  // particule 0 = coin de la boîte ; une particule du milieu
  for (int K : {0, p.size() / 2}) {
    std::vector<Vec> XJ;
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) XJ.push_back(p.X0[p.nbr[e]]);
    // point légèrement décalé de la particule (cas plus général que x = X_K)
    Vec x = p.X0[K] + Vec::Constant(0.05 * p.dx);
    std::vector<double> psi, psiP, psiM;
    std::vector<Vec> dpsi, tmp;
    evalRK(x, XJ, a, psi, dpsi);
    const double h = 1e-6 * p.dx;
    double err = 0.0, ref = 0.0;
    for (int k = 0; k < DIM; ++k) {
      Vec xp = x, xm = x;
      xp[k] += h;
      xm[k] -= h;
      evalRK(xp, XJ, a, psiP, tmp);
      evalRK(xm, XJ, a, psiM, tmp);
      for (size_t j = 0; j < XJ.size(); ++j) {
        const double fd = (psiP[j] - psiM[j]) / (2 * h);
        err = std::max(err, std::abs(fd - dpsi[j][k]));
        ref = std::max(ref, std::abs(dpsi[j][k]));
      }
    }
    char name[64];
    std::snprintf(name, sizeof(name), "particule %s : erreur relative", K == 0 ? "de coin" : "interieure");
    expectSmall(name, err / ref, 1e-6); // limité par la précision des différences finies
  }
}

} // namespace

int main() {
  std::printf("=== Tests des fonctions de forme RK, DIM = %d ===\n", DIM);
  for (double d : {1.5, 2.0}) {
    testRegular(d);
    testPerturbed(d);
  }
  testConvergence(1.5);
  testAffineGradient(1.5);
  testFiniteDifference(1.5);
  std::printf("\n%s (%d echec(s))\n", failures == 0 ? "TOUS LES TESTS PASSENT" : "DES TESTS ECHOUENT", failures);
  return failures == 0 ? 0 : 1;
}
