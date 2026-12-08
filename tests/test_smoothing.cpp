// =============================================================================
//  test_smoothing.cpp — tests de l'opérateur de lissage A = P P et de la
//  masse m_RS (étape 2)
//
//    1. A 1 = 1 et A X = X : le lissage ne modifie ni une translation ni un
//       champ linéaire (produit de deux opérateurs linéairement exacts)
//    2. Σ m_RS = masse totale ; répartition intérieur / bords ; masses > 0 ?
//    3. résolutions A x = b et Aᵀ x = b (LU et BiCGSTAB) : résidu relatif
//    4. effet lissant : atténuation d'ondes de longueur λ par P et par A
//    5. temps de calcul (barre de Taylor)
// =============================================================================
#include "Geometry.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"
#include "Smoothing.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

namespace {

int failures = 0;

void expectSmall(const char* name, double err, double tol = 1e-10) {
  const bool ok = err <= tol;
  std::printf("    %-44s %10.2e   %s\n", name, err, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

ParticleSet makeBox(double L, double dx, bool random) {
  GeometryParams g;
  g.shape = Shape::Box;
  g.Lx = g.Ly = g.Lz = L;
  g.dx = dx;
  g.random = random;
  ParticleSet p;
  generateParticles(g, 2700.0, p);
  return p;
}

// Voisins + RK + lissage + masse
void prepare(ParticleSet& p, double d, SmoothingOperator& S) {
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
  S.build(p);
  computeLumpedMass(p, S);
}

// Particule "intérieure" : à plus de `margin` de la boîte englobante des X0
std::vector<bool> interiorMask(const ParticleSet& p, double margin) {
  Vec lo = p.X0[0], hi = p.X0[0];
  for (const Vec& X : p.X0) {
    lo = lo.cwiseMin(X);
    hi = hi.cwiseMax(X);
  }
  std::vector<bool> in(p.size());
  for (int i = 0; i < p.size(); ++i)
    in[i] = ((p.X0[i] - lo).minCoeff() > margin) && ((hi - p.X0[i]).minCoeff() > margin);
  return in;
}

// ---------------------------------------------------------------------------
void testReproduction(bool random, double d) {
  std::printf("\n(1) A 1 = 1 et A X = X : grille %s, d = %.1f\n", random ? "perturbee +-0.3dx" : "reguliere", d);
  ParticleSet p = makeBox(5e-3, 0.5e-3, random);
  SmoothingOperator S;
  prepare(p, d, S);
  std::printf("    %d particules ; non-zeros par ligne : P %.1f, A %.1f\n", p.size(), S.nnzPerRowP(),
              S.nnzPerRowA());
  const int n = p.size();
  const Eigen::VectorXd one = Eigen::VectorXd::Ones(n);
  expectSmall("max |A 1 - 1|", (S.A * one - one).cwiseAbs().maxCoeff());
  const Eigen::MatrixXd X = toColumns(p.X0);
  expectSmall("max |A X - X| / dx", (S.A * X - X).cwiseAbs().maxCoeff() / p.dx);
  // A n'est pas symétrique : on le montre
  const double asym = (Eigen::MatrixXd(S.A) - Eigen::MatrixXd(S.AT)).cwiseAbs().maxCoeff();
  std::printf("    (info) max |A - Aᵀ| = %.3e  -> A n'est pas symetrique\n", asym);
}

// ---------------------------------------------------------------------------
void testMass(bool random, double d) {
  std::printf("\n(2) Masse m_RS : grille %s, d = %.1f\n", random ? "perturbee" : "reguliere", d);
  ParticleSet p = makeBox(5e-3, 0.5e-3, random);
  SmoothingOperator S;
  prepare(p, d, S);
  double mTot = 0, mRSTot = 0;
  for (int i = 0; i < p.size(); ++i) {
    mTot += p.rho[i] * p.V0[i];
    mRSTot += p.mRS[i];
  }
  expectSmall("|Σ m_RS - Σ rho0 V0| / Σ rho0 V0", std::abs(mRSTot - mTot) / mTot, 1e-12);

  const std::vector<bool> in = interiorMask(p, 2.0 * d * p.dx);
  double inMin = 1e9, inMax = -1e9, bdMin = 1e9, bdMax = -1e9;
  int nonPositive = 0;
  for (int i = 0; i < p.size(); ++i) {
    const double r = p.mRS[i] / (p.rho[i] * p.V0[i]);
    if (r <= 0) ++nonPositive;
    if (in[i]) {
      inMin = std::min(inMin, r);
      inMax = std::max(inMax, r);
    } else {
      bdMin = std::min(bdMin, r);
      bdMax = std::max(bdMax, r);
    }
  }
  std::printf("    m_RS / (rho0 V0) : interieur [%.4f, %.4f]   bords et coins [%.4f, %.4f]\n", inMin, inMax,
              bdMin, bdMax);
  std::printf("    masses <= 0 : %d %s\n", nonPositive, nonPositive ? "(ATTENTION)" : "");
  if (nonPositive) ++failures;
}

// ---------------------------------------------------------------------------
void testSolve(SmoothingOperator::Method method) {
  const bool lu = method != SmoothingOperator::Method::BiCGSTAB_P;
  std::printf("\n(3) Resolutions avec %s (grille perturbee, d = 2.0)\n", SmoothingOperator::methodName(method));
  ParticleSet p = makeBox(5e-3, 0.5e-3, true);
  buildNeighbors(p, 2.0 * p.dx);
  computeRK(p, 2.0 * p.dx);
  SmoothingOperator S;
  S.method = method;
  S.build(p);
  std::mt19937 rng(1);
  std::normal_distribution<double> N01;
  Eigen::VectorXd b(p.size());
  for (int i = 0; i < p.size(); ++i) b[i] = N01(rng);
  const Eigen::VectorXd x = S.solveA(b);
  expectSmall("||A x - b|| / ||b||", (S.A * x - b).norm() / b.norm());
  const Eigen::VectorXd y = S.solveAT(b);
  expectSmall("||Aᵀ y - b|| / ||b||", (S.AT * y - b).norm() / b.norm());
  if (!lu) std::printf("    (info) iterations BiCGSTAB (Aᵀ) : %d\n", S.lastIterations);
}

// ---------------------------------------------------------------------------
// Norme d'un champ scalaire restreinte aux particules intérieures
double normIn(const Eigen::VectorXd& u, const std::vector<bool>& in) {
  double s = 0;
  for (int i = 0; i < u.size(); ++i)
    if (in[i]) s += u[i] * u[i];
  return std::sqrt(s);
}

void testAttenuation(double d) {
  std::printf("\n(4) Effet lissant, grille reguliere %dD, d = %.1f (normes sur les particules interieures)\n", DIM,
              d);
  const double L = (DIM == 2) ? 20e-3 : 10e-3, dx = 0.5e-3;
  ParticleSet p = makeBox(L, dx, false);
  SmoothingOperator S;
  prepare(p, d, S);
  const std::vector<bool> in = interiorMask(p, 3.0 * d * dx);
  const int n = p.size();

  std::printf("    %-30s %12s %12s %16s\n", "champ test u", "||Pu||/||u||", "||Au||/||u||", "||A⁻¹u||/||u||");
  auto row = [&](const char* name, const Eigen::VectorXd& u) {
    const double nu = normIn(u, in);
    const double rP = normIn(S.P * u, in) / nu;
    const double rA = normIn(S.A * u, in) / nu;
    const double rInv = normIn(S.solveA(u), in) / nu;
    std::printf("    %-30s %12.4f %12.4f %16.3f\n", name, rP, rA, rInv);
    return rA;
  };

  Eigen::VectorXd u(n);
  for (int i = 0; i < n; ++i) u[i] = dx * std::sin(M_PI * p.X0[i][0] / L);
  const double rSmooth = row("sin(pi x / L)", u);

  double rWave2 = 0;
  for (int k : {16, 8, 4, 3, 2}) {
    for (int i = 0; i < n; ++i) u[i] = dx * std::sin(2 * M_PI * p.X0[i][0] / (k * dx));
    char name[64];
    std::snprintf(name, sizeof(name), "onde selon x, lambda = %d dx", k);
    const double r = row(name, u);
    if (k == 2) rWave2 = r;
  }
  // Damier : (-1)^(i+j(+k)) avec i = indice de colonne de la grille
  for (int i = 0; i < n; ++i) {
    int s = 0;
    for (int c = 0; c < DIM; ++c) s += static_cast<int>(std::floor(p.X0[i][c] / dx));
    u[i] = (s % 2 == 0) ? dx : -dx;
  }
  const double rChecker = row("damier (-1)^(i+j..) dx", u);

  const bool ok = rSmooth > 0.95 && rChecker < rWave2 && rWave2 < rSmooth;
  std::printf("    lisse ~ 1, oscillations attenuees : %s\n", ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

// ---------------------------------------------------------------------------
void benchTaylor() {
  GeometryParams g;
  g.shape = Shape::TaylorBar;
  g.dx = (DIM == 3) ? 0.5e-3 : 0.25e-3;
  ParticleSet p;
  generateParticles(g, 8960.0, p);
  std::printf("\n(5) Temps de calcul, barre de Taylor %dD (%d particules, d = 1.5)\n", DIM, p.size());
  buildNeighbors(p, 1.5 * g.dx);
  computeRK(p, 1.5 * g.dx);
  // En 3D, la LU de A prend plus d'une minute : on ne la mesure qu'en 2D
  std::vector<SmoothingOperator::Method> methods = {SmoothingOperator::Method::LU_P,
                                                     SmoothingOperator::Method::BiCGSTAB_P};
  if (DIM == 2) methods.push_back(SmoothingOperator::Method::LU_A);
  for (auto m : methods) {
    SmoothingOperator S;
    S.method = m;
    S.build(p);
    Eigen::VectorXd b = Eigen::VectorXd::Ones(p.size());
    S.solveA(b);
    const double tA = S.tSolve;
    const int itA = S.lastIterations;
    computeLumpedMass(p, S);
    const std::string its =
        (m == SmoothingOperator::Method::BiCGSTAB_P) ? " (" + std::to_string(itA) + " it.)" : std::string();
    std::printf("    %-20s construction P,A %6.1f ms | factorisation %8.1f ms | resolution A %6.2f ms%s | Aᵀ %6.2f ms\n",
                SmoothingOperator::methodName(m), S.tBuild, S.tFactor, tA, its.c_str(), S.tSolve);
    if (m == SmoothingOperator::Method::LU_P)
      std::printf("    non-zeros par ligne : P %.1f, A %.1f\n", S.nnzPerRowP(), S.nnzPerRowA());
  }
}

} // namespace

int main() {
  std::printf("=== Tests du lissage SPG (A = P P) et de la masse, DIM = %d ===\n", DIM);
  testReproduction(false, 1.5);
  testReproduction(true, 2.0);
  testMass(false, 1.5);
  testMass(true, 2.0);
  testSolve(SmoothingOperator::Method::LU_P);
  testSolve(SmoothingOperator::Method::BiCGSTAB_P);
  testSolve(SmoothingOperator::Method::LU_A);
  testAttenuation(1.5);
  testAttenuation(2.0);
  benchTaylor();
  std::printf("\n%s (%d echec(s))\n", failures == 0 ? "TOUS LES TESTS PASSENT" : "DES TESTS ECHOUENT", failures);
  return failures == 0 ? 0 : 1;
}
