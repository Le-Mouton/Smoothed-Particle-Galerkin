#include "Smoothing.hpp"

#include <chrono>

namespace {
double msSince(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// Résolution itérative avec second membre NORMALISÉ.
// Pourquoi : le BiCGSTAB d'Eigen détecte ses "pannes" avec des seuils absolus
// (de l'ordre de la précision machine). Nos seconds membres peuvent être
// minuscules (masses de 3e-7 kg, déplacements de 1e-6 m) : sans normalisation
// il s'arrête au bout de 4 itérations avec NumericalIssue. On résout donc
// pour b/||b|| et on remultiplie le résultat par ||b||.
template <class Solver>
Eigen::VectorXd solveScaled(Solver& s, const Eigen::VectorXd& b, int& iterations) {
  const double nb = b.norm();
  if (nb == 0.0) return Eigen::VectorXd::Zero(b.size());
  const Eigen::VectorXd x = s.solve(b / nb) * nb;
  iterations += static_cast<int>(s.iterations());
  return x;
}
} // namespace

const char* SmoothingOperator::methodName(Method m) {
  switch (m) {
  case Method::LU_P: return "LU de P (x2)";
  case Method::BiCGSTAB_P: return "BiCGSTAB sur P (x2)";
  case Method::LU_A: return "LU de A";
  }
  return "?";
}

void SmoothingOperator::build(const ParticleSet& p) {
  const auto t0 = std::chrono::steady_clock::now();
  const int n = p.size();

  // --- P à partir de "triplets" (ligne, colonne, valeur) -------------------
  //  Ligne I = particule I ; colonnes = ses voisins J ; valeur = Psi_J(X_I).
  //  Ce sont exactement les tableaux CSR p.off / p.nbr / p.psi de l'étape 1.
  std::vector<Eigen::Triplet<double>> trip;
  trip.reserve(p.nbr.size());
  for (int I = 0; I < n; ++I)
    for (int e = p.off[I]; e < p.off[I + 1]; ++e) trip.emplace_back(I, p.nbr[e], p.psi[e]);
  P.resize(n, n);
  P.setFromTriplets(trip.begin(), trip.end());
  P.makeCompressed();

  // --- A = P P : produit de deux moyennes -----------------------------------
  //  A_IK ≠ 0 dès que K est voisin d'un voisin de I : support de rayon ~2a.
  A = (P * P).pruned(); // pruned() retire les zéros exacts éventuels
  A.makeCompressed();
  AT = A.transpose();
  AT.makeCompressed();
  PT = P.transpose();
  PT.makeCompressed();
  tBuild = msSince(t0);

  factorize();
}

bool SmoothingOperator::factorize() {
  const auto t0 = std::chrono::steady_clock::now();
  ok = false;
  if (A.rows() == 0) return false;
  // Factorisation LU creuse : M = Pr⁻¹ L U Pc⁻¹ (permutations de lignes et de
  // colonnes choisies par COLAMD pour limiter le "remplissage" de L et U).
  // P et A ne sont pas symétriques : pas de Cholesky possible.
  if (method == Method::LU_P) {
    luP_.analyzePattern(P); // étape symbolique : ne dépend que de la structure
    luP_.factorize(P);      // étape numérique
    ok = (luP_.info() == Eigen::Success);
  } else if (method == Method::LU_A) {
    luA_.analyzePattern(A);
    luA_.factorize(A);
    ok = (luA_.info() == Eigen::Success);
  } else {
    // Itératif : on ne prépare que le préconditionneur diagonal (division par
    // P_II). P est presque diagonale (Psi_I(X_I) domine), d'où une convergence
    // en quelques itérations.
    itP_.setTolerance(iterTol);
    itPT_.setTolerance(iterTol);
    itP_.compute(P);
    itPT_.compute(PT);
    ok = (itP_.info() == Eigen::Success && itPT_.info() == Eigen::Success);
  }
  tFactor = msSince(t0);
  return ok;
}

Eigen::VectorXd SmoothingOperator::solveA(const Eigen::VectorXd& b) {
  const auto t0 = std::chrono::steady_clock::now();
  Eigen::VectorXd x;
  if (method == Method::LU_P) {
    const Eigen::VectorXd y = luP_.solve(b); // P y = b      (y = û)
    x = luP_.solve(y);                       // P x = y      (x = ũ)
  } else if (method == Method::LU_A) {
    x = luA_.solve(b);
  } else {
    // Deux résolutions itératives enchaînées : leurs petites erreurs
    // s'additionnent. On ajoute un "raffinement itératif" : on calcule le
    // résidu r = b - A x du système complet et on corrige x += A⁻¹ r, jusqu'à
    // ce que ||r|| / ||b|| < refineTol (1 à 2 passes suffisent).
    lastIterations = 0;
    x = Eigen::VectorXd::Zero(b.size());
    Eigen::VectorXd r = b;
    const double nb = b.norm();
    double rn = nb;
    for (int pass = 0; pass < 3 && rn > refineTol * nb; ++pass) {
      const Eigen::VectorXd y = solveScaled(itP_, r, lastIterations); // P y = r
      x += solveScaled(itP_, y, lastIterations);                      // P dx = y
      r = b - A * x;
      const double rnNew = r.norm();
      if (rnNew >= rn) break; // plus de progrès possible (limite de l'arrondi)
      rn = rnNew;
    }
  }
  tSolve = msSince(t0);
  return x;
}

Eigen::VectorXd SmoothingOperator::solveAT(const Eigen::VectorXd& b) {
  const auto t0 = std::chrono::steady_clock::now();
  // Aᵀ = (P P)ᵀ = Pᵀ Pᵀ : deux résolutions avec Pᵀ, en réutilisant la même
  // factorisation (transpose().solve() n'en recalcule pas)
  Eigen::VectorXd x;
  if (method == Method::LU_P) {
    const Eigen::VectorXd y = luP_.transpose().solve(b);
    x = luP_.transpose().solve(y);
  } else if (method == Method::LU_A) {
    x = luA_.transpose().solve(b);
  } else {
    lastIterations = 0; // même raffinement itératif que pour solveA
    x = Eigen::VectorXd::Zero(b.size());
    Eigen::VectorXd r = b;
    const double nb = b.norm();
    double rn = nb;
    for (int pass = 0; pass < 3 && rn > refineTol * nb; ++pass) {
      const Eigen::VectorXd y = solveScaled(itPT_, r, lastIterations);
      x += solveScaled(itPT_, y, lastIterations);
      r = b - AT * x;
      const double rnNew = r.norm();
      if (rnNew >= rn) break;
      rn = rnNew;
    }
  }
  tSolve = msSince(t0);
  return x;
}

Eigen::MatrixXd toColumns(const std::vector<Vec>& f) {
  Eigen::MatrixXd M(f.size(), DIM);
  for (size_t i = 0; i < f.size(); ++i) M.row(i) = f[i].transpose();
  return M;
}

std::vector<Vec> fromColumns(const Eigen::MatrixXd& M) {
  std::vector<Vec> f(M.rows());
  for (Eigen::Index i = 0; i < M.rows(); ++i) f[i] = M.row(i).transpose();
  return f;
}

std::vector<Vec> SmoothingOperator::solveA(const std::vector<Vec>& b) {
  Eigen::MatrixXd B = toColumns(b), X(B.rows(), DIM);
  for (int k = 0; k < DIM; ++k) X.col(k) = solveA(Eigen::VectorXd(B.col(k)));
  return fromColumns(X);
}

std::vector<Vec> SmoothingOperator::solveAT(const std::vector<Vec>& b) {
  Eigen::MatrixXd B = toColumns(b), X(B.rows(), DIM);
  for (int k = 0; k < DIM; ++k) X.col(k) = solveAT(Eigen::VectorXd(B.col(k)));
  return fromColumns(X);
}

std::vector<Vec> SmoothingOperator::applyP(const std::vector<Vec>& f) const {
  return fromColumns(P * toColumns(f));
}

std::vector<Vec> SmoothingOperator::applyA(const std::vector<Vec>& f) const {
  return fromColumns(A * toColumns(f));
}

bool computeLumpedMass(ParticleSet& p, SmoothingOperator& S) {
  const int n = p.size();
  p.mRS.assign(n, 0.0);
  if (!S.ok || n == 0) return false;

  // Masse "brute" de chaque particule : rho0 V0 (déjà dans p.m)
  Eigen::VectorXd m0(n);
  for (int i = 0; i < n; ++i) m0[i] = p.rho[i] * p.V0[i];

  // m̄_K = Σ_N Psi_K(X_N) rho0 V0_N : la masse que "voit" la fonction de forme
  // de K, quand on l'intègre aux particules N (somme des lignes de la matrice
  // de masse consistante M, éq. 48, car Σ_J Psi_J = 1).
  const Eigen::VectorXd mbar = S.P.transpose() * m0;

  // Masse diagonale de SPG (éq. 50) : somme des lignes de Ā = A⁻ᵀ M A⁻¹.
  // Comme A 1 = 1 (chaque ligne de A somme à 1), A⁻¹ 1 = 1 et donc
  //   m_RS = Ā 1 = A⁻ᵀ M 1 = A⁻ᵀ m̄   <=>   Aᵀ m_RS = m̄
  // Une seule résolution avec Aᵀ, au lieu d'inverser A.
  const Eigen::VectorXd mRS = S.solveAT(mbar);
  for (int i = 0; i < n; ++i) p.mRS[i] = mRS[i];
  return mRS.allFinite();
}
