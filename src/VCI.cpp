#include "VCI.hpp"

#include <algorithm>
#include <cmath>

std::vector<Vec> boundaryNormalsBox(const ParticleSet& p, const Vec& lo, const Vec& hi) {
  const int n = p.size();
  std::vector<Vec> nS(n, Vec::Zero());
  const double tol = 1e-9 * (hi - lo).norm();
  // Taille de cellule de la grille, retrouvée à partir des positions de bord :
  // on prend dx (grille de noeuds régulière, même pas dans chaque direction à
  // la précision des tests ; sinon voir makeNodeGrid)
  for (int K = 0; K < n; ++K) {
    const Vec& X = p.X0[K];
    for (int d = 0; d < DIM; ++d) {
      const int side = (std::abs(X[d] - lo[d]) < tol) ? -1 : (std::abs(X[d] - hi[d]) < tol) ? 1 : 0;
      if (!side) continue;
      // Aire tributaire sur la face : produit des longueurs tributaires dans
      // les autres directions (dx, ou dx/2 si la particule est aussi sur une
      // arête de cette face)
      double S = 1.0;
      for (int c = 0; c < DIM; ++c) {
        if (c == d) continue;
        const bool edge = std::abs(X[c] - lo[c]) < tol || std::abs(X[c] - hi[c]) < tol;
        S *= edge ? 0.5 * p.dx : p.dx;
      }
      nS[K][d] += side * S;
    }
  }
  return nS;
}

std::vector<Vec> boundaryNormalsEstimate(const ParticleSet& p) {
  const int n = p.size();
  std::vector<Vec> nS(n, Vec::Zero());
  const double S = std::pow(p.dx, DIM - 1);
  for (int K = 0; K < n; ++K) {
    Vec c = Vec::Zero();
    int cnt = 0;
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
      c += p.X0[p.nbr[e]] - p.X0[K];
      ++cnt;
    }
    if (cnt == 0) continue;
    c /= cnt;
    // Nuage complet : barycentre ~ sur la particule. Coupé par un bord :
    // décalage de l'ordre de 0.3-0.5 dx vers l'intérieur.
    if (c.norm() > 0.2 * p.dx) nS[K] = -c.normalized() * S;
  }
  return nS;
}

// g_I = Σ_K ∇Ψ_I(X_K) V_K − Σ_K Ψ_I(X_K) n_K S_K (défaut, par fonction I)
static std::vector<Vec> defect(const ParticleSet& p, const std::vector<Vec>& nS,
                               const std::vector<Vec>& grad) {
  std::vector<Vec> g(p.size(), Vec::Zero());
  for (int K = 0; K < p.size(); ++K)
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
      const int I = p.nbr[e];
      g[I] += grad[e] * p.V0[K] - p.psi[e] * nS[K];
    }
  return g;
}

std::vector<Vec> computeVCIGradients(const ParticleSet& p, const std::vector<Vec>& nS, double* maxResidual) {
  const int n = p.size();
  const std::vector<Vec> g = defect(p, nS, p.dpsi);
  std::vector<double> Vsupp(n, 0.0); // Σ_{K ∈ supp I} V_K
  for (int K = 0; K < n; ++K)
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) Vsupp[p.nbr[e]] += p.V0[K];
  std::vector<Vec> xi(n);
  for (int I = 0; I < n; ++I) xi[I] = Vsupp[I] > 0 ? Vec(-g[I] / Vsupp[I]) : Vec(Vec::Zero());
  std::vector<Vec> grad = p.dpsi;
  for (int e = 0; e < (int)grad.size(); ++e) grad[e] += xi[p.nbr[e]];
  if (maxResidual) {
    double mx = 0;
    for (const Vec& r : defect(p, nS, grad)) mx = std::max(mx, r.norm());
    *maxResidual = mx * p.dx / std::pow(p.dx, DIM);
  }
  return grad;
}

double integrationDefect(const ParticleSet& p, const std::vector<Vec>& nS, const std::vector<Vec>* grad) {
  double mx = 0;
  for (const Vec& r : defect(p, nS, grad ? *grad : p.dpsi)) mx = std::max(mx, r.norm());
  return mx * p.dx / std::pow(p.dx, DIM);
}
