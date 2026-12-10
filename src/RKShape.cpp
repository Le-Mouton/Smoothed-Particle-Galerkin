#include "RKShape.hpp"

#include "Kernel.hpp"

#include <algorithm>
#include <cmath>

namespace {

constexpr int NB = DIM + 1;                       // taille de la base linéaire : 1, x, y, (z)
using VecB = Eigen::Matrix<double, NB, 1>;        // vecteur de base H
using MatB = Eigen::Matrix<double, NB, NB>;       // matrice des moments M

// Seuil sous lequel on considère M comme singulière (λmin/λmax)
constexpr double kRcondMin = 1e-10;

// Base linéaire MISE À L'ÉCHELLE : H(ξ) = [1, ξx/a, ξy/a, ξz/a]
// Pourquoi diviser par a ? Sans cela, H = [1, 1e-4, ...] (ξ en mètres, de
// l'ordre de dx = 0.5 mm) et M mélange des termes ~1 et ~1e-8 : elle serait
// très mal conditionnée et l'inversion perdrait des chiffres. Avec ξ/a, tous
// les termes sont d'ordre 1. Le résultat Psi est rigoureusement le même.
VecB basis(const Vec& xi, double a) {
  VecB H;
  H[0] = 1.0;
  H.template tail<DIM>() = xi / a;
  return H;
}

} // namespace

bool evalRK(const Vec& x, const std::vector<Vec>& XJ, double a, std::vector<double>& psi,
            std::vector<Vec>& dpsi, double* rcond, double rcondMin) {
  if (rcondMin <= 0.0) rcondMin = kRcondMin;
  const int n = static_cast<int>(XJ.size());
  psi.assign(n, 0.0);
  dpsi.assign(n, Vec::Zero());

  // --- 1) Noyau, base et matrice des moments M(x) = Σ_J H Hᵀ phi_J ---------
  //  M[k] = dM/dx_k : dérivée de M par rapport à la k-ième coordonnée de x.
  //  Avec ξ = x - X_J :  dH/dx_k = e_{k+1} / a  (vecteur nul sauf case k+1).
  std::vector<double> phiJ(n);
  std::vector<Vec> gphiJ(n);
  std::vector<VecB> HJ(n);
  MatB M = MatB::Zero();
  MatB dM[DIM];
  for (int k = 0; k < DIM; ++k) dM[k].setZero();

  for (int j = 0; j < n; ++j) {
    const Vec xi = x - XJ[j]; // ξ : vecteur de la particule J vers le point x [m]
    phiJ[j] = kernel::value(xi, a);
    gphiJ[j] = kernel::gradient(xi, a);
    HJ[j] = basis(xi, a);
    M += HJ[j] * HJ[j].transpose() * phiJ[j];
    for (int k = 0; k < DIM; ++k) {
      VecB dH = VecB::Zero();
      dH[k + 1] = 1.0 / a;
      dM[k] += (dH * HJ[j].transpose() + HJ[j] * dH.transpose()) * phiJ[j] +
               HJ[j] * HJ[j].transpose() * gphiJ[j][k];
    }
  }

  // --- 2) M est-elle inversible ? -------------------------------------------
  //  M est symétrique positive ; elle est singulière si les voisins pesants
  //  sont trop peu nombreux ou alignés (ex. moins de DIM+1 points non
  //  alignés/coplanaires). On mesure λmin/λmax (1 = parfait, 0 = singulière).
  Eigen::SelfAdjointEigenSolver<MatB> eig(M, Eigen::EigenvaluesOnly);
  const double lmax = eig.eigenvalues().maxCoeff();
  const double rc = (lmax > 0.0) ? eig.eigenvalues().minCoeff() / lmax : 0.0;
  if (rcond) *rcond = rc;

  if (!(rc > rcondMin)) {
    // Repli de Shepard : on normalise simplement le noyau. Les constantes sont
    // reproduites, pas les champs linéaires ; gradient mis à zéro.
    double s = 0.0;
    for (double v : phiJ) s += v;
    if (s > 0.0)
      for (int j = 0; j < n; ++j) psi[j] = phiJ[j] / s;
    return false;
  }

  // --- 3) Coefficients de correction b = M⁻¹ H(0) --------------------------
  //  Ils sont choisis pour que Σ_J Psi_J H(x - X_J) = H(0), c.-à-d. :
  //  Σ Psi_J = 1 et Σ Psi_J (x - X_J) = 0  <=>  reproduction linéaire.
  const Eigen::LDLT<MatB> solver(M);
  VecB H0 = VecB::Zero();
  H0[0] = 1.0;
  const VecB b = solver.solve(H0);

  // Dérivées de b :  M b = H0  =>  dM b + M db = 0  =>  db = -M⁻¹ dM b
  VecB db[DIM];
  for (int k = 0; k < DIM; ++k) db[k] = -solver.solve(dM[k] * b);

  // --- 4) Fonctions de forme et gradients ----------------------------------
  //  Psi_J = bᵀ H_J phi_J
  //  dPsi_J/dx_k = db_kᵀ H_J phi_J + bᵀ dH_k phi_J + bᵀ H_J dphi_J/dx_k
  for (int j = 0; j < n; ++j) {
    const double bH = b.dot(HJ[j]);
    psi[j] = bH * phiJ[j];
    for (int k = 0; k < DIM; ++k)
      dpsi[j][k] = db[k].dot(HJ[j]) * phiJ[j] + b[k + 1] / a * phiJ[j] + bH * gphiJ[j][k];
  }
  return true;
}

RKStats computeRK(ParticleSet& p, double a, const std::vector<char>* strict, double strictRcond) {
  const int n = p.size();
  p.psi.assign(p.nbr.size(), 0.0);
  p.dpsi.assign(p.nbr.size(), Vec::Zero());
  p.rkDegenerate.assign(n, 0);

  RKStats s;
  int degenerate = 0;
  double minRc = 1.0;

#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : degenerate) reduction(min : minRc)
#endif
  for (int K = 0; K < n; ++K) {
    // Positions de référence des voisins de K (K inclus, il est dans sa liste)
    std::vector<Vec> XJ;
    XJ.reserve(p.off[K + 1] - p.off[K]);
    const std::vector<Vec>& XR = p.refPos(); // X0, ou Xr après un recalcul (étape 5)
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) XJ.push_back(XR[p.nbr[e]]);

    std::vector<double> psi;
    std::vector<Vec> dpsi;
    double rc = 1.0;
    // strict[K] : 1 = particule ayant perdu des liens (rupture, fiche 07b) : seuil
    // strict sur M ; 2 = débris (trop peu de voisins, voir resetKernel) : Shepard,
    // gradient nul. rcondMin = 2 > 1 force le repli de Shepard.
    const char sk = strict ? (*strict)[K] : 0;
    const double rcMin = sk == 2 ? 2.0 : (sk == 1 ? strictRcond : kRcondMin);
    const bool ok = evalRK(XR[K], XJ, p.supportOf(K, a), psi, dpsi, &rc, rcMin);
    p.rkDegenerate[K] = ok ? 0 : 1;
    if (!ok) ++degenerate;
    minRc = std::min(minRc, rc);

    // Rangement aligné sur le CSR : p.psi[e] = Psi_{nbr[e]}(X_K)
    for (int e = p.off[K], j = 0; e < p.off[K + 1]; ++e, ++j) {
      p.psi[e] = psi[j];
      p.dpsi[e] = dpsi[j];
    }
  }
  s.degenerate = degenerate;
  s.minRcond = minRc;
  checkRK(p, s);
  return s;
}

void checkRK(const ParticleSet& p, RKStats& s, std::vector<double>* sumPsi, std::vector<double>* linErr) {
  const int n = p.size();
  if (sumPsi) sumPsi->assign(n, 0.0);
  if (linErr) linErr->assign(n, 0.0);
  if (p.psi.size() != p.nbr.size()) return; // RK pas encore calculé
  const double h = (p.dx > 0.0) ? p.dx : 1.0;

  double e1 = 0, e2 = 0, e3 = 0, e4 = 0;
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for reduction(max : e1, e2, e3, e4)
#endif
  for (int K = 0; K < n; ++K) {
    double S = 0.0;           // Σ Psi_J               (doit valoir 1)
    Vec L = Vec::Zero();      // Σ Psi_J (X_J - X_K)   (doit valoir 0)
    Vec G = Vec::Zero();      // Σ grad Psi_J          (doit valoir 0)
    Mat GL = Mat::Zero();     // Σ X_J ⊗ grad Psi_J    (doit valoir I)
    const std::vector<Vec>& XR = p.refPos();
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) {
      const int J = p.nbr[e];
      S += p.psi[e];
      L += p.psi[e] * (XR[J] - XR[K]);
      G += p.dpsi[e];
      // On écrit (X_J - X_K) au lieu de X_J : identique puisque Σ grad Psi = 0,
      // mais sans perte de précision due aux grandes coordonnées.
      GL += (XR[J] - XR[K]) * p.dpsi[e].transpose();
    }
    const double eS = std::abs(S - 1.0);
    const double eL = L.norm() / h;   // en nombre de dx
    const double eG = G.norm() * h;   // sans dimension
    const double eGL = (GL - Mat::Identity()).cwiseAbs().maxCoeff();
    if (sumPsi) (*sumPsi)[K] = S;
    if (linErr) (*linErr)[K] = eL;
    if (K < (int)p.rkDegenerate.size() && p.rkDegenerate[K]) continue; // comptée à part
    e1 = std::max(e1, eS);
    e2 = std::max(e2, eL);
    e3 = std::max(e3, eG);
    e4 = std::max(e4, eGL);
  }
  s.maxSumPsiErr = e1;
  s.maxLinErr = e2;
  s.maxSumGradErr = e3;
  s.maxGradLinErr = e4;
}

Mat gradientAt(const ParticleSet& p, int K, const std::vector<Vec>& f) {
  Mat G = Mat::Zero();
  for (int e = p.off[K]; e < p.off[K + 1]; ++e)
    G += (f[p.nbr[e]] - f[K]) * p.dpsi[e].transpose(); // Σ grad Psi = 0 -> on peut retrancher f_K
  return G;
}
