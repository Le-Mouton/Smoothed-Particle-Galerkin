#include "Elasticity.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/SparseLU>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <random>

namespace {
double msSince(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}
} // namespace

const char* formulationName(Formulation f) {
  switch (f) {
  case Formulation::DNI: return "DNI";
  case Formulation::SPG: return "SPG";
  case Formulation::SPG_GRAD: return "SPG-grad (variante)";
  }
  return "?";
}

// -----------------------------------------------------------------------------
// Loi de Hooke isotrope
// -----------------------------------------------------------------------------
VoigtMat elasticityMatrix(const ElasticMaterial& m) {
  const double E = m.E, nu = m.nu;
  // Coefficients de Lamé [Pa] : λ (dilatation), μ = G (cisaillement)
  const double lam = E * nu / ((1 + nu) * (1 - 2 * nu));
  const double mu = E / (2 * (1 + nu));
  VoigtMat C = VoigtMat::Zero();
  if constexpr (DIM == 2) {
    if (m.planeStress) {
      // Contraintes planes (σ_zz = 0) : plaque mince
      const double c = E / (1 - nu * nu);
      C << c, c * nu, 0, //
          c * nu, c, 0,  //
          0, 0, mu;
    } else {
      // Déformations planes (ε_zz = 0) : pièce "infiniment épaisse"
      C << lam + 2 * mu, lam, 0, //
          lam, lam + 2 * mu, 0,  //
          0, 0, mu;
    }
  } else {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) C(i, j) = lam;
      C(i, i) = lam + 2 * mu;
      C(3 + i, 3 + i) = mu; // σ_yz = μ γ_yz, etc. (γ = 2ε)
    }
  }
  return C;
}

// -----------------------------------------------------------------------------
// Matrice B : déformation produite par un coefficient ũ_J de gradient g = ∇Psi_J
//   ε_xx = ∂u_x/∂x = g_x ũ_x ; ε_yy = g_y ũ_y ; γ_xy = ∂u_x/∂y + ∂u_y/∂x = g_y ũ_x + g_x ũ_y
// -----------------------------------------------------------------------------
Eigen::Matrix<double, NV, DIM> strainMatrix(const Vec& g) {
  Eigen::Matrix<double, NV, DIM> B = Eigen::Matrix<double, NV, DIM>::Zero();
  if constexpr (DIM == 2) {
    B(0, 0) = g[0];
    B(1, 1) = g[1];
    B(2, 0) = g[1];
    B(2, 1) = g[0];
  } else {
    B(0, 0) = g[0];
    B(1, 1) = g[1];
    B(2, 2) = g[2];
    B(3, 1) = g[2]; // γ_yz = ∂u_y/∂z + ∂u_z/∂y
    B(3, 2) = g[1];
    B(4, 0) = g[2]; // γ_xz = ∂u_x/∂z + ∂u_z/∂x
    B(4, 2) = g[0];
    B(5, 0) = g[1]; // γ_xy
    B(5, 1) = g[0];
  }
  return B;
}

Eigen::Matrix3d voigtToTensor(const VoigtVec& s, const ElasticMaterial& m) {
  Eigen::Matrix3d T = Eigen::Matrix3d::Zero();
  if constexpr (DIM == 2) {
    T(0, 0) = s[0];
    T(1, 1) = s[1];
    T(0, 1) = T(1, 0) = s[2];
    T(2, 2) = m.planeStress ? 0.0 : m.nu * (s[0] + s[1]); // ε_zz = 0 => σ_zz = ν(σ_xx+σ_yy)
  } else {
    T(0, 0) = s[0];
    T(1, 1) = s[1];
    T(2, 2) = s[2];
    T(1, 2) = T(2, 1) = s[3];
    T(0, 2) = T(2, 0) = s[4];
    T(0, 1) = T(1, 0) = s[5];
  }
  return T;
}

SpMat expandToDofs(const SpMat& T) {
  std::vector<Eigen::Triplet<double>> trip;
  trip.reserve(T.nonZeros() * DIM);
  for (int k = 0; k < T.outerSize(); ++k)
    for (SpMat::InnerIterator it(T, k); it; ++it)
      for (int c = 0; c < DIM; ++c)
        trip.emplace_back(DIM * int(it.row()) + c, DIM * int(it.col()) + c, it.value());
  SpMat E(DIM * T.rows(), DIM * T.cols());
  E.setFromTriplets(trip.begin(), trip.end());
  return E;
}

// -----------------------------------------------------------------------------
// Assemblage de K (éq. 29) : pour chaque particule d'intégration K, tous les
// couples (I, J) de ses voisins reçoivent le bloc B_Iᵀ C B_J V0_K (DIM x DIM).
// -----------------------------------------------------------------------------
SpMat assembleStiffness(const ParticleSet& p, const VoigtMat& C, const std::vector<Vec>* testGrad) {
  const bool vci = testGrad && testGrad->size() == p.dpsi.size();
  const int n = p.size();
  std::vector<Eigen::Triplet<double>> trip;
  size_t guess = 0;
  for (int K = 0; K < n; ++K) guess += size_t(p.numNeighbors(K)) * p.numNeighbors(K) * DIM * DIM;
  trip.reserve(guess);

  std::vector<Eigen::Matrix<double, NV, DIM>> B;      // B_J(X_K) pour les voisins J de K
  std::vector<Eigen::Matrix<double, NV, DIM>> Bt;     // B̂_I(X_K) des fonctions test (= B sans VCI)
  std::vector<Eigen::Matrix<double, NV, DIM>> CBV;    // C B_J V0_K (calculé une fois)
  for (int K = 0; K < n; ++K) {
    const int b = p.off[K], e = p.off[K + 1];
    B.resize(e - b);
    CBV.resize(e - b);
    Bt.resize(e - b);
    for (int s = b; s < e; ++s) {
      B[s - b] = strainMatrix(p.dpsi[s]);
      Bt[s - b] = vci ? strainMatrix((*testGrad)[s]) : B[s - b];
      CBV[s - b] = C * B[s - b] * p.V0[K];
    }
    for (int si = b; si < e; ++si) {
      const int I = p.nbr[si];
      for (int sj = b; sj < e; ++sj) {
        const int J = p.nbr[sj];
        const Eigen::Matrix<double, DIM, DIM> blk = Bt[si - b].transpose() * CBV[sj - b];
        for (int r = 0; r < DIM; ++r)
          for (int c = 0; c < DIM; ++c) trip.emplace_back(DIM * I + r, DIM * J + c, blk(r, c));
      }
    }
  }
  SpMat Kmat(DIM * n, DIM * n);
  Kmat.setFromTriplets(trip.begin(), trip.end()); // les doublons (I,J) sont additionnés
  return Kmat;
}

SpMat stiffnessFor(Formulation f, const SpMat& K, const SmoothingOperator& S) {
  if (f != Formulation::SPG_GRAD) return K;
  const SpMat Pd = expandToDofs(S.P);
  SpMat Kp = SpMat(Pd.transpose()) * K * Pd;
  return Kp;
}

const SpMat& physicalMap(Formulation f, const SmoothingOperator& S) {
  return (f == Formulation::DNI) ? S.P : S.A;
}

// -----------------------------------------------------------------------------
std::vector<VoigtVec> strainsFrom(const ParticleSet& p, const SmoothingOperator& S, Formulation form,
                                  const Eigen::VectorXd& ut) {
  // Champ auquel on applique B : Ũ (DNI, SPG de l'article) ou P Ũ (variante :
  // gradient du champ lissé, ∇Φ_J = Σ_L Psi_J(X_L) ∇Psi_L)
  Eigen::VectorXd w = ut;
  if (form == Formulation::SPG_GRAD) w = expandToDofs(S.P) * ut;
  const int n = p.size();
  std::vector<VoigtVec> eps(n, VoigtVec::Zero());
  for (int K = 0; K < n; ++K)
    for (int s = p.off[K]; s < p.off[K + 1]; ++s) {
      const int J = p.nbr[s];
      eps[K] += strainMatrix(p.dpsi[s]) * w.segment<DIM>(DIM * J);
    }
  return eps;
}

// -----------------------------------------------------------------------------
StaticResult solveStatic(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                         Formulation form, const StaticProblem& pb, const std::vector<Vec>* testGrad) {
  StaticResult R;
  const int n = p.size(), nd = DIM * n;
  if (n == 0 || !S.ok || S.size() != n) {
    R.message = "nuage vide ou lissage non construit";
    return R;
  }
  auto t0 = std::chrono::steady_clock::now();
  const VoigtMat C = elasticityMatrix(mat);
  const SpMat K = stiffnessFor(form, assembleStiffness(p, C, testGrad), S);

  // Second membre f = Tfᵀ F : test functions Psi (DNI, SPG) ou Φ (variante)
  Eigen::VectorXd F = Eigen::VectorXd::Zero(nd);
  if ((int)pb.pointForce.size() == n)
    for (int i = 0; i < n; ++i) F.segment<DIM>(DIM * i) = pb.pointForce[i];
  const SpMat& Tf = (form == Formulation::SPG_GRAD) ? S.A : S.P;
  const Eigen::VectorXd f = expandToDofs(Tf).transpose() * F;

  // Contraintes : (T Ũ)_(node,comp) = valeur, T = P (DNI) ou A (SPG)
  const SpMat& T = physicalMap(form, S);
  const SpMat TT = T.transpose(); // colonnes de TT = lignes de T (accès rapide)
  const int m = (int)pb.fixed.size();
  // Mise à l'échelle des lignes de contrainte (même ordre de grandeur que K)
  // pour un système mieux conditionné : ne change pas la solution Ũ.
  const double scale = K.diagonal().cwiseAbs().mean();

  std::vector<Eigen::Triplet<double>> trip;
  trip.reserve(K.nonZeros() + 2 * m * 40);
  for (int k = 0; k < K.outerSize(); ++k)
    for (SpMat::InnerIterator it(K, k); it; ++it) trip.emplace_back(it.row(), it.col(), it.value());
  Eigen::VectorXd rhs(nd + m);
  rhs.head(nd) = f;
  for (int c = 0; c < m; ++c) {
    const auto& d = pb.fixed[c];
    for (SpMat::InnerIterator it(TT, d.node); it; ++it) { // T_(node, J)
      const int dof = DIM * int(it.row()) + d.comp;
      trip.emplace_back(nd + c, dof, scale * it.value()); // bloc C
      trip.emplace_back(dof, nd + c, scale * it.value()); // bloc Cᵀ
    }
    rhs[nd + c] = scale * d.value;
  }
  SpMat Ksys(nd + m, nd + m);
  Ksys.setFromTriplets(trip.begin(), trip.end());
  Ksys.makeCompressed();
  R.tAssemble = msSince(t0);

  t0 = std::chrono::steady_clock::now();
  Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
  lu.compute(Ksys);
  if (lu.info() != Eigen::Success) {
    R.message = "LU impossible (systeme singulier : pas assez de conditions aux limites ?)";
    return R;
  }
  Eigen::VectorXd sol = lu.solve(rhs);
  // une passe de raffinement itératif (corrige l'erreur d'arrondi de la LU)
  sol += lu.solve(Eigen::VectorXd(rhs - Ksys * sol));
  R.tSolve = msSince(t0);
  R.residual = (rhs - Ksys * sol).norm() / std::max(rhs.norm(), 1e-300);

  R.ut = sol.head(nd);
  const Eigen::VectorXd u = expandToDofs(T) * R.ut; // déplacement physique
  R.u.resize(n);
  for (int i = 0; i < n; ++i) R.u[i] = u.segment<DIM>(DIM * i);
  R.strain = strainsFrom(p, S, form, R.ut);
  R.stress.resize(n);
  for (int i = 0; i < n; ++i) R.stress[i] = C * R.strain[i];
  R.ok = R.ut.allFinite();
  R.message = R.ok ? "ok" : "solution non finie";
  return R;
}

// -----------------------------------------------------------------------------
Spectrum computeSpectrum(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                         Formulation form, bool generalized, double zeroTol) {
  Spectrum sp;
  sp.zeroTol = zeroTol;
  const int n = p.size(), nd = DIM * n;
  const Eigen::MatrixXd K = Eigen::MatrixXd(stiffnessFor(form, assembleStiffness(p, elasticityMatrix(mat)), S));

  Eigen::MatrixXd Kp;    // rigidité dans les variables choisies
  Eigen::VectorXd mdiag(nd); // masse diagonale [kg]
  const bool spgMass = (form != Formulation::DNI) && !generalized;
  for (int i = 0; i < n; ++i)
    for (int c = 0; c < DIM; ++c) mdiag[DIM * i + c] = spgMass ? p.mRS[i] : p.rho[i] * p.V0[i];

  if (generalized) {
    Kp = K;
  } else {
    // K_phys = T⁻ᵀ K T⁻¹ : énergie ½ Ũᵀ K Ũ réécrite avec U = T Ũ
    const Eigen::MatrixXd T = Eigen::MatrixXd(expandToDofs(physicalMap(form, S)));
    const Eigen::MatrixXd Tinv = T.partialPivLu().inverse();
    Kp = Tinv.transpose() * K * Tinv;
  }
  Kp = 0.5 * (Kp + Kp.transpose()); // symétrie exacte (l'arrondi la casse un peu)

  // Problème généralisé K φ = ω² M φ, M diagonale > 0 : on pose y = M^½ φ
  //   M^-½ K M^-½ y = ω² y   (problème symétrique standard)
  const Eigen::VectorXd ms = mdiag.cwiseSqrt().cwiseInverse();
  const Eigen::MatrixXd Ks = ms.asDiagonal() * Kp * ms.asDiagonal();
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Ks);
  sp.omega2 = es.eigenvalues();
  sp.modes = ms.asDiagonal() * es.eigenvectors();
  for (int k = 0; k < nd; ++k) sp.modes.col(k).normalize();

  const double wmax = sp.omega2.cwiseAbs().maxCoeff();
  sp.nZero = 0;
  for (int k = 0; k < nd; ++k)
    if (std::abs(sp.omega2[k]) <= zeroTol * wmax) ++sp.nZero;

  // Indice d'oscillation ||φ - Pφ|| / ||φ|| : ≈ 0 pour un champ régulier
  // (P reproduit exactement les champs linéaires), grand pour un damier.
  const SpMat Pd = expandToDofs(S.P);
  const Eigen::VectorXd cb = checkerboard(p);
  sp.oscChecker = (cb - Pd * cb).norm() / cb.norm();
  sp.osc.resize(nd);
  for (int k = 0; k < nd; ++k) {
    const Eigen::VectorXd phi = sp.modes.col(k);
    sp.osc[k] = (phi - Pd * phi).norm() / phi.norm();
  }
  return sp;
}

// -----------------------------------------------------------------------------
Eigen::VectorXd checkerboard(const ParticleSet& p) {
  const int n = p.size();
  Eigen::VectorXd u = Eigen::VectorXd::Zero(DIM * n);
  if (n == 0) return u;
  Vec lo = p.X0[0];
  for (const Vec& X : p.X0) lo = lo.cwiseMin(X);
  for (int i = 0; i < n; ++i) {
    long s = 0;
    for (int c = 0; c < DIM; ++c) s += std::lround((p.X0[i][c] - lo[c]) / p.dx);
    u[DIM * i] = (s % 2 == 0) ? 1.0 : -1.0;
  }
  return u;
}

// -----------------------------------------------------------------------------
double rayleighQuotient(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                        Formulation form, bool generalized, const Eigen::VectorXd& U) {
  const int n = p.size();
  const SpMat K = stiffnessFor(form, assembleStiffness(p, elasticityMatrix(mat)), S);
  Eigen::VectorXd ut = U;
  if (!generalized) {
    Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu(expandToDofs(physicalMap(form, S)));
    ut = lu.solve(U); // Ũ = T⁻¹ U
  }
  const bool spgMass = (form != Formulation::DNI) && !generalized;
  double mU = 0;
  for (int i = 0; i < n; ++i)
    mU += (spgMass ? p.mRS[i] : p.rho[i] * p.V0[i]) * U.segment<DIM>(DIM * i).squaredNorm();
  return ut.dot(K * ut) / mU;
}

// -----------------------------------------------------------------------------
void makeNodeGrid(const Vec& lo, const Vec& hi, const int n[DIM], bool random, double rho0,
                  ParticleSet& p) {
  int total = 1;
  for (int d = 0; d < DIM; ++d) total *= n[d];
  p.clear();
  p.resize(total);
  Vec h;
  for (int d = 0; d < DIM; ++d) h[d] = (hi[d] - lo[d]) / (n[d] - 1);
  p.dx = h.minCoeff();
  std::mt19937 gen(12345);
  std::uniform_real_distribution<double> jitter(-0.3, 0.3);
  int idx = 0;
  const int nz = (DIM == 3) ? n[DIM - 1] : 1;
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < n[1]; ++j)
      for (int i = 0; i < n[0]; ++i, ++idx) {
        const int ijk[3] = {i, j, k};
        Vec X;
        double V = 1.0;
        bool interior = true;
        for (int d = 0; d < DIM; ++d) {
          X[d] = lo[d] + ijk[d] * h[d];
          const bool edge = (ijk[d] == 0 || ijk[d] == n[d] - 1);
          V *= edge ? 0.5 * h[d] : h[d]; // volume tributaire
          if (edge) interior = false;
        }
        if (random && interior)
          for (int d = 0; d < DIM; ++d) X[d] += jitter(gen) * h[d];
        p.X0[idx] = X;
        p.x[idx] = X;
        p.V0[idx] = V;
        p.rho[idx] = rho0;
        p.m[idx] = rho0 * V;
      }
}

// -----------------------------------------------------------------------------
Vec TimoshenkoBeam::u(const Vec& X) const {
  Vec r = Vec::Zero();
  const double x = X[0], y = X[1];
  r[0] = -P * y / (6 * E * I()) * ((6 * L - 3 * x) * x + (2 + nu) * (y * y - D * D / 4));
  r[1] = P / (6 * E * I()) * (3 * nu * y * y * (L - x) + (4 + 5 * nu) * D * D * x / 4 + (3 * L - x) * x * x);
  return r;
}

VoigtVec TimoshenkoBeam::sigma(const Vec& X) const {
  VoigtVec s = VoigtVec::Zero();
  const double x = X[0], y = X[1];
  s[0] = -P * (L - x) * y / I();
  s[NV - 1] = P / (2 * I()) * (D * D / 4 - y * y); // σ_xy (dernière composante de Voigt)
  return s;
}

ElasticMaterial TimoshenkoBeam::material() const {
  ElasticMaterial m;
  m.E = E;
  m.nu = nu;
  m.planeStress = true;
  return m;
}

void TimoshenkoBeam::build(int ny, bool random, double rho0, ParticleSet& p, StaticProblem& pb) const {
  pb = StaticProblem();
  p.clear();
  if constexpr (DIM == 2) {
    Vec lo, hi;
    lo << 0, -D / 2;
    hi << L, D / 2;
    const int n[2] = {4 * (ny - 1) + 1, ny};
    makeNodeGrid(lo, hi, n, random, rho0, p);
    pb.pointForce.assign(p.size(), Vec::Zero());
    const double h = D / (ny - 1), tol = 1e-9 * L;
    for (int i = 0; i < p.size(); ++i) {
      const Vec& X = p.X0[i];
      if (X[0] < tol) { // encastrement : déplacement exact imposé (2 composantes)
        const Vec ue = u(X);
        pb.fixed.push_back({i, 0, ue[0]});
        pb.fixed.push_back({i, 1, ue[1]});
      } else if (X[0] > L - tol) { // bout chargé : F = t_y × longueur tributaire (h/2 aux coins)
        const double w = (std::abs(std::abs(X[1]) - D / 2) < tol) ? 0.5 * h : h;
        pb.pointForce[i][1] = sigma(X)[NV - 1] * w;
      }
    }
  }
}
