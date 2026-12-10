#include "Analyses.hpp"

#include "Elasticity.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"
#include "Smoothing.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>

namespace {

constexpr int kRigid = (DIM == 2) ? 3 : 6; // modes de corps rigide

// Grille de noeuds de la boîte du cas : n = L/dx + 1 particules par côté
bool nodeGrid(const CaseParams& c, ParticleSet& p, std::string& why) {
  if (c.geom.shape != Shape::Box) {
    why = "cette analyse demande une boite (forme = \"boite\")";
    return false;
  }
  const double L[3] = {c.geom.Lx, c.geom.Ly, c.geom.Lz};
  Vec hi;
  int n[DIM];
  for (int k = 0; k < DIM; ++k) {
    hi[k] = L[k];
    n[k] = std::max(3, int(std::lround(L[k] / c.geom.dx)) + 1);
  }
  makeNodeGrid(Vec::Zero(), hi, n, c.geom.random, c.mat.rho0, p);
  return true;
}

// Voisins, RK, lissage (LU de P : petits nuages) et masse
void prepare(ParticleSet& p, double d, SmoothingOperator& S) {
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
  S.method = SmoothingOperator::Method::LU_P;
  S.build(p);
  computeLumpedMass(p, S);
}

Formulation formulationOf(const CaseParams& c) {
  return c.method.scheme == DynScheme::DNI ? Formulation::DNI : Formulation::SPG;
}

ElasticMaterial elastic(const CaseParams& c) {
  ElasticMaterial m;
  m.E = c.mat.E;
  m.nu = c.mat.nu;
  return m;
}

// Tableau « particules » : X0 (DIM colonnes) puis les colonnes données ;
// row(i) renvoie les valeurs des colonnes données pour la particule i
template <class F>
Table particleTable(const ParticleSet& p, std::vector<std::string> cols, F row) {
  Table t;
  t.name = "particules";
  const char* ax[3] = {"X0_x", "X0_y", "X0_z"};
  for (int c = 0; c < DIM; ++c) t.cols.push_back(ax[c]);
  for (auto& c : cols) t.cols.push_back(c);
  for (int i = 0; i < p.size(); ++i) {
    std::vector<double> r(p.X0[i].data(), p.X0[i].data() + DIM);
    const std::vector<double> v = row(i);
    r.insert(r.end(), v.begin(), v.end());
    t.rows.push_back(r);
  }
  return t;
}

// noms de colonnes "<base>_x", "<base>_y"(, "<base>_z")
std::vector<std::string> vecCols(const std::string& base) {
  const char* ax[3] = {"_x", "_y", "_z"};
  std::vector<std::string> c;
  for (int k = 0; k < DIM; ++k) c.push_back(base + ax[k]);
  return c;
}
std::vector<std::string> operator+(std::vector<std::string> a, const std::vector<std::string>& b) {
  a.insert(a.end(), b.begin(), b.end());
  return a;
}

// Mesures « non applicables » (avec la raison) pour une liste de noms
std::vector<Measure> notApplicable(std::initializer_list<const char*> names, const std::string& why) {
  std::vector<Measure> m;
  for (const char* n : names) m.push_back({n, std::nan(""), "-", why});
  return m;
}

// --- étape 1 -----------------------------------------------------------------
std::vector<Measure> shapeFunctions(Solver& s, std::vector<Table>* tables) {
  RKStats st = s.rk;
  std::vector<double> sumPsi, linErr;
  checkRK(s.p, st, &sumPsi, &linErr);
  if (tables) {
    // Psi_J(X_K) pour la particule K la plus proche du centre (0 hors du support)
    const ParticleSet& p = s.p;
    Vec ctr = Vec::Zero();
    for (const Vec& X : p.X0) ctr += X / p.size();
    int K = 0;
    for (int i = 0; i < p.size(); ++i)
      if ((p.X0[i] - ctr).norm() < (p.X0[K] - ctr).norm()) K = i;
    std::vector<double> psi(p.size(), 0.0);
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) psi[p.nbr[e]] = p.psi[e];
    tables->push_back(particleTable(p, {"psi_centre", "centre", "somme_psi", "erreur_lineaire", "degeneree"},
                                    [&](int i) {
                                      return std::vector<double>{psi[i], double(i == K), sumPsi[i], linErr[i],
                                                                 double(p.rkDegenerate[i])};
                                    }));
  }
  return {{"particules", double(s.p.size()), "-"},
          {"rk_degenerees", double(st.degenerate), "-"},
          {"erreur_somme_psi", st.maxSumPsiErr, "-"},
          {"erreur_lineaire", st.maxLinErr, "dx"},
          {"erreur_somme_grad", st.maxSumGradErr, "-"},
          {"erreur_grad_lineaire", st.maxGradLinErr, "-"},
          {"conditionnement_min", st.minRcond, "-"}};
}

// --- étape 2 -----------------------------------------------------------------
std::vector<Measure> smoothing(Solver& s, std::vector<Table>* tables) {
  const ParticleSet& p = s.p;
  const SmoothingOperator& S = s.smooth;
  const int n = p.size();
  Vec lo = p.X0[0], hi = lo;
  for (const Vec& X : p.X0) {
    lo = lo.cwiseMin(X);
    hi = hi.cwiseMax(X);
  }
  const Eigen::VectorXd one = Eigen::VectorXd::Ones(n);
  double eAX = 0;
  for (int c = 0; c < DIM; ++c) {
    Eigen::VectorXd X(n);
    for (int i = 0; i < n; ++i) X[i] = p.X0[i][c];
    eAX = std::max(eAX, (S.A * X - X).cwiseAbs().maxCoeff() / p.dx);
  }
  double mTot = 0, mRS = 0;
  int neg = 0;
  for (int i = 0; i < n; ++i) {
    mTot += p.rho[i] * p.V0[i];
    mRS += p.mRS[i];
    if (p.mRS[i] <= 0) ++neg;
  }
  // effet lissant, normes sur les particules à plus de 3 a du bord
  const double margin = 3.0 * s.supportFactor * p.dx;
  std::vector<bool> in(n);
  int nIn = 0;
  for (int i = 0; i < n; ++i) {
    in[i] = (p.X0[i] - lo).minCoeff() > margin && (hi - p.X0[i]).minCoeff() > margin;
    nIn += in[i];
  }
  auto ratio = [&](const Eigen::VectorXd& u) {
    const Eigen::VectorXd Au = S.A * u;
    double a = 0, b = 0;
    for (int i = 0; i < n; ++i)
      if (in[i]) a += Au[i] * Au[i], b += u[i] * u[i];
    return b > 0 ? std::sqrt(a / b) : std::nan("");
  };
  const double L = hi[0] - lo[0] + p.dx;
  Eigen::VectorXd sm(n), ch(n);
  for (int i = 0; i < n; ++i) {
    sm[i] = std::sin(M_PI * (p.X0[i][0] - lo[0] + 0.5 * p.dx) / L);
    long k = 0;
    for (int c = 0; c < DIM; ++c) k += std::lround((p.X0[i][c] - lo[c]) / p.dx);
    ch[i] = (k % 2 == 0) ? 1.0 : -1.0;
  }
  if (tables) {
    const Eigen::VectorXd Asm = S.A * sm, Pch = S.P * ch, Ach = S.A * ch;
    tables->push_back(particleTable(p, {"u_sinus", "Au_sinus", "u_damier", "Pu_damier", "Au_damier", "mRS_sur_rhoV0",
                                        "interieur"},
                                    [&](int i) {
                                      return std::vector<double>{sm[i], Asm[i], ch[i], Pch[i], Ach[i],
                                                                 p.mRS[i] / (p.rho[i] * p.V0[i]), double(in[i])};
                                    }));
  }
  std::vector<Measure> m = {{"particules", double(n), "-"},
                            {"erreur_A1", (S.A * one - one).cwiseAbs().maxCoeff(), "-"},
                            {"erreur_AX", eAX, "dx"},
                            {"erreur_masse", std::abs(mRS - mTot) / mTot, "-"},
                            {"masses_negatives", double(neg), "-"}};
  const std::string why = nIn == 0 ? "piece trop petite : aucune particule a plus de 3 supports du bord" : "";
  m.push_back({"attenuation_lisse", nIn ? ratio(sm) : std::nan(""), "-", why});
  m.push_back({"attenuation_damier", nIn ? ratio(ch) : std::nan(""), "-", why});
  return m;
}

// --- étape 3 : patch test ------------------------------------------------------
std::vector<Measure> patchTest(const CaseParams& c, std::vector<Table>* tables) {
  ParticleSet p;
  std::string why;
  if (!nodeGrid(c, p, why)) return notApplicable({"erreur_u", "erreur_sigma"}, why);
  SmoothingOperator S;
  prepare(p, c.method.supportFactor, S);
  // u = u0 + G X imposé sur tout le bord (G : petit gradient constant)
  Mat G = Mat::Zero();
  G(0, 0) = 2e-3;
  G(0, 1) = 3e-3;
  G(1, 0) = 1.5e-3;
  G(1, 1) = -2.5e-3;
  if constexpr (DIM == 3) G(2, 2) = 1e-3, G(2, 0) = -1e-3;
  const Vec u0 = Vec::Constant(1e-6);
  Vec hi = Vec::Zero();
  for (const Vec& X : p.X0) hi = hi.cwiseMax(X);
  StaticProblem pb;
  for (int i = 0; i < p.size(); ++i) {
    bool bd = false;
    for (int k = 0; k < DIM; ++k) bd = bd || p.X0[i][k] < 1e-12 * hi[k] || p.X0[i][k] > hi[k] * (1 - 1e-12);
    if (!bd) continue;
    const Vec ue = u0 + G * p.X0[i];
    for (int k = 0; k < DIM; ++k) pb.fixed.push_back({i, k, ue[k]});
  }
  const ElasticMaterial mat = elastic(c);
  const StaticResult R = solveStatic(p, S, mat, formulationOf(c), pb);
  if (!R.ok) return notApplicable({"erreur_u", "erreur_sigma"}, "resolution impossible : " + R.message);
  VoigtVec e = VoigtVec::Zero();
  if constexpr (DIM == 2) e << G(0, 0), G(1, 1), G(0, 1) + G(1, 0);
  else e << G(0, 0), G(1, 1), G(2, 2), G(1, 2) + G(2, 1), G(0, 2) + G(2, 0), G(0, 1) + G(1, 0);
  const VoigtVec se = elasticityMatrix(mat) * e;
  double eu = 0, umax = 0, es = 0;
  for (int i = 0; i < p.size(); ++i) {
    const Vec ue = u0 + G * p.X0[i];
    eu = std::max(eu, (R.u[i] - ue).norm());
    umax = std::max(umax, ue.norm());
    es = std::max(es, (R.stress[i] - se).norm());
  }
  if (tables)
    tables->push_back(particleTable(p, vecCols("u") + vecCols("u_exact") + std::vector<std::string>{"erreur_u"},
                                    [&](int i) {
                                      const Vec ue = u0 + G * p.X0[i];
                                      std::vector<double> r(R.u[i].data(), R.u[i].data() + DIM);
                                      r.insert(r.end(), ue.data(), ue.data() + DIM);
                                      r.push_back((R.u[i] - ue).norm() / umax);
                                      return r;
                                    }));
  return {{"particules", double(p.size()), "-"},
          {"erreur_u", eu / umax, "-"},
          {"erreur_sigma", es / se.norm(), "-"}};
}

// --- étape 3 : poutre de Timoshenko (2D) -------------------------------------
std::vector<Measure> beam(const CaseParams& c, std::vector<Table>* tables) {
  const auto names = {"erreur_u_L2", "erreur_energie", "erreur_sigma_xx"};
  if (DIM != 2) return notApplicable(names, "poutre de Timoshenko : 2D seulement (solution exacte plane)");
  if (c.geom.shape != Shape::Box || std::abs(c.geom.Lx - 4 * c.geom.Ly) > 1e-9 * c.geom.Lx)
    return notApplicable(names, "la poutre demande une boite de longueur Lx = 4 Ly");
  TimoshenkoBeam bm;
  bm.L = c.geom.Lx;
  bm.D = c.geom.Ly;
  bm.E = c.mat.E;
  bm.nu = c.mat.nu;
  bm.P = 1000.0;
  ParticleSet p;
  StaticProblem pb;
  bm.build(std::max(3, int(std::lround(c.geom.Ly / c.geom.dx)) + 1), c.geom.random, c.mat.rho0, p, pb);
  SmoothingOperator S;
  prepare(p, c.method.supportFactor, S);
  const ElasticMaterial mat = bm.material();
  const StaticResult R = solveStatic(p, S, mat, formulationOf(c), pb);
  if (!R.ok) return notApplicable(names, "resolution impossible : " + R.message);
  const VoigtMat Cinv = elasticityMatrix(mat).inverse();
  double nu2 = 0, eu2 = 0, ne = 0, ee = 0, es = 0, smax = 0;
  for (int i = 0; i < p.size(); ++i) {
    const Vec& X = p.X0[i];
    const Vec ue = bm.u(X);
    const VoigtVec sx = bm.sigma(X), ds = R.stress[i] - sx;
    nu2 += p.V0[i] * ue.squaredNorm();
    eu2 += p.V0[i] * (R.u[i] - ue).squaredNorm();
    ne += p.V0[i] * sx.dot(Cinv * sx);
    ee += p.V0[i] * ds.dot(Cinv * ds);
    es = std::max(es, std::abs(ds[0]));
    smax = std::max(smax, std::abs(sx[0]));
  }
  if (tables)
    tables->push_back(particleTable(p, vecCols("u") + vecCols("u_exact") +
                                           std::vector<std::string>{"sigma_xx", "sigma_xx_exact"},
                                    [&](int i) {
                                      const Vec ue = bm.u(p.X0[i]);
                                      std::vector<double> r(R.u[i].data(), R.u[i].data() + DIM);
                                      r.insert(r.end(), ue.data(), ue.data() + DIM);
                                      r.push_back(R.stress[i][0]);
                                      r.push_back(bm.sigma(p.X0[i])[0]);
                                      return r;
                                    }));
  return {{"particules", double(p.size()), "-"},
          {"erreur_u_L2", std::sqrt(eu2 / nu2), "-"},
          {"erreur_energie", std::sqrt(ee / ne), "-"},
          {"erreur_sigma_xx", es / smax, "-"}};
}

// --- étape 3 : spectre --------------------------------------------------------
std::vector<Measure> spectrum(const CaseParams& c, std::vector<Table>* tables) {
  const auto names = {"modes_nuls_en_trop_dni", "modes_nuls_en_trop_spg", "damier_dni", "damier_spg",
                      "rapport_damier_spg_dni"};
  ParticleSet p;
  std::string why;
  if (!nodeGrid(c, p, why)) return notApplicable(names, why);
  if (DIM * p.size() > 2500)
    return notApplicable(names, "nuage trop gros pour un calcul dense (DIM N > 2500) : augmenter dx");
  SmoothingOperator S;
  prepare(p, c.method.supportFactor, S);
  const ElasticMaterial mat = elastic(c);
  // DNI en coefficients Ũ (code explicite "classique") ; damier en déplacement
  // physique û = P Ũ (DNI) et u = A Ũ (SPG)
  const Spectrum dniGen = computeSpectrum(p, S, mat, Formulation::DNI, true);
  const Spectrum dni = computeSpectrum(p, S, mat, Formulation::DNI, false);
  const Spectrum spg = computeSpectrum(p, S, mat, Formulation::SPG, false);
  const Eigen::VectorXd cb = checkerboard(p);
  // coût du damier rapporté au 1er mode non rigide (flexion) : petit = mode parasite
  const double rD = rayleighQuotient(p, S, mat, Formulation::DNI, false, cb) / dni.omega2[kRigid];
  const double rS = rayleighQuotient(p, S, mat, Formulation::SPG, false, cb) / spg.omega2[kRigid];
  if (tables) {
    // spectre : w2 / w2max et indice d'oscillation de chaque mode
    Table t;
    t.name = "spectre";
    t.cols = {"mode", "w2_dni", "osc_dni", "w2_spg", "osc_spg"};
    const double mD = dni.omega2.maxCoeff(), mS = spg.omega2.maxCoeff();
    for (int k = 0; k < dni.omega2.size(); ++k)
      t.rows.push_back({double(k), dni.omega2[k] / mD, dni.osc[k], spg.omega2[k] / mS, spg.osc[k]});
    tables->push_back(t);
    // formes : 1er mode non rigide et 1er mode « en damier » de chaque formulation
    auto firstChecker = [](const Spectrum& sp) {
      for (int k = kRigid; k < sp.omega2.size(); ++k)
        if (sp.checkerLike(k)) return k;
      return kRigid;
    };
    const int kD = firstChecker(dni), kS = firstChecker(spg);
    tables->push_back(particleTable(p, vecCols("dni_mode1") + vecCols("dni_damier") + vecCols("spg_mode1") +
                                           vecCols("spg_damier"),
                                    [&](int i) {
                                      std::vector<double> r;
                                      for (const auto& [sp, k] : {std::pair{&dni, kRigid}, std::pair{&dni, kD},
                                                                  std::pair{&spg, kRigid}, std::pair{&spg, kS}}) {
                                        const auto col = sp->modes.col(k);
                                        const double mx = col.cwiseAbs().maxCoeff();
                                        for (int d = 0; d < DIM; ++d) r.push_back(col[DIM * i + d] / mx);
                                      }
                                      return r;
                                    }));
  }
  return {{"particules", double(p.size()), "-"},
          {"modes_nuls_en_trop_dni", double(dniGen.nZero - kRigid), "-"},
          {"modes_nuls_en_trop_spg", double(spg.nZero - kRigid), "-"},
          {"damier_dni", rD, "-"},
          {"damier_spg", rS, "-"},
          {"rapport_damier_spg_dni", rS / rD, "-"}};
}

} // namespace

std::vector<Measure> runAnalysis(const CaseParams& c, Solver& s, std::vector<Table>* tables) {
  switch (c.run.analysis) {
  case Analysis::ShapeFunctions: return shapeFunctions(s, tables);
  case Analysis::Smoothing: return smoothing(s, tables);
  case Analysis::PatchTest: return patchTest(c, tables);
  case Analysis::Beam: return beam(c, tables);
  case Analysis::Spectrum: return spectrum(c, tables);
  case Analysis::Dynamics: break;
  }
  return {};
}
