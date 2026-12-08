// =============================================================================
//  test_elasticity.cpp — élasticité linéaire statique, DNI contre SPG (étape 3)
//
//    1. le damier : son gradient aux particules est NUL à l'intérieur d'une
//       grille régulière (cause des modes parasites de la DNI)
//    2. patch test : déplacement linéaire imposé sur tout le bord
//    3. spectre K φ = ω² M φ d'un carré libre : modes nuls, modes parasites
//    4. poutre console de Timoshenko : erreurs et convergence
//  (2D : déformations planes / contraintes planes. 3D : sections 1 à 3 réduites)
// =============================================================================
#include "Elasticity.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"
#include "Smoothing.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int failures = 0;


void expect(const char* name, double v, double tol, bool lessThan = true) {
  const bool ok = lessThan ? (v <= tol) : (v >= tol);
  std::printf("    %-52s %10.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

// Voisins + RK + lissage (méthode LU : petits nuages, résultat exact) + masse
void prepare(ParticleSet& p, double d, SmoothingOperator& S) {
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
  S.method = SmoothingOperator::Method::LU_P;
  S.build(p);
  computeLumpedMass(p, S);
}

// Grille de noeuds n^DIM sur [0,L]^DIM
ParticleSet unitGrid(int nPerSide, double L, bool random) {
  ParticleSet p;
  Vec lo = Vec::Zero(), hi = Vec::Constant(L);
  int n[DIM];
  for (int d = 0; d < DIM; ++d) n[d] = nPerSide;
  makeNodeGrid(lo, hi, n, random, 1000.0, p);
  return p;
}

bool onBoundary(const ParticleSet& p, int i, double L) {
  for (int d = 0; d < DIM; ++d)
    if (std::abs(p.X0[i][d]) < 1e-12 * L || std::abs(p.X0[i][d] - L) < 1e-12 * L) return true;
  return false;
}

// -----------------------------------------------------------------------------
// (1) Le damier ũ_J = (-1)^(i+j(+k)) e_x a un gradient nul aux particules
//     intérieures : les voisins symétriques ±dx ont le même signe et des
//     gradients opposés, leurs contributions s'annulent deux à deux.
// -----------------------------------------------------------------------------
void testCheckerboard(double d) {
  std::printf("\n(1) Damier : deformation aux particules, grille reguliere, d = %.1f\n", d);
  const int nps = (DIM == 2) ? 12 : 8;
  ParticleSet p = unitGrid(nps, 1.0, false);
  SmoothingOperator S;
  prepare(p, d, S);
  const int n = p.size();
  const Eigen::VectorXd ut = checkerboard(p);
  const auto eps = strainsFrom(p, S, Formulation::DNI, ut);
  double inMax = 0, bdMax = 0;
  const double margin = d * p.dx + 1e-9; // particule dont le support ne touche pas le bord
  for (int i = 0; i < n; ++i) {
    bool in = true;
    for (int c = 0; c < DIM; ++c) in = in && p.X0[i][c] > margin && p.X0[i][c] < 1.0 - margin;
    (in ? inMax : bdMax) = std::max(in ? inMax : bdMax, eps[i].cwiseAbs().maxCoeff() * p.dx);
  }
  std::printf("    (info) max |eps| dx pres des bords = %.3f\n", bdMax);
  expect("max |eps| dx a l'interieur (doit etre ~0)", inMax, 1e-12);

  // Contrôle de l'assemblage : pour un champ LINÉAIRE ũ = G X (que RK
  // reproduit exactement), ½ Ũᵀ K Ũ doit valoir ½ ε:C:ε × aire, car Σ V0 = aire.
  ElasticMaterial mat;
  const VoigtMat C = elasticityMatrix(mat);
  const SpMat K = assembleStiffness(p, C);
  Mat G = Mat::Zero();
  G(0, 0) = 1e-3;
  G(0, 1) = 2e-3;
  G(1, 0) = -0.5e-3;
  G(DIM - 1, DIM - 1) += 0.7e-3;
  Eigen::VectorXd lin(DIM * n);
  for (int i = 0; i < n; ++i) lin.segment<DIM>(DIM * i) = G * p.X0[i];
  VoigtVec e;
  if constexpr (DIM == 2) e << G(0, 0), G(1, 1), G(0, 1) + G(1, 0);
  else e << G(0, 0), G(1, 1), G(2, 2), G(1, 2) + G(2, 1), G(0, 2) + G(2, 0), G(0, 1) + G(1, 0);
  const double Wex = 0.5 * e.dot(C * e) * 1.0; // aire (volume) du carré unité
  const double Wh = 0.5 * lin.dot(K * lin);
  expect("assemblage K : |W(champ lineaire) - W_exact| / W", std::abs(Wh - Wex) / Wex, 1e-12);
}

// -----------------------------------------------------------------------------
// (2) Patch test : u_exact linéaire imposé sur tout le bord, rien d'autre.
//     Une méthode "consistante" doit retrouver u linéaire partout et une
//     contrainte uniforme. On mesure DNI, SPG et la variante.
// -----------------------------------------------------------------------------
struct PatchErr {
  double u, sigma;
};

PatchErr patchTest(Formulation form, bool random, double d, int nps) {
  ParticleSet p = unitGrid(nps, 1.0, random);
  SmoothingOperator S;
  prepare(p, d, S);
  ElasticMaterial mat;
  mat.E = 1.0;
  mat.nu = 0.3;
  // champ linéaire u = u0 + G X (G = gradient constant, petit) [m]
  Mat G;
  Vec u0;
  if constexpr (DIM == 2) {
    G << 2e-3, 3e-3, 1.5e-3, -2.5e-3;
    u0 << 1e-3, -1e-3;
  } else {
    G << 2e-3, 3e-3, -1e-3, 1.5e-3, -2.5e-3, 0.5e-3, 1e-3, 0.7e-3, 1.2e-3;
    u0 << 1e-3, -1e-3, 0.5e-3;
  }
  StaticProblem pb;
  for (int i = 0; i < p.size(); ++i)
    if (onBoundary(p, i, 1.0)) {
      const Vec ue = u0 + G * p.X0[i];
      for (int c = 0; c < DIM; ++c) pb.fixed.push_back({i, c, ue[c]});
    }
  const StaticResult R = solveStatic(p, S, mat, form, pb);
  if (!R.ok) return {1e30, 1e30};
  // contrainte exacte : ε = sym(G)
  VoigtVec epsEx;
  if constexpr (DIM == 2) epsEx << G(0, 0), G(1, 1), G(0, 1) + G(1, 0);
  else epsEx << G(0, 0), G(1, 1), G(2, 2), G(1, 2) + G(2, 1), G(0, 2) + G(2, 0), G(0, 1) + G(1, 0);
  const VoigtVec sEx = elasticityMatrix(mat) * epsEx;
  double eu = 0, es = 0;
  for (int i = 0; i < p.size(); ++i) {
    const Vec ue = u0 + G * p.X0[i];
    eu = std::max(eu, (R.u[i] - ue).norm() / G.norm());
    es = std::max(es, (R.stress[i] - sEx).norm() / sEx.norm());
  }
  return {eu, es};
}

// Contrainte d'intégration (Chen et al. 2001) : pour une particule I dont le
// support ne touche pas le bord, ∫ ∇Psi_I dΩ = 0 exactement (théorème de la
// divergence, Psi_I nulle sur le bord). La DNI remplace l'intégrale par
// Σ_K ∇Psi_I(X_K) V0_K : si ce n'est pas 0, une contrainte uniforme produit
// des forces parasites et le patch test échoue. Renvoie le max, sans dimension.
double integrationConstraint(bool random, double d, int nps) {
  ParticleSet p = unitGrid(nps, 1.0, random);
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
  std::vector<Vec> g(p.size(), Vec::Zero());
  for (int K = 0; K < p.size(); ++K)
    for (int e = p.off[K]; e < p.off[K + 1]; ++e) g[p.nbr[e]] += p.dpsi[e] * p.V0[K];
  double mx = 0;
  const double a = d * p.dx, Vn = std::pow(p.dx, DIM);
  for (int I = 0; I < p.size(); ++I) {
    bool deep = true;
    for (int c = 0; c < DIM; ++c) deep = deep && p.X0[I][c] > a + 0.31 * p.dx && p.X0[I][c] < 1.0 - a - 0.31 * p.dx;
    if (deep) mx = std::max(mx, g[I].norm() * p.dx / Vn);
  }
  return mx;
}

void testPatch() {
  std::printf("\n(2) Patch test lineaire (u impose sur tout le bord)\n");
  const int npsC = (DIM == 2) ? 11 : 6;
  std::printf("    (info) contrainte d'integration max |sum_K grad Psi_I(X_K) V_K| dx / dx^DIM, particules loin du bord :\n");
  std::printf("           reguliere d=1.5 : %.2e   d=2 : %.2e   perturbee d=1.5 : %.2e   d=2 : %.2e\n",
              integrationConstraint(false, 1.5, npsC), integrationConstraint(false, 2.0, npsC),
              integrationConstraint(true, 1.5, npsC), integrationConstraint(true, 2.0, npsC));
  std::printf("    erreur u : max |u - u_ex| / |grad u| ; erreur sigma : max |s - s_ex| / |s_ex|\n");
  const int nps = (DIM == 2) ? 11 : 6;
  double worstRegular = 0;
  for (bool random : {false, true})
    for (double d : {1.5, 2.0}) {
      std::printf("    grille %-9s d = %.1f :", random ? "perturbee" : "reguliere", d);
      for (Formulation f : {Formulation::DNI, Formulation::SPG, Formulation::SPG_GRAD}) {
        const PatchErr e = patchTest(f, random, d, nps);
        std::printf("  %s u %.1e s %.1e |", formulationName(f), e.u, e.sigma);
        if (!random) worstRegular = std::max(worstRegular, e.sigma);
      }
      std::printf("\n");
    }
  // La DNI (et donc SPG, même K) ne passe PAS exactement le patch test : on le
  // constate (erreur >> 1e-10). On vérifie seulement que l'erreur reste petite
  // sur grille régulière (quelques %), ce qui détecterait une erreur de code.
  expect("grille reguliere : pire erreur relative sur sigma", worstRegular, 0.1);
}

// -----------------------------------------------------------------------------
// (3) Spectre d'un carré libre
// -----------------------------------------------------------------------------
void testSpectrum(double d, bool random) {
  const int nps = (DIM == 2) ? 12 : 6;
  std::printf("\n(3) Spectre K phi = w2 M phi, carre libre %d^%d particules, d = %.1f, grille %s\n", nps, DIM, d,
              random ? "perturbee" : "reguliere");
  ParticleSet p = unitGrid(nps, 1.0, random);
  SmoothingOperator S;
  prepare(p, d, S);
  ElasticMaterial mat;
  mat.E = 1.0;
  mat.nu = 0.3;
  const int nRigid = (DIM == 2) ? 3 : 6;
  struct Case {
    Formulation f;
    bool gen;
    const char* name;
  };
  const Case cases[] = {{Formulation::DNI, true, "DNI   (coef. U~)"},
                        {Formulation::DNI, false, "DNI   (u^ = P U~)"},
                        {Formulation::SPG, false, "SPG   (u = A U~)"},
                        {Formulation::SPG_GRAD, false, "SPGgr (u = A U~)"}};
  double ratioDNI = 0, ratioSPG = 0;
  for (const Case& c : cases) {
    const Spectrum sp = computeSpectrum(p, S, mat, c.f, c.gen);
    const double wmax = sp.omega2.maxCoeff();
    std::printf("    %-18s modes nuls = %d (attendu %d)   w2max = %.3e   (osc du damier = %.2f)\n", c.name, sp.nZero,
                nRigid, wmax, sp.oscChecker);
    std::printf("        10 premiers modes non rigides  w2/w2max (osc) :\n        ");
    for (int k = nRigid; k < nRigid + 10; ++k)
      std::printf("%.2e(%.2f) ", sp.omega2[k] / wmax, sp.osc[k]);
    std::printf("\n");
    // Modes "parasites" : en damier (osc > moitié de celui du damier) parmi les 10% les plus bas
    const int nd = (int)sp.omega2.size();
    int nSpur = 0;
    double firstSpur = -1;
    for (int k = nRigid; k < nd / 10; ++k)
      if (sp.checkerLike(k)) {
        ++nSpur;
        if (firstSpur < 0) firstSpur = sp.omega2[k] / wmax;
      }
    int kOsc = -1; // premier mode oscillant (le moins cher des modes "en damier")
    for (int k = nRigid; k < nd && kOsc < 0; ++k)
      if (sp.checkerLike(k)) kOsc = k;
    if (kOsc >= 0)
      std::printf("        1er mode en damier : n.%d, w2 / w2(1er mode) = %.2f\n", kOsc - nRigid + 1,
                  sp.omega2[kOsc] / sp.omega2[nRigid]);
    std::printf("        modes en damier dans les 10%% les plus bas : %d", nSpur);
    if (nSpur) std::printf(" ; le plus bas : w2/w2max = %.2e", firstSpur);
    std::printf("\n");
    // Le damier PHYSIQUE (déplacement des particules alterné en x) : son
    // quotient de Rayleigh, rapporté au 1er mode non rigide (flexion, régulier).
    // Petit rapport = le damier coûte aussi peu qu'une flexion = mode parasite.
    const Eigen::VectorXd cb = checkerboard(p);
    const double rq = rayleighQuotient(p, S, mat, c.f, c.gen, cb);
    std::printf("        damier physique : w2(damier) / w2(1er mode) = %.3e   (w2/w2max = %.3e)\n",
                rq / sp.omega2[nRigid], rq / wmax);
    if (c.f == Formulation::DNI && !c.gen) ratioDNI = rq / sp.omega2[nRigid];
    if (c.f == Formulation::SPG) ratioSPG = rq / sp.omega2[nRigid];
    if (c.f == Formulation::DNI && c.gen) expect("DNI : nombre de modes nuls - rigides", sp.nZero - nRigid, 0);
    if (c.f == Formulation::SPG) expect("SPG : nombre de modes nuls - rigides", sp.nZero - nRigid, 0);
  }
  // Effet mesuré de SPG : le damier physique coûte plus cher qu'en DNI (û = P Ũ)
  expect("damier : rapport SPG / DNI(u^) (doit etre > 1)", ratioSPG / ratioDNI, 1.0, false);
}

// -----------------------------------------------------------------------------
// (4) Poutre console de Timoshenko (2D, contraintes planes)
//     Encastrée en x = 0 (déplacement exact imposé), effort de cisaillement
//     parabolique en x = L, bords y = ±D/2 libres. Solution exacte connue
//     (Timoshenko & Goodier) : on mesure l'erreur et sa convergence.
//     Unités cohérentes quelconques (classique : L = 48, D = 12, E = 3e7, P = 1000).
// -----------------------------------------------------------------------------
struct BeamErr {
  double eu, ee, es; // erreur L2 relative de u, erreur relative en énergie, max |σ_xx - exact| / max |σ_xx|
  int n;
};

BeamErr beamError(Formulation form, double d, int ny, bool random) {
  const TimoshenkoBeam bm;
  ParticleSet p;
  StaticProblem pb;
  bm.build(ny, random, 1.0, p, pb);
  SmoothingOperator S;
  prepare(p, d, S);
  const ElasticMaterial mat = bm.material();
  const StaticResult R = solveStatic(p, S, mat, form, pb);
  if (!R.ok) return {1e30, 1e30, 1e30, p.size()};
  const VoigtMat C = elasticityMatrix(mat);
  const VoigtMat Cinv = C.inverse();
  double nu2 = 0, eu2 = 0, ne = 0, ee = 0, es = 0, smax = 0;
  for (int i = 0; i < p.size(); ++i) {
    const Vec& X = p.X0[i];
    const Vec ue = bm.u(X);
    const VoigtVec se = bm.sigma(X), ds = R.stress[i] - se;
    nu2 += p.V0[i] * ue.squaredNorm();
    eu2 += p.V0[i] * (R.u[i] - ue).squaredNorm();
    ne += p.V0[i] * se.dot(Cinv * se);
    ee += p.V0[i] * ds.dot(Cinv * ds);
    es = std::max(es, std::abs(ds[0]));
    smax = std::max(smax, std::abs(se[0]));
  }
  return {std::sqrt(eu2 / nu2), std::sqrt(ee / ne), es / smax, p.size()};
}

[[maybe_unused]] void testBeam(bool random) {
  std::printf("\n(4) Poutre de Timoshenko 48 x 12, grille %s\n", random ? "perturbee" : "reguliere");
  std::printf("    eu = erreur L2 relative de u ; ee = erreur relative en energie ; es = max|dsxx|/max|sxx|\n");
#ifdef NDEBUG
  const int nys[] = {5, 9, 17, 33};
  const int nRef = 4;
#else
  const int nys[] = {5, 9, 17, 33}; // en Debug on s'arrête à 17 (sinon ~2 min)
  const int nRef = 3;
#endif
  for (double d : {1.5, 2.0})
    for (Formulation f : {Formulation::DNI, Formulation::SPG}) {
      std::printf("    %-4s d = %.1f\n", formulationName(f), d);
      BeamErr prev{0, 0, 0, 0};
      for (int k = 0; k < nRef; ++k) {
        const BeamErr e = beamError(f, d, nys[k], random);
        std::printf("      %5d part.  eu %.3e  ee %.3e  es %.3e", e.n, e.eu, e.ee, e.es);
        if (k > 0) // ordre de convergence : h divisé par 2 à chaque fois
          std::printf("   ordres : u %.2f  energie %.2f", std::log2(prev.eu / e.eu), std::log2(prev.ee / e.ee));
        std::printf("\n");
        if (k == nRef - 1 && !random) // grille régulière : convergence d'ordre ≈ 2 en déplacement
          expect("ordre de convergence L2 de u (derniere etape)", std::log2(prev.eu / e.eu), 1.8, false);
        prev = e;
      }
    }
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0); // affichage ligne par ligne (suivi en direct)
  std::printf("=== test_elasticity (DIM = %d) ===\n", DIM);
  testCheckerboard(1.5);
  testCheckerboard(2.0);
  testPatch();
#ifdef NDEBUG
  const bool full = true;
#else
  const bool full = (DIM == 2); // en Debug, les spectres denses 3D sont très lents (~1 min chacun)
#endif
  if (full) testSpectrum(1.5, false);
  testSpectrum(2.0, false);
  if (full) testSpectrum(1.5, true);
  if constexpr (DIM == 2) {
    testBeam(false);
    testBeam(true);
  }
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
