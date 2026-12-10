// =============================================================================
// test_fracture.cpp — rupture par liens (étape 7b, fiche 07b)
// =============================================================================
//   (a) Rupture FORCÉE : on coupe tous les liens qui traversent le plan
//       x = Lx/2 d'une barre en mouvement, et on isole une particule.
//       Au recalcul du noyau qui suit, on vérifie :
//         - partition de l'unité Σ_J ψ_J(X_K) = 1 sur les voisins restants ;
//         - aucun lien rompu ne reste dans le CSR ;
//         - masse : Σ m_I (lissée) = Σ m̂ ; quantité de mouvement Σ m̂ û̇ et
//           Σ m_I u̇_I inchangées ;
//         - la particule isolée garde sa masse et sa vitesse (elle "vole").
//   (b) Éprouvette en traction rapide (vitesses opposées aux deux bouts,
//       cuivre JC, FS = 0.4, STRETCH = 1.2) : elle casse en deux morceaux ;
//       force max et allongement à rupture sur 2 résolutions.
//   (d) Compression pure : barre de Taylor avec rupture activée (FS = 0.4) :
//       aucun lien ne doit casser si STRETCH ≥ 1 n'est jamais atteint en
//       compression... ce qui n'est PAS garanti au bord du champignon (le
//       pied s'étale) : on mesure, et on vérifie qu'avec FS très grand le
//       résultat est identique au calcul sans rupture.
// =============================================================================
#include "Geometry.hpp"
#include "Material.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <chrono>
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
  std::printf("    %-62s %11.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

uint64_t key(int a, int b) {
  if (a > b) std::swap(a, b);
  return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

Material copper() {
  Material m = cuivreOFHC();
  m.plastic = true;
  return m;
}

// Barre (boîte) Lx x Ly (x Lz) de cuivre, grandes transformations, MC-SPG
void makeBar(Solver& s, double Lx, double Ly, double dx) {
  GeometryParams g;
  g.shape = Shape::Box;
  g.Lx = Lx;
  g.Ly = Ly;
  g.Lz = Ly;
  g.dx = dx;
  s.mat = copper();
  generateParticles(g, s.mat.rho0, s.p);
  s.init();
}

// Σ m̂ û̇ et Σ m u̇
void momenta(const Solver& s, Vec& Ph, Vec& Ps, double& Mh, double& Ms) {
  const auto& d = s.dyn;
  Ph.setZero();
  Ps.setZero();
  Mh = Ms = 0;
  for (int i = 0; i < s.p.size(); ++i) {
    Ph += d.mhat[i] * d.vhat[i];
    Ps += d.massOf(i) * s.p.v[i];
    Mh += d.mhat[i];
    Ms += d.massOf(i);
  }
}

// --- (a) rupture forcée ------------------------------------------------------
void testForcedBreak() {
  std::printf("\n(a) Rupture forcee : coupe au plan x = L/2 + une particule isolee\n");
  Solver s;
  const double L = 10e-3, H = 2e-3, dx = 0.25e-3;
  makeBar(s, L, H, dx);
  s.bondFailure = true;
  s.bondFS = 1e9; // le critère ne casse rien tout seul : on casse à la main
  // vitesse non uniforme (rotation + cisaillement) : un test plus dur qu'une translation
  for (int i = 0; i < s.p.size(); ++i) {
    s.p.v[i].setZero();
    s.p.v[i][0] = 5.0 + 200.0 * s.p.X0[i][1];
    s.p.v[i][1] = -300.0 * (s.p.X0[i][0] - 0.5 * L);
  }
  for (int k = 0; k < 3; ++k) s.step(s.stableTimeStep());
  auto& d = s.dyn;
  // particule à isoler : la plus proche du centre de la moitié droite
  int iso = 0;
  Vec c = Vec::Zero();
  c[0] = 0.75 * L;
  c[1] = 0.5 * H;
  if (DIM == 3) c[2] = 0.5 * H;
  for (int i = 0; i < s.p.size(); ++i)
    if ((s.p.X0[i] - c).norm() < (s.p.X0[iso] - c).norm()) iso = i;
  int cut = 0;
  for (int K = 0; K < s.p.size(); ++K)
    for (int e = s.p.off[K] + 1; e < s.p.off[K + 1]; ++e) {
      const int J = s.p.nbr[e];
      const bool cross = (s.p.X0[K][0] < 0.5 * L) != (s.p.X0[J][0] < 0.5 * L);
      if (cross || K == iso || J == iso) cut += d.brokenPairs.insert(key(K, J)).second ? 1 : 0;
    }
  const Vec vIso = d.vhat[iso];
  Vec Ph0, Ps0, Ph1, Ps1;
  double Mh0, Ms0, Mh1, Ms1;
  momenta(s, Ph0, Ps0, Mh0, Ms0);
  d.resetKernel(s.p); // le recalcul que provoque une rupture
  momenta(s, Ph1, Ps1, Mh1, Ms1);
  const double Pref = Ph0.norm() + 1e-30;
  // partition de l'unité et liens rompus absents
  double puErr = 0;
  int stillThere = 0;
  for (int K = 0; K < s.p.size(); ++K) {
    double sum = 0;
    for (int e = s.p.off[K]; e < s.p.off[K + 1]; ++e) {
      sum += s.p.psi[e];
      if (s.p.nbr[e] != K && d.brokenPairs.count(key(K, s.p.nbr[e]))) ++stillThere;
    }
    puErr = std::max(puErr, std::abs(sum - 1));
  }
  std::printf("    %d liens coupes, %d particule(s) isolee(s)\n", cut, d.isolatedParticles);
  expect("partition de l'unite apres rupture : max |sum psi - 1|", puErr, 1e-10);
  expect("liens rompus encore dans le CSR", stillThere, 0);
  expect("particules isolees (1 attendue)", std::abs(d.isolatedParticles - 1), 0);
  expect("masse lissee : |sum m - sum m^| / sum m^", std::abs(Ms1 - Mh1) / Mh1, 1e-12);
  expect("masse m^ inchangee", std::abs(Mh1 - Mh0) / Mh0, 0);
  expect("qdm sum m^ u^ : |dP| / |P|", (Ph1 - Ph0).norm() / Pref, 1e-12);
  expect("qdm sum m u (lissee) : |dP| / |P|", (Ps1 - Ph1).norm() / Pref, 1e-12);
  expect("particule isolee : m lissee = m^ (rel.)", std::abs(d.massOf(iso) - d.mhat[iso]) / d.mhat[iso], 1e-12);
  expect("particule isolee : |u - u^| / |u^|", (s.p.v[iso] - d.vhat[iso]).norm() / d.vhat[iso].norm(), 1e-12);
  // elle vole ensuite à vitesse constante (aucune force : aucun voisin)
  const Vec x0 = s.p.x[iso], v0 = d.vhat[iso];
  double t = 0;
  for (int k = 0; k < 20; ++k) {
    const double dt = s.stableTimeStep();
    s.step(dt);
    t += dt;
  }
  // (pas exactement 0 : aux recalculs, MATCH rétablit P et L du solide par un
  // petit mouvement de corps rigide appliqué à TOUTES les particules libres)
  expect("particule isolee : |x - (x0 + v t)| / (|v| t)", (s.p.x[iso] - x0 - v0 * t).norm() / (v0.norm() * t), 1e-5);
  std::printf("    (vitesse de la particule isolee avant coupe |v| = %.3f m/s, apres %.3f m/s)\n", vIso.norm(),
              v0.norm());
}

// --- (b) éprouvette en traction ---------------------------------------------
struct TensionResult {
  double Fmax = 0, elongAtBreak = -1;
  long broken = 0;
  int pieces = 0;
  double xBreak = 0;
  double seconds = 0;
};

// nombre de morceaux : composantes connexes du graphe des liens restants
int countPieces(const Solver& s, double& xBreakMid) {
  const int n = s.p.size();
  std::vector<int> comp(n, -1);
  int nc = 0;
  std::vector<int> stack;
  std::vector<int> sizes;
  for (int i = 0; i < n; ++i) {
    if (comp[i] >= 0) continue;
    stack.assign(1, i);
    comp[i] = nc;
    int sz = 0;
    while (!stack.empty()) {
      const int K = stack.back();
      stack.pop_back();
      ++sz;
      for (int e = s.p.off[K]; e < s.p.off[K + 1]; ++e) {
        const int J = s.p.nbr[e];
        if (comp[J] < 0) {
          comp[J] = nc;
          stack.push_back(J);
        }
      }
    }
    sizes.push_back(sz);
    ++nc;
  }
  // morceaux "réels" : plus de 5 % des particules (les particules isolées ne comptent pas)
  int big = 0;
  for (int sz : sizes) big += (sz > n / 20) ? 1 : 0;
  // position (initiale) de la rupture : milieu entre les deux plus gros morceaux
  double xa = -1e30, xb = 1e30;
  if (big >= 2) {
    std::vector<int> order(nc);
    for (int i = 0; i < nc; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return sizes[a] > sizes[b]; });
    for (int i = 0; i < n; ++i) {
      if (comp[i] == order[0]) xa = std::max(xa, s.p.X0[i][0]);
      if (comp[i] == order[1]) xb = std::min(xb, s.p.X0[i][0]);
    }
    if (xa > xb) std::swap(xa, xb);
  }
  xBreakMid = 0.5 * (xa + xb);
  return big;
}

TensionResult tension(double dx, double vEnd, bool verbose) {
  Solver s;
  const double L = 20e-3, H = 4e-3;
  makeBar(s, L, H, dx);
  s.bondFailure = true;
  s.bondFS = std::getenv("SPG_FS") ? std::atof(std::getenv("SPG_FS")) : 0.4;
  s.bondStretch = 1.2;
  // mors : deux couches de particules à chaque bout, vitesse imposée ±vEnd ;
  // vitesse initiale linéaire (pas d'onde de choc au départ)
  std::vector<int> gripR;
  for (int i = 0; i < s.p.size(); ++i) {
    const double x = s.p.X0[i][0];
    s.p.v[i].setZero();
    s.p.v[i][0] = vEnd * (2 * x / L - 1);
    if (x < 1.5 * dx || x > L - 1.5 * dx) {
      s.p.bcType[i] = BC_VELOCITY;
      s.p.bcValue[i] = Vec::Zero();
      s.p.bcValue[i][0] = (x < 0.5 * L) ? -vEnd : vEnd;
      s.p.v[i] = s.p.bcValue[i];
      if (x > 0.5 * L) gripR.push_back(i);
    }
  }
  TensionResult r;
  const auto t0 = std::chrono::steady_clock::now();
  // Défaut : une bande centrale |x − L/2| < 1 mm un peu plus chaude (+50 K,
  // σy −3 % environ). Sans défaut, la déformation reste uniforme jusqu'à
  // ε̄p = FS partout et la barre se fragmente en tranches (fiche 07b §4).
  s.step(1e-12); // initState : T = Troom
  for (int i = 0; i < s.p.size(); ++i)
    if (std::abs(s.p.X0[i][0] - 0.5 * L) < 1e-3) s.p.T[i] += 50.0;
  const double tEnd = 0.6 * L / (2 * vEnd); // allongement 60 %
  double xBreak = 0;
  long lastCheck = 0;
  while (s.time < tEnd && !s.diverged) {
    s.step(s.stableTimeStep());
    double F = 0;
    for (int i : gripR) F += s.dyn.fint[i][0];
    if (F > r.Fmax) r.Fmax = F;
    if (r.elongAtBreak < 0 && s.dyn.bondsBroken > 0 && s.stepCount - lastCheck >= 50) {
      lastCheck = s.stepCount;
      if (countPieces(s, xBreak) >= 2) {
        r.elongAtBreak = 2 * vEnd * s.time / L;
        r.xBreak = xBreak;
        // on laisse les morceaux se séparer un peu, puis on s'arrête
        const double tStop = s.time + 0.05 * L / vEnd;
        while (s.time < tStop && !s.diverged) s.step(s.stableTimeStep());
        break;
      }
    }
  }
  r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  // SPG_DUMP=prefixe : état final (positions, ε̄p, damage) pour les figures de la fiche 07b
  if (const char* dump = std::getenv("SPG_DUMP")) {
    char name[256];
    std::snprintf(name, sizeof name, "%s_%dd_dx%.3f.csv", dump, DIM, dx * 1e3);
    if (FILE* f = std::fopen(name, "w")) {
      std::fprintf(f, DIM == 3 ? "x,y,z,epsp,damage\n" : "x,y,epsp,damage\n");
      for (int i = 0; i < s.p.size(); ++i) {
        for (int c = 0; c < DIM; ++c) std::fprintf(f, "%.6e,", s.p.x[i][c]);
        std::fprintf(f, "%.4f,%.4f\n", s.p.epsp[i], s.p.damage[i]);
      }
      std::fclose(f);
    }
  }
  r.broken = s.dyn.bondsBroken;
  r.pieces = countPieces(s, xBreak);
  if (verbose) {
    double ep = 0;
    for (double e : s.p.epsp) ep = std::max(ep, e);
    std::printf("    dx = %.3f mm : %d particules, %ld pas, %ld liens rompus, %d morceau(x), eps_p max %.2f%s\n",
                dx * 1e3, s.p.size(), s.stepCount, r.broken, r.pieces, ep, s.diverged ? " DIVERGENCE" : "");
    if (s.diverged) std::printf("      %s\n", s.divergenceMessage.c_str());
    std::printf("      RK degeneres au dernier recalcul : %d, particules isolees : %d\n", s.dyn.rkDegenerateLast,
                s.dyn.isolatedParticles);
    std::printf("      F max = %.1f N%s, allongement a rupture = %.1f %%, rupture a x0 = %.2f mm (%.0f s)\n", r.Fmax,
                DIM == 2 ? "/m" : "", 100 * r.elongAtBreak, r.xBreak * 1e3, r.seconds);
  }
  return r;
}

void testTension() {
  const double v = 10.0; // m/s à chaque bout : 1000 /s sur 20 mm
  std::printf("\n(b) Eprouvette cuivre 20 x 4 mm en traction rapide (+-%.0f m/s), FS 0.4, STRETCH 1.2\n", v);
  std::vector<double> dxs = kRelease ? std::vector<double>{0.5e-3, 0.35e-3, 0.25e-3} : std::vector<double>{0.5e-3};
  if (DIM == 3) dxs = kRelease ? std::vector<double>{0.5e-3, 0.4e-3} : std::vector<double>{};
  std::vector<TensionResult> rs;
  for (double dx : dxs) rs.push_back(tension(dx, v, true));
  for (const auto& r : rs) {
    expect("l'eprouvette casse (>= 2 morceaux) (1 = oui)", r.pieces >= 2 ? 1.0 : 0.0, 1.0, false);
    expect("rupture dans la partie utile (|x - L/2| / (L/2))", std::abs(r.xBreak - 10e-3) / 10e-3, 0.85);
  }
  if (rs.size() >= 2) {
    const auto& a = rs[rs.size() - 2];
    const auto& b = rs.back();
    expect("convergence : |dF max| / F max (2 dernieres resolutions)", std::abs(a.Fmax - b.Fmax) / b.Fmax, 0.05);
    // L'allongement à rupture n'est PAS testé : avec un critère local (sans
    // longueur interne), il dépend de la résolution (fiche 07b §4). On l'affiche.
    std::printf("    allongement a rupture : %.1f %% puis %.1f %% (non converge, voir fiche 07b)\n",
                100 * a.elongAtBreak, 100 * b.elongAtBreak);
  }
}

// --- (d) compression : la barre de Taylor -----------------------------------
struct TaylorOut {
  double Lf = 0;
  long broken = 0;
};
TaylorOut taylor(bool bonds, double FS) {
  Solver s;
  GeometryParams g;
  g.shape = Shape::TaylorBar;
  g.R = 3.8e-3;
  g.H = 25.4e-3;
  g.dx = DIM == 3 ? 0.5e-3 : 0.25e-3;
  s.mat = copper();
  generateParticles(g, s.mat.rho0, s.p);
  s.init();
  for (int i = 0; i < s.p.size(); ++i) {
    s.p.v[i].setZero();
    s.p.v[i][DIM - 1] = -190.0;
  }
  s.wallEnabled = true;
  s.wallAxis = DIM - 1;
  s.bondFailure = bonds;
  s.bondFS = FS;
  const double tEnd = kRelease ? 80e-6 : 10e-6;
  while (s.time < tEnd && !s.diverged) s.step(s.stableTimeStep());
  TaylorOut o;
  for (const Vec& x : s.p.x) o.Lf = std::max(o.Lf, x[DIM - 1]);
  o.broken = s.dyn.bondsBroken;
  return o;
}

void testCompression() {
  std::printf("\n(d) Compression : barre de Taylor cuivre %dD avec rupture\n", DIM);
  if (DIM == 3 && !kRelease) {
    std::printf("  (3D Debug : trop long)\n");
    return;
  }
  const TaylorOut ref = taylor(false, 0);
  const TaylorOut big = taylor(true, 1e9);
  const TaylorOut fs = taylor(true, 0.4);
  std::printf("    sans rupture : zmax %.3f mm | FS = 1e9 : %.3f mm, %ld liens | FS = 0.4, STRETCH 1.2 : %.3f mm, %ld liens\n",
              ref.Lf * 1e3, big.Lf * 1e3, big.broken, fs.Lf * 1e3, fs.broken);
  expect("FS tres grand : aucun lien rompu", double(big.broken), 0);
  expect("FS tres grand : resultat identique (|dz| en m)", std::abs(big.Lf - ref.Lf), 1e-12);
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_fracture (DIM = %d, %s) ===\n", DIM, kRelease ? "Release" : "Debug");
  testForcedBreak();
  testTension();
  testCompression();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "OK", failures);
  return failures ? 1 : 0;
}
