// =============================================================================
// test_conduction.cpp — conduction de la chaleur (étape 7c, fiche 07c)
// =============================================================================
//   (1) Diffusion 1D dans une barre isolée aux deux bouts (cuivre, κ = 386) :
//       T(x, 0) = T0 + ΔT cos(π x / L)  ->  T(x, t) = T0 + ΔT cos(π x / L) e^{−α π² t / L²},
//       α = κ / (ρ cp). On compare à t = L² / (α π²) (amplitude divisée par e),
//       sur 3 résolutions : erreur max / ΔT et ordre de convergence.
//   (2) Conservation de l'énergie thermique Σ m̂ cp θ̂ (bords isolés : exacte,
//       car Σ_I ∇ψ_I = 0).
//   (3) Pas de temps : Δt_θ = 0.15 min ρ cp l² / (2κ) est stable ; 2.5 fois
//       plus grand ne l'est plus (le critère de Pan est bien un critère).
// =============================================================================
#include "Geometry.hpp"
#include "Material.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {

int failures = 0;

void expect(const char* name, double v, double tol, bool lessThan = true) {
  const bool ok = lessThan ? (v <= tol) : (v >= tol);
  std::printf("    %-60s %11.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

struct DiffResult {
  double err = 0, energyDrift = 0, dtT = 0;
  int n = 0;
  long steps = 0;
  bool blown = false;
};

DiffResult diffusion(double dx, double dtFactor) {
  const double L = 10e-3, T0 = 300.0, dT = 100.0;
  GeometryParams g;
  g.shape = Shape::Box;
  g.Lx = L;
  g.Ly = 4 * dx;
  g.Lz = 4 * dx;
  g.dx = dx;
  Solver s;
  s.mat = cuivreOFHC(); // élastique (plastic = false), κ = 386 W/(m K)
  s.kin = Kinematics::LARGE;
  s.conduction = false; // on appelle thermalStep à la main (la mécanique ne bouge pas)
  generateParticles(g, s.mat.rho0, s.p);
  s.init();
  s.step(1e-15); // prépare la dynamique (noyau, masses, F^r = I)
  auto& d = s.dyn;
  d.kappa = s.mat.kappa;
  for (int i = 0; i < s.p.size(); ++i) s.p.T[i] = T0 + dT * std::cos(M_PI * s.p.X0[i][0] / L);
  const double alpha = s.mat.kappa / (s.mat.rho0 * s.mat.cp);
  const double tEnd = L * L / (alpha * M_PI * M_PI);
  DiffResult r;
  r.n = s.p.size();
  r.dtT = dtFactor * d.thermalStableStep(s.p);
  const double E0 = d.thermalEnergy(s.p);
  double t = 0;
  while (t < tEnd - 1e-15) {
    const double dt = std::min(r.dtT, tEnd - t);
    d.thermalStep(s.p, dt);
    t += dt;
    ++r.steps;
  }
  const double decay = std::exp(-alpha * M_PI * M_PI * t / (L * L));
  for (int i = 0; i < s.p.size(); ++i) {
    const double ex = T0 + dT * std::cos(M_PI * s.p.X0[i][0] / L) * decay;
    if (!std::isfinite(s.p.T[i])) r.blown = true;
    r.err = std::max(r.err, std::abs(s.p.T[i] - ex) / dT);
  }
  r.energyDrift = std::abs(d.thermalEnergy(s.p) - E0) / E0;
  return r;
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_conduction (DIM = %d) ===\n", DIM);
  std::printf("\n(1)-(2) Diffusion 1D, cuivre, barre isolee L = 10 mm, t = L^2/(alpha pi^2)\n");
  const double dxs[3] = {0.5e-3, 0.25e-3, 0.125e-3};
  double errs[3];
  for (int k = 0; k < (DIM == 3 ? 2 : 3); ++k) {
    const DiffResult r = diffusion(dxs[k], 1.0);
    errs[k] = r.err;
    std::printf("    dx = %.3f mm : %d particules, dt_theta = %.2e s, %ld pas, erreur max %.2e, derive energie %.1e\n",
                dxs[k] * 1e3, r.n, r.dtT, r.steps, r.err, r.energyDrift);
    expect("energie thermique conservee (|dE|/E)", r.energyDrift, 1e-12);
  }
  const int nk = DIM == 3 ? 2 : 3;
  expect("erreur max / dT (resolution la plus fine)", errs[nk - 1], 0.01);
  const double order = std::log(errs[nk - 2] / errs[nk - 1]) / std::log(2.0);
  std::printf("    ordre de convergence observe : %.2f\n", order);
  expect("ordre de convergence >= 1", order, 1.0, false);

  std::printf("\n(3) Stabilite du pas thermique (dx = 0.25 mm)\n");
  const DiffResult ok = diffusion(0.25e-3, 1.0);
  const DiffResult bad = diffusion(0.25e-3, 2.5 / 0.15); // S = 2.5 au lieu de 0.15
  std::printf("    S = 0.15 : erreur %.2e | S = 2.5 : erreur %.2e%s\n", ok.err, bad.err, bad.blown ? " (non fini)" : "");
  expect("S = 0.15 : stable (erreur < 1 %)", ok.err, 0.01);
  expect("S = 2.5 : instable (erreur > 1, 1 = oui)", (bad.blown || bad.err > 1.0) ? 1.0 : 0.0, 1.0, false);

  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "OK", failures);
  return failures ? 1 : 0;
}
