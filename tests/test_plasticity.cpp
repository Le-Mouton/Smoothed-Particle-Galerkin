// =============================================================================
// test_plasticity.cpp — plasticité J2 + Johnson-Cook, retour radial (étape 6)
// =============================================================================
//   1. Point matériel : traction isochore (D = ε̇ diag(1, -1/2, -1/2)) jusqu'à
//      ε = 1 à ε̇ = 1000 /s, cuivre OFHC. Courbe q(ε) contre la courbe de
//      Johnson-Cook analytique :
//        (a) isotherme : q = σy(ε̄p, ε̇, T0) avec ε̄p = ε − q/(3G) ;
//        (b) adiabatique : T(ε̄p) intégré à part (RK4 fin) :
//            dT/dε̄p = β σy(ε̄p, ε̇, T) / (ρ cp).
//   2. Newton : nombre d'itérations, convergence quadratique (|g_{k+1}| ≈ C |g_k|²),
//      départ ε̄p = 0 (garde max(ε̄p, 1e-8)), matière fondue (T* ≥ 1 : σy = 0).
//   3. Bilan d'énergie sur une barre de Taylor 2D plastique (MC-SPG, grandes
//      transformations, réglages par défaut) :
//        sans mur (choc symétrique de deux barres, équivalent d'un mur sans
//        frottement) : E_cin + W_int + D_recalcul = E_cin,0 à 2e-3 près, avec
//        E_cin = ½ Σ m̂ |û̇|² (l'énergie que MC-SPG conserve, fiche 06 §5) et
//        D_recalcul l'énergie retirée par les recalculs du noyau (fiche 05 §3) ;
//        avec le mur : il ne doit jamais créer d'énergie (choc mou : il en perd) ;
//        chaleur Σ m̂ cp (T − T0) = β W_plast exactement ;
//        W_plast ≤ W_int (le reste est l'énergie élastique stockée).
// =============================================================================
#include "Geometry.hpp"
#include "Material.hpp"
#include "Plasticity.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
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
  std::printf("    %-58s %11.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

Material copper() {
  Material m = cuivreOFHC();
  m.plastic = true;
  return m;
}

// --- 1. point matériel ------------------------------------------------------
struct PointResult {
  std::vector<double> eps, q, ep, T;
};

// Pilote "point matériel" : exactement la même suite d'opérations que
// updateStressLarge (prédiction hypoélastique + retour radial + échauffement),
// sans rotation (W = 0) et à masse volumique constante (tr D = 0).
PointResult drivePoint(const JohnsonCook& jc, const Material& m, double rate, double epsEnd, int nSteps) {
  const double G = m.shearModulus();
  const double dt = epsEnd / rate / nSteps;
  Eigen::Matrix3d D = Eigen::Matrix3d::Zero();
  D(0, 0) = rate;
  D(1, 1) = D(2, 2) = -0.5 * rate;
  Eigen::Matrix3d sig = Eigen::Matrix3d::Zero();
  double ep = 0, T = jc.Troom;
  PointResult r;
  for (int k = 1; k <= nSteps; ++k) {
    sig += 2 * G * dt * D; // tr D = 0 : pas de terme en λ
    const ReturnResult rr = radialReturn(jc, G, ep, T, dt, sig);
    if (rr.plastic) {
      ep += rr.dep;
      T += jc.beta * rr.sigy * rr.dep / (m.rho0 * jc.cp);
    }
    const Eigen::Matrix3d s = sig - sig.trace() / 3 * Eigen::Matrix3d::Identity();
    r.eps.push_back(rate * dt * k);
    r.q.push_back(std::sqrt(1.5 * (s.array() * s.array()).sum()));
    r.ep.push_back(ep);
    r.T.push_back(T);
  }
  return r;
}

void testMaterialPoint() {
  std::printf("\n(1) Point materiel, traction isochore a 1000 /s jusqu'a eps = 1, cuivre OFHC (JC 1983)\n");
  const Material m = copper();
  const double G = m.shearModulus(), rate = 1000.0;
  for (int adiab = 0; adiab < 2; ++adiab) {
    JohnsonCook jc = johnsonCookOf(m);
    if (!adiab) jc.beta = 0.0; // isotherme : pas d'échauffement
    const PointResult r = drivePoint(jc, m, rate, 1.0, 2000);
    // Référence : ε̄p donné -> T(ε̄p) par RK4 fin (adiabatique), σy JC analytique
    // à la vitesse plastique ε̇p. Après la limite élastique ε̇p = ε̇ − q̇/(3G) ≈ ε̇
    // (q̇/3G est petit : on l'estime par différences finies sur la courbe calculée).
    double errMax = 0, Tref = jc.Troom, epPrev = 0;
    std::printf("    %s :\n      eps     eps_p    q calcule [MPa]  sigma_y JC [MPa]   T [K]   T ref [K]\n",
                adiab ? "adiabatique (beta = 0.9)" : "isotherme");
    for (size_t k = 0; k < r.eps.size(); ++k) {
      // T de référence : RK4 sur dT/dε̄p entre epPrev et ep
      const double ep = r.ep[k];
      const int sub = 4;
      const double h = (ep - epPrev) / sub;
      for (int j = 0; j < sub && h > 0; ++j) {
        const double e0 = epPrev + j * h;
        auto f = [&](double e, double T) { return jc.beta * jc.yield(e, rate, T) / (m.rho0 * jc.cp); };
        const double k1 = f(e0, Tref), k2 = f(e0 + h / 2, Tref + h / 2 * k1), k3 = f(e0 + h / 2, Tref + h / 2 * k2),
                     k4 = f(e0 + h, Tref + h * k3);
        Tref += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
      }
      epPrev = ep;
      if (ep < 0.01) continue; // transitoire élastique-plastique : comparé à part
      const double qdot = (k > 0) ? (r.q[k] - r.q[k - 1]) / (r.eps[k] - r.eps[k - 1]) * rate : 0.0;
      const double epRate = rate - qdot / (3 * G);
      const double sy = jc.yield(ep, epRate, Tref);
      errMax = std::max(errMax, std::abs(r.q[k] - sy) / sy);
      if (k % 400 == 399)
        std::printf("      %.2f    %.4f   %10.2f       %10.2f      %7.1f  %7.1f\n", r.eps[k], ep, r.q[k] / 1e6,
                    sy / 1e6, r.T[k], Tref);
    }
    expect(adiab ? "adiabatique : max |q - sigma_y JC| / sigma_y" : "isotherme : max |q - sigma_y JC| / sigma_y",
           errMax, 2e-3);
    if (adiab) expect("adiabatique : |T - T ref| (K) a eps = 1", std::abs(r.T.back() - Tref), 0.5);
    // limite élastique : q au premier pas plastique ≈ A (1 + C ln ε̇)
    if (!adiab) {
      const double eYield = (jc.A * (1 + jc.C * std::log(rate))) / (3 * G);
      std::printf("      limite elastique : eps_y = sigma_y0 / 3G = %.3e\n", eYield);
    }
  }
}

// --- 2. Newton ---------------------------------------------------------------
void testNewton() {
  std::printf("\n(2) Newton du retour radial (cuivre, T = 298 K et 900 K)\n");
  const Material m = copper();
  const JohnsonCook jc = johnsonCookOf(m);
  const double G = m.shearModulus();
  struct Case {
    const char* name;
    double ep, T, dt, dq; // dq : saut de q d'essai au-dessus de σy [Pa]
  } cases[] = {{"depart eps_p = 0, grand increment", 0.0, 298, 1e-8, 400e6},
               {"eps_p = 0.3, petit increment", 0.3, 298, 1e-8, 5e6},
               {"eps_p = 1, chaud (900 K)", 1.0, 900, 1e-8, 100e6},
               {"eps_p = 0.05, pas lent (dt = 1e-3 s)", 0.05, 298, 1e-3, 50e6}};
  int itMax = 0;
  bool quadratic = true;
  for (const Case& c : cases) {
    const double sy0 = jc.yield(c.ep, 0.0, c.T);
    Eigen::Matrix3d sig = Eigen::Matrix3d::Zero();
    const double q = sy0 + c.dq; // traction isochore : s = q diag(2/3, -1/3, -1/3)
    sig(0, 0) = 2.0 / 3 * q;
    sig(1, 1) = sig(2, 2) = -1.0 / 3 * q;
    double hist[60] = {0};
    const ReturnResult r = radialReturn(jc, G, c.ep, c.T, c.dt, sig, hist, 60);
    std::printf("    %-40s : %d iterations, |g|/sigma_y :", c.name, r.iterations);
    for (int i = 0; i < r.iterations; ++i) std::printf(" %.1e", hist[i]);
    std::printf("\n");
    itMax = std::max(itMax, r.iterations);
    // convergence quadratique : dès que |g| < 1e-2, |g_{k+1}| <= 10 |g_k|^2 (C borné)
    for (int i = 0; i + 1 < r.iterations; ++i)
      if (hist[i] < 1e-2 && hist[i + 1] > 1e-14 && hist[i + 1] > 10.0 * hist[i] * hist[i] * 1e4) quadratic = false;
    // contrôle : la contrainte finale est sur la surface (q = σy)
    const Eigen::Matrix3d s = sig - sig.trace() / 3 * Eigen::Matrix3d::Identity();
    const double qf = std::sqrt(1.5 * (s.array() * s.array()).sum());
    const double syf = jc.yield(c.ep + r.dep, r.dep / c.dt, c.T);
    if (std::abs(qf - syf) / syf > 1e-9) {
      std::printf("      q final %.6e != sigma_y %.6e\n", qf, syf);
      ++failures;
    }
  }
  expect("iterations de Newton max", itMax, 8);
  expect("convergence quadratique (1 = oui)", quadratic ? 1.0 : 0.0, 1.0, false);
  // matière fondue
  {
    Eigen::Matrix3d sig = Eigen::Matrix3d::Zero();
    sig(0, 0) = 100e6;
    const double p = sig.trace() / 3;
    const ReturnResult r = radialReturn(jc, G, 0.5, jc.Tmelt + 10, 1e-8, sig);
    const double dev = (sig - p * Eigen::Matrix3d::Identity()).norm();
    std::printf("    T > Tf : sigma_y = %.1f Pa, |deviateur| = %.1e Pa, pression conservee %.3e Pa\n", r.sigy, dev,
                sig.trace() / 3);
    expect("fusion : deviateur nul (Pa)", dev, 1e-6);
  }
}

// --- 3. Bilan d'énergie ------------------------------------------------------
// mirror = true : choc SYMÉTRIQUE de deux barres (barre de 2 L0, moitiés à
// ±190 m/s), équivalent exact d'un mur rigide sans frottement mais sans
// contrainte de mur : le bilan doit alors être fermé à mieux que 1e-3.
void energyCase(bool mirror, double tEnd, double dx, double wallMu = 0.0, bool eos = false) {
  Solver s;
  GeometryParams g;
  g.shape = Shape::TaylorBar;
  g.R = 3.8e-3;
  g.H = mirror ? 2 * 25.4e-3 : 25.4e-3;
  g.dx = dx;
  s.mat = copper();
  s.mat.eosGruneisen = eos; // étape 7a
  generateParticles(g, s.mat.rho0, s.p);
  s.init();
  for (int i = 0; i < s.p.size(); ++i) {
    s.p.v[i].setZero();
    s.p.v[i][DIM - 1] = (mirror && s.p.X0[i][DIM - 1] < 25.4e-3) ? 190.0 : -190.0;
  }
  s.wallEnabled = !mirror;
  s.wallAxis = DIM - 1;
  s.wallPos = 0.0;
  s.wallMu = wallMu;
  double E0 = 0;
  while (s.time < tEnd && !s.diverged) {
    s.step(s.stableTimeStep());
    if (s.stepCount == 1) E0 = s.dyn.kineticEnergyHat(s.p);
  }
  const auto& d = s.dyn;
  double heat = 0, epMax = 0, Tmax = 0;
  for (int i = 0; i < s.p.size(); ++i) {
    heat += d.mhat[i] * s.mat.cp * (s.p.T[i] - s.mat.Troom);
    epMax = std::max(epMax, s.p.epsp[i]);
    Tmax = std::max(Tmax, s.p.T[i]);
  }
  const double Ek = d.kineticEnergyHat(s.p), Wint = d.internalWork, Wp = d.plasticWork;
  const double Dr = d.resetEnergyLoss;
  const double Df = d.frictionWork;              // étape 7a : dissipation par frottement
  const double Dw = E0 - (Ek + Wint + Dr + Df); // part du mur : ce qui manque au bilan
  std::printf("  %s%s%s, %d particules, %ld pas :\n", mirror ? "choc symetrique (pas de mur)" : "mur rigide",
              wallMu > 0 ? ", frottement mu > 0" : "", eos ? ", EOS Mie-Gruneisen" : "", s.p.size(), s.stepCount);
  if (wallMu > 0) std::printf("    frottement au mur : %.4f E0 (mu = %.2f)\n", Df / E0, wallMu);
  std::printf("    E_cin0 = %.4e J | E_cin = %.4f E0, W_int = %.4f E0 (dont plastique %.4f E0)\n", E0, Ek / E0,
              Wint / E0, Wp / E0);
  std::printf("    pertes numeriques : recalculs du noyau %.4f E0 ; reste (mur, choc mou) %.4f E0\n", Dr / E0, Dw / E0);
  std::printf("    eps_p max = %.3f, T max = %.1f K, Newton : %d iterations max, %.2f en moyenne, |g|/sigma_y max %.1e\n",
              epMax, Tmax, d.newtonItMax, double(d.newtonItSum) / std::max(1L, d.newtonCalls), d.newtonResMax);
  expect("pas de divergence (1 = ok)", s.diverged ? 0.0 : 1.0, 1.0, false);
  if (mirror) expect("sans mur : |E_cin + W_int + D_recalcul - E0| / E0", std::abs(Dw) / E0, 2e-3);
  else {
    // le mur ne doit jamais CRÉER d'énergie (l'ancienne version en créait 16 %)
    expect("mur : E_cin + W_int + D_recalcul <= E0 (perte du mur >= 0, en E0)", Dw / E0, -1e-3, false);
    expect("mur : perte du mur < 15 % E0", Dw / E0, 0.15);
  }
  expect("|chaleur - beta W_plast| / (beta W_plast)", std::abs(heat - s.mat.beta * Wp) / (s.mat.beta * Wp), 1e-10);
  if (wallMu > 0) expect("frottement : dissipation > 0 (en E0)", Df / E0, 1e-3, false);
  // Sans EOS, W_int = W_plast + énergie élastique (>= 0). Avec Mie-Grüneisen,
  // la pression "thermique" Γ0 E rend une petite partie de la chaleur en
  // travail mécanique (dilatation) : W_int peut passer un peu sous W_plast.
  if (!eos) expect("W_plast / W_int (doit etre <= 1)", Wp / Wint, 1.0);
  else expect("EOS : W_plast / W_int (<= 1.02)", Wp / Wint, 1.02);
  expect("residu de Newton max |g|/sigma_y", d.newtonResMax, 1e-10);
}

void testEnergy() {
  const double tEnd = kRelease ? 40e-6 : 10e-6;
  const double dx = kRelease ? 0.25e-3 : 0.5e-3;
  std::printf("\n(3) Bilan d'energie, barre de Taylor %dD plastique (190 m/s, MC-SPG, %.0f us)\n", DIM, tEnd * 1e6);
  if (DIM == 3 && !kRelease) {
    std::printf("  (3D Debug : trop long, voir la version Release)\n");
    return;
  }
  energyCase(true, tEnd, DIM == 3 ? 0.5e-3 : dx);
  energyCase(false, tEnd, DIM == 3 ? 0.5e-3 : dx);
  // Étape 7a : l'EOS ne doit pas casser le bilan (choc symétrique), le
  // frottement ne doit que dissiper (mur, mu = 0.2)
  energyCase(true, tEnd, DIM == 3 ? 0.5e-3 : dx, 0.0, true);
  energyCase(false, tEnd, DIM == 3 ? 0.5e-3 : dx, 0.2, true);
}

// (4) Étape 7a : équation d'état de Mie-Grüneisen (Eos.hpp)
void testEos() {
  std::printf("\n(4) EOS de Mie-Gruneisen (cuivre)\n");
  const Material m = copper();
  Gruneisen e;
  e.enabled = true;
  e.rho0 = m.rho0;
  e.C0 = m.eosC0;
  e.S1 = m.eosS1;
  e.gamma0 = m.eosGamma0;
  e.a = m.eosA;
  const double K = m.rho0 * m.eosC0 * m.eosC0;
  // petites déformations : p = K μ (compression et traction)
  expect("p(mu = 1e-6) / (rho0 C^2 mu) - 1", std::abs(e.pressure(1e-6, 0) / (K * 1e-6) - 1), 1e-5);
  expect("p(mu = -1e-6) / (rho0 C^2 mu) - 1", std::abs(e.pressure(-1e-6, 0) / (K * -1e-6) - 1), 1e-12);
  // terme thermique : ∂p/∂E = Γ0 à μ = 0
  expect("dp/dE a mu = 0 : |.. - Gamma0|", std::abs(e.pressure(0, 1e6) / 1e6 - m.eosGamma0), 1e-12);
  // l'Hugoniot raidit en compression : p(0.1) > K 0.1
  expect("p(mu = 0.1) > rho0 C^2 0.1 (1 = oui)", e.pressure(0.1, 0) > K * 0.1 ? 1.0 : 0.0, 1.0, false);
  std::printf("    K = rho0 C^2 = %.1f GPa ; p(0.1) = %.2f GPa (lineaire : %.2f GPa)\n", K / 1e9,
              e.pressure(0.1, 0) / 1e9, K * 0.1 / 1e9);
}

} // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  std::printf("=== test_plasticity (DIM = %d, %s) ===\n", DIM, kRelease ? "Release" : "Debug");
  testMaterialPoint();
  testNewton();
  testEnergy();
  testEos();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
