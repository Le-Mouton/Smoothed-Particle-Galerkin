#include "Plasticity.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

JohnsonCook johnsonCookOf(const Material& mat) {
  JohnsonCook jc;
  jc.enabled = mat.plastic;
  jc.A = mat.A; jc.B = mat.B; jc.n = mat.n; jc.C = mat.C; jc.epdot0 = mat.epdot0; jc.m = mat.m;
  jc.Troom = mat.Troom; jc.Tmelt = mat.Tmelt; jc.cp = mat.cp; jc.beta = mat.beta;
  return jc;
}

double JohnsonCook::Tstar(double T) const { return std::clamp((T - Troom) / (Tmelt - Troom), 0.0, 1.0); }

double JohnsonCook::yield(double ep, double epdot, double T, double* dEp, double* dRate) const {
  const double ts = Tstar(T);
  const double thermal = (ts >= 1.0) ? 0.0 : 1.0 - std::pow(ts, m); // σy = 0 à la fusion
  const double e = std::max(ep, 0.0);
  const double hard = A + B * std::pow(e, n);
  const double r = epdot / epdot0;
  const double rate = 1.0 + C * std::log(std::max(r, 1.0));
  if (dEp) {
    // ∂σy/∂ε̄p = n B ε̄p^(n-1) ... : infini en ε̄p = 0 si n < 1 -> garde max(ε̄p, 1e-8),
    // utilisée SEULEMENT en ε̄p = 0 exactement (départ de Newton) : pendant les
    // itérations ε̄p + Δ > 0 et la dérivée doit être exacte, sinon Newton ne
    // converge plus quand ε̄p + Δ < 1e-8 (premier pas plastique, Δ ~ 4e-9).
    const double eg = (e > 0.0) ? e : 1e-8;
    *dEp = n * B * std::pow(eg, n - 1.0) * rate * thermal;
  }
  if (dRate) *dRate = (r > 1.0) ? hard * C / std::max(epdot, 1e-300) * thermal : 0.0;
  return hard * rate * thermal;
}

ReturnResult radialReturn(const JohnsonCook& jc, double G, double ep, double T, double dt,
                          Eigen::Matrix3d& sigma, double* hist, int histSize, double fixedRate) {
  ReturnResult R;
  const double p = sigma.trace() / 3.0;
  const Eigen::Matrix3d s = sigma - p * Eigen::Matrix3d::Identity(); // déviateur d'essai
  const double q = std::sqrt(1.5 * (s.array() * s.array()).sum());   // von Mises d'essai
  // Seuil avec la vitesse plastique nulle (pas d'effet de vitesse en élasticité)
  // (vitesse imposée : le seuil est celui de cette vitesse, surface "visqueuse")
  const double sy0 = jc.yield(ep, fixedRate >= 0 ? fixedRate : 0.0, T);
  R.sigy = sy0;
  const double f = q - sy0;
  if (f <= 0.0) return R; // élastique : rien à corriger
  R.plastic = true;
  if (sy0 <= 0.0) { // matière fondue : plus de résistance au cisaillement
    R.dep = q / (3.0 * G);
    R.sigy = 0.0;
    sigma = p * Eigen::Matrix3d::Identity();
    return R;
  }

  // Newton sur Δ, sauvegardé par un encadrement [lo, hi] : g(0) = f > 0 et
  // g(q/3G) = −σy < 0, donc la racine est dans [0, q/(3G)].
  double lo = 0.0, hi = q / (3.0 * G);
  double H = 0.0;
  jc.yield(ep, fixedRate >= 0 ? fixedRate : 0.0, T, &H);
  double d = std::clamp(f / (3.0 * G + H), lo, hi);
  const double tol = 1e-10 * sy0;
  // Newton sur x = ln Δ plutôt que sur Δ : le terme de vitesse C ln(Δ/(Δt ε̇0))
  // devient LINÉAIRE en x. Sur Δ, il est très courbé près de Δ = Δt ε̇0 (pente
  // −C σy/Δ énorme) et Newton y progressait par petits pas (16 itérations, voire
  // 60 sans converger dans la barre de Taylor). Même dérivée, à un facteur près :
  //   dg/dx = Δ g'(Δ),  x_{k+1} = x_k − g / (Δ g')  ⇔  Δ_{k+1} = Δ_k exp(−g / (Δ g')).
  for (int it = 1; it <= 60; ++it) {
    double dEp = 0, dRate = 0;
    const double sy = jc.yield(ep + d, fixedRate >= 0 ? fixedRate : d / dt, T, &dEp, &dRate);
    if (fixedRate >= 0) dRate = 0.0; // la vitesse ne dépend plus de Δ
    const double g = q - 3.0 * G * d - sy;
    R.iterations = it;
    R.residual = std::abs(g) / sy0;
    if (hist && it <= histSize) hist[it - 1] = std::abs(g) / sy0;
    R.sigy = sy;
    if (std::abs(g) < tol) break;
    if (g > 0) lo = d; else hi = d;
    const double gp = -3.0 * G - dEp - dRate / dt; // g'(Δ) < 0
    double dn = d * std::exp(std::clamp(-g / (d * gp), -50.0, 50.0));
    if (!(dn > lo && dn < hi)) dn = (lo > 0) ? std::sqrt(lo * hi) : 0.5 * hi; // hors encadrement : bissection
    d = dn;
  }
  R.dep = d;
  sigma = p * Eigen::Matrix3d::Identity() + (1.0 - 3.0 * G * d / q) * s;
  return R;
}
