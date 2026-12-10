#pragma once
// =============================================================================
//  Kernel.hpp — fonction noyau (ou "fenêtre") phi
//
//  Le noyau dit "à quel point la particule J influence le point x" :
//    - phi est maximal quand x est sur la particule (x = X_J),
//    - il décroît avec la distance,
//    - il devient exactement nul au-delà du rayon de support a = d * dx.
//  On utilise la B-spline cubique, de variable sans dimension z = |x - X_J| / a :
//
//      phi(z) = 2/3 - 4 z² + 4 z³              si 0   <= z <= 1/2
//             = 4/3 - 4 z + 4 z² - 4/3 z³       si 1/2 <  z <= 1     (= 4/3 (1-z)³)
//             = 0                               si z > 1
//
//  Elle est C² (continue, ainsi que ses dérivées première et seconde) : les
//  forces calculées plus tard varieront donc sans à-coups quand une particule
//  entre ou sort du support d'une autre.
//
//  Remarque : la constante de normalisation habituelle du noyau (pour que son
//  intégrale vaille 1) est inutile ici, car la correction RK (RKShape.cpp)
//  renormalise de toute façon les poids.
// =============================================================================
#include "Config.hpp"

#include <cmath>

namespace kernel {

// phi(z), sans dimension
inline double phi(double z) {
  if (z < 0.0) z = -z;
  if (z <= 0.5) return 2.0 / 3.0 - 4.0 * z * z + 4.0 * z * z * z;
  if (z <= 1.0) {
    const double t = 1.0 - z;
    return 4.0 / 3.0 * t * t * t;
  }
  return 0.0;
}

// dphi/dz, sans dimension
inline double dphi_dz(double z) {
  if (z <= 0.5) return -8.0 * z + 12.0 * z * z;
  if (z <= 1.0) {
    const double t = 1.0 - z;
    return -4.0 * t * t; // = -4 + 8z - 4z²
  }
  return 0.0;
}

// -----------------------------------------------------------------------------
// Forme du support (étape 4, option) :
//   false (défaut) : support SPHÉRIQUE (disque en 2D), phi(|r| / a)
//   true           : support en BOÎTE (« cuboidal », comme Pan et al. 2019 et
//                    LS-DYNA), produit de splines 1D : phi(|r_x|/a) phi(|r_y|/a) (phi(|r_z|/a))
// Le support en boîte de demi-côté a contient plus de voisins que la sphère de
// rayon a (les coins). Réglage global : à choisir AVANT buildNeighbors/computeRK.
// -----------------------------------------------------------------------------
inline bool& boxSupport() {
  static bool box = false;
  return box;
}

// Support ANISOTROPE (fiche 06 bis §4, option) : le support selon l'axe c vaut
// a × axisScale()[c]. Sert pour une grille d'espacements différents selon les
// axes (Pan 2019 : 0.26 mm dans la section, 0.42 mm selon l'axe de la barre) :
// a = d dx_section et axisScale = (1, 1, dz/dx). Défaut : (1, 1, 1).
inline Vec& axisScale() {
  static Vec s = Vec::Ones();
  return s;
}
inline double maxAxisScale() { return axisScale().maxCoeff(); }

// r est-il dans le support de rayon (demi-côté) a ?
inline bool inSupport(const Vec& r, double a) {
  const Vec q = r.cwiseQuotient(axisScale()); // écart ramené au support isotrope
  return boxSupport() ? (q.cwiseAbs().maxCoeff() <= a) : (q.squaredNorm() <= a * a);
}

// Valeur du noyau pour un écart r = x - X_J [m] et un support a [m]
inline double value(const Vec& r0, double a) {
  const Vec r = r0.cwiseQuotient(axisScale());
  if (!boxSupport()) return phi(r.norm() / a);
  double v = 1.0;
  for (int c = 0; c < DIM; ++c) v *= phi(r[c] / a);
  return v;
}

// Gradient du noyau par rapport à x [1/m] :
//   sphère : grad phi = dphi/dz * dz/dx = dphi/dz * (1/a) * r/|r|
//   boîte  : d/dx_c [Π phi(r_k/a)] = dphi/dz(|r_c|/a) sign(r_c)/a * Π_{k≠c} phi(r_k/a)
// En r = 0 la dérivée de la spline est nulle (dphi/dz(0) = 0) : on renvoie 0,
// ce qui évite aussi la division par |r| = 0.
inline Vec gradient(const Vec& r0, double a) {
  // anisotrope : φ(r/s) -> ∂/∂r_c = (1/s_c) ∂φ/∂q_c
  const Vec& sc = axisScale();
  const Vec r = r0.cwiseQuotient(sc);
  if (boxSupport()) {
    Vec g;
    for (int c = 0; c < DIM; ++c) {
      const double z = std::abs(r[c]) / a;
      double gc = (r[c] >= 0 ? 1.0 : -1.0) * dphi_dz(z) / a;
      for (int k = 0; k < DIM; ++k)
        if (k != c) gc *= phi(r[k] / a);
      g[c] = gc / sc[c];
    }
    return g;
  }
  const double d = r.norm();
  if (d <= 0.0) return Vec::Zero();
  return ((dphi_dz(d / a) / (a * d)) * r).cwiseQuotient(sc);
}

} // namespace kernel
