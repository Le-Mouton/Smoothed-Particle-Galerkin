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

// Valeur du noyau pour un écart r = x - X_J [m] et un support a [m]
inline double value(const Vec& r, double a) { return phi(r.norm() / a); }

// Gradient du noyau par rapport à x [1/m] :
//   grad phi = dphi/dz * dz/dx = dphi/dz * (1/a) * r/|r|
// En r = 0 la dérivée de la spline est nulle (dphi/dz(0) = 0) : on renvoie 0,
// ce qui évite aussi la division par |r| = 0.
inline Vec gradient(const Vec& r, double a) {
  const double d = r.norm();
  if (d <= 0.0) return Vec::Zero();
  return (dphi_dz(d / a) / (a * d)) * r;
}

} // namespace kernel
