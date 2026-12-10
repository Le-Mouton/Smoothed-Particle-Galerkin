#pragma once
// Étape 7a : équation d'état de Mie-Grüneisen (forme de LS-DYNA *EOS_GRUNEISEN)
//
//   μ = ρ/ρ0 − 1 (compression si μ > 0), E = énergie interne par unité de
//   volume INITIAL [J/m³].
//   compression : p = ρ0 C² μ [1 + (1 − Γ0/2) μ − (a/2) μ²]
//                     / [1 − (S1 − 1) μ − S2 μ²/(μ+1) − S3 μ³/(μ+1)²]²  + (Γ0 + a μ) E
//   traction    : p = ρ0 C² μ + (Γ0 + a μ) E
//
// Petites déformations : p ≈ ρ0 C² μ, soit un module de compressibilité
// K = ρ0 C² (cuivre : 8960 × 3940² = 139 GPa, contre E/(3(1−2ν)) = 129 GPa).

#include <algorithm>

struct Gruneisen {
  bool enabled = false;
  double rho0 = 0, C0 = 0, S1 = 0, S2 = 0, S3 = 0, gamma0 = 0, a = 0;

  // pression [Pa] (positive en compression)
  double pressure(double mu, double E) const {
    const double rc2 = rho0 * C0 * C0;
    if (mu <= 0.0) return rc2 * mu + (gamma0 + a * mu) * E;
    const double num = rc2 * mu * (1.0 + (1.0 - 0.5 * gamma0) * mu - 0.5 * a * mu * mu);
    const double den = 1.0 - (S1 - 1.0) * mu - S2 * mu * mu / (mu + 1.0) - S3 * mu * mu * mu / ((mu + 1.0) * (mu + 1.0));
    const double d = std::max(den, 1e-3); // garde-fou (compression extrême, hors domaine)
    return num / (d * d) + (gamma0 + a * mu) * E;
  }
};
