#pragma once
// =============================================================================
//  Plasticity.hpp — plasticité J2 (von Mises) + Johnson-Cook, retour radial
//  (étape 6)
//
//  Limite d'écoulement de Johnson-Cook (Johnson & Cook 1983) :
//     σy(ε̄p, ε̇p, T) = (A + B ε̄p^n) (1 + C ln ε̇*) (1 − T*^m)
//       ε̇* = max(ε̇p / ε̇0, 1)               (pas d'effet de vitesse sous ε̇0)
//       T* = (T − Tamb) / (Tf − Tamb)        (température homologue, 0..1)
//  Critère de von Mises :  f = q − σy ,  q = √(3/2 s:s)   (s : déviateur de σ)
//
//  Retour radial (Wilkins 1964 ; Simo & Hughes 1998, §3.3) : à partir de la
//  prédiction élastique s_tr (contrainte "d'essai"), si f_tr > 0 on cherche
//  l'incrément Δε̄p ≥ 0 tel que
//     g(Δ) = q_tr − 3 G Δ − σy(ε̄p + Δ, Δ / Δt, T) = 0
//  (la contrainte revient sur la surface d'écoulement en suivant la normale,
//  qui est radiale dans le plan déviatorique pour J2), par Newton :
//     g'(Δ) = −3G − ∂σy/∂ε̄p − (1/Δt) ∂σy/∂ε̇p ,  départ Δ0 = f_tr / (3G + H)
//  (itéré sur ln Δ, où le terme de vitesse est linéaire ; arrêt |g| < 1e-10 σy)
//  puis s = (1 − 3 G Δ / q_tr) s_tr ; la pression ne change pas.
//  Échauffement adiabatique (pas de conduction : étape 7) :
//     ΔT = β σy Δε̄p / (ρ c_p)        (β ≈ 0.9 : coefficient de Taylor-Quinney)
// =============================================================================
#include "Material.hpp"

#include <Eigen/Dense>

struct JohnsonCook {
  bool enabled = false;
  double A = 90e6, B = 292e6, n = 0.31; // écrouissage [Pa], [Pa], [-]
  double C = 0.025, epdot0 = 1.0;       // sensibilité à la vitesse [-], [1/s]
  double m = 1.09;                      // adoucissement thermique [-]
  double Troom = 298.0, Tmelt = 1356.0; // [K]
  double cp = 383.0;                    // chaleur massique [J/(kg K)]
  double beta = 0.9;                    // fraction du travail plastique convertie en chaleur [-]

  double Tstar(double T) const;
  // σy et ses dérivées partielles par rapport à ε̄p et ε̇p
  double yield(double ep, double epdot, double T, double* dEp = nullptr, double* dRate = nullptr) const;
};

// Paramètres de Johnson-Cook pris dans un Material (enabled = mat.plastic)
JohnsonCook johnsonCookOf(const Material& mat);

// Résultat d'un retour radial en un point
struct ReturnResult {
  bool plastic = false;
  double dep = 0;     // Δε̄p [-]
  double sigy = 0;    // σy final [Pa]
  int iterations = 0; // itérations de Newton
  double residual = 0; // |g| final / σy
};

// Corrige sigma (3x3, en place) : prédiction élastique déjà faite.
// G : module de cisaillement [Pa] ; ep : ε̄p avant le pas ; T : température [K] ;
// dt : pas de temps [s]. hist (facultatif) reçoit |g| à chaque itération.
// fixedRate >= 0 : vitesse de déformation imposée dans le terme de vitesse de JC
// (vitesse TOTALE équivalente, fiche 06 bis §2) ; sinon (défaut) ε̇p = Δ/Δt.
ReturnResult radialReturn(const JohnsonCook& jc, double G, double ep, double T, double dt,
                          Eigen::Matrix3d& sigma, double* hist = nullptr, int histSize = 0,
                          double fixedRate = -1.0);
