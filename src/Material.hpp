#pragma once
// =============================================================================
//  Material.hpp — matériau élasto-plastique de Johnson-Cook
//
//  Limite d'élasticité (contrainte d'écoulement) de Johnson-Cook :
//
//     sigma_y = (A + B * ep^n) * (1 + C * ln(epdot / epdot0)) * (1 - T*^m)
//
//     ep     : déformation plastique équivalente [-]
//     epdot  : vitesse de déformation plastique  [1/s]
//     T*     = (T - Troom) / (Tmelt - Troom)  température homologue [-]
//
//  Référence générale : G.R. Johnson, W.H. Cook, "A constitutive model and data
//  for metals subjected to large strains, high strain rates and high
//  temperatures", 7th Int. Symp. on Ballistics, La Haye, 1983, p. 541-547.
// =============================================================================
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

struct Material {
  std::string name = "materiau";

  // --- Élasticité ---
  double rho0 = 7800.0; // masse volumique initiale [kg/m³]
  double E = 210e9;     // module d'Young [Pa]
  double nu = 0.3;      // coefficient de Poisson [-]

  // --- Johnson-Cook ---
  double A = 0.0;       // limite d'élasticité initiale [Pa]
  double B = 0.0;       // module d'écrouissage [Pa]
  double n = 1.0;       // exposant d'écrouissage [-]
  double C = 0.0;       // sensibilité à la vitesse [-]
  double m = 1.0;       // exposant d'adoucissement thermique [-]
  double epdot0 = 1.0;  // vitesse de déformation de référence [1/s]
  double Troom = 293.0; // température ambiante [K]
  double Tmelt = 1356.0;// température de fusion [K]

  // --- Plasticité (étape 6) ---
  bool plastic = false; // false : élastique pur (A, B... ignorés)
  double cp = 450.0;    // chaleur massique [J/(kg K)]
  double beta = 0.9;    // Taylor-Quinney : part du travail plastique changée en chaleur [-]
  double kappa = 0.0;   // conductivité thermique [W/(m K)] (étape 7c ; 0 = adiabatique)

  // --- Équation d'état de Mie-Grüneisen (étape 7a, forme de LS-DYNA *EOS_GRUNEISEN) ---
  // Si eosGruneisen : la pression vient de l'EOS, le déviateur reste hypoélastique.
  bool eosGruneisen = false;
  double eosC0 = 0.0;     // vitesse du son "bulk" C (Us = C + S1 Up)  [m/s]
  double eosS1 = 0.0;     // pente de l'Hugoniot S1 [-]
  double eosS2 = 0.0, eosS3 = 0.0; // termes d'ordre supérieur (0 ici)   [-]
  double eosGamma0 = 0.0; // coefficient de Grüneisen Γ0 [-]
  double eosA = 0.0;      // correction de volume a (Γ = Γ0 + a μ) [-]

  // Grandeurs élastiques dérivées
  double shearModulus() const { return E / (2.0 * (1.0 + nu)); }            // G [Pa]
  double bulkModulus() const { return E / (3.0 * (1.0 - 2.0 * nu)); }       // K [Pa]
  // Vitesse des ondes de compression (milieu infini) [m/s] : sert au pas de temps
  double waveSpeed() const {
    const double M = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu)); // module oedométrique
    return std::sqrt(M / rho0);
  }

  // Contrainte d'écoulement de Johnson-Cook [Pa]
  double yield(double ep, double epdot, double T) const {
    const double hardening = A + B * std::pow(std::max(ep, 0.0), n);
    const double rate = 1.0 + C * std::log(std::max(epdot / epdot0, 1.0)); // pas d'effet sous epdot0
    const double Tstar = std::clamp((T - Troom) / (Tmelt - Troom), 0.0, 1.0);
    const double thermal = 1.0 - std::pow(Tstar, m);
    return hardening * rate * thermal;
  }
};

// -----------------------------------------------------------------------------
// Préréglages
// -----------------------------------------------------------------------------
inline Material aluminium6061T6() {
  Material mat;
  mat.name = "Aluminium 6061-T6";
  mat.rho0 = 2700.0; mat.E = 69e9; mat.nu = 0.33;
  // Paramètres JC très utilisés pour l'Al 6061-T6, généralement attribués à
  // D.R. Lesuer, G.J. Kay, M.M. LeBlanc, "Modeling large-strain, high-rate
  // deformation in metals", LLNL, UCRL-JC-134118 (1999).
  // -> à vérifier dans la source avant usage quantitatif.
  mat.A = 324e6; mat.B = 114e6; mat.n = 0.42; mat.C = 0.002; mat.m = 1.34;
  mat.Troom = 293.0; mat.Tmelt = 925.0; mat.cp = 896.0;
  return mat;
}

inline Material cuivreOFHC() {
  Material mat;
  mat.name = "Cuivre OFHC";
  mat.rho0 = 8960.0; mat.E = 124e9; mat.nu = 0.34;
  // Paramètres JC : Johnson & Cook (1983), tableau 1, cuivre OFHC.
  mat.A = 90e6; mat.B = 292e6; mat.n = 0.31; mat.C = 0.025; mat.m = 1.09;
  mat.Troom = 298.0; mat.Tmelt = 1356.0; mat.cp = 383.0; // ε̇0 = 1 /s (défaut)
  // Mie-Grüneisen (désactivée par défaut, fiche 07a) : C, S1, a d'après la doc
  // Altair Radioss (exemple cuivre : C = 0.394 cm/µs, S1 = 1.489, a = 0.47) ;
  // Γ0 = 2.02 (valeur "Steinberg" courante, NON VÉRIFIÉE : Altair donne 1.97,
  // Banerjee 2005 tab. 1 donne 1.99 sous 700 K, avec C0 = 3933 m/s, S = 1.5).
  // Conductivité : 386 W/(m K), valeur à 500 K prise par Banerjee (2005,
  // arXiv cond-mat/0512466 §2.1) ; ~401 W/(m K) à 300 K (valeur de manuel).
  mat.kappa = 386.0;
  mat.eosC0 = 3940.0; mat.eosS1 = 1.489; mat.eosGamma0 = 2.02; mat.eosA = 0.47;
  return mat;
}

// Matériau "numérique" du test d'onde élastique (Wu et al. 2020, §4.1) :
// E = 100 Pa, ν = 0, ρ = 100 kg/m³ -> c = 1 m/s. Seule l'élasticité sert.
inline Material ondeElastique() {
  Material mat;
  mat.name = "Onde elastique (E=100, nu=0, rho=100)";
  mat.rho0 = 100.0; mat.E = 100.0; mat.nu = 0.0;
  return mat;
}

inline std::vector<Material> materialPresets() { return {aluminium6061T6(), cuivreOFHC(), ondeElastique()}; }
