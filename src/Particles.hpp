#pragma once
// =============================================================================
//  Particles.hpp — stockage des particules
//
//  On utilise une "structure de tableaux" (SoA) : un std::vector par champ,
//  indexé par le numéro de particule i (0 .. n-1).
//  Ex : p.x[i] est la position de la particule i, p.m[i] sa masse.
//  C'est plus efficace (cache, parallélisation) qu'un vector<Particule>.
// =============================================================================
#include "Config.hpp"

#include <cstdint>
#include <vector>

// Type de condition limite d'une particule
enum BCType : uint8_t {
  BC_FREE = 0,     // libre : soumise aux forces
  BC_FIXED = 1,    // encastrée : vitesse nulle
  BC_VELOCITY = 2, // vitesse imposée (valeur dans bcValue)
};

struct ParticleSet {
  // ---------------------------------------------------------------------------
  // Cinématique
  // ---------------------------------------------------------------------------
  std::vector<Vec> X0; // position initiale (configuration de référence)  [m]
  std::vector<Vec> x;  // position actuelle (configuration déformée)       [m]
  std::vector<Vec> v;  // vitesse                                         [m/s]
  std::vector<Vec> a;  // accélération                                    [m/s²]

  // ---------------------------------------------------------------------------
  // Propriétés de masse
  // ---------------------------------------------------------------------------
  std::vector<double> m;   // masse                [kg]   (en 2D : kg par mètre d'épaisseur)
  std::vector<double> V0;  // volume initial       [m³]   (en 2D : aire [m²], épaisseur unitaire)
  std::vector<double> rho; // masse volumique actuelle [kg/m³]

  // ---------------------------------------------------------------------------
  // Variables internes du matériau
  // ---------------------------------------------------------------------------
  std::vector<double> epsp;            // déformation plastique équivalente cumulée [-]
  std::vector<double> damage;          // endommagement D, 0 = sain, 1 = rompu       [-]
  std::vector<Eigen::Matrix3d> sigma;  // contrainte de Cauchy [Pa]. Toujours 3x3, même
                                       // en 2D (déformations planes : sigma_zz != 0)

  // ---------------------------------------------------------------------------
  // Conditions limites
  // ---------------------------------------------------------------------------
  std::vector<uint8_t> bcType; // voir enum BCType
  std::vector<Vec> bcValue;    // vitesse imposée si bcType == BC_VELOCITY [m/s]

  // ---------------------------------------------------------------------------
  // Voisins, au format CSR (Compressed Sparse Row) :
  //   les voisins de i sont nbr[off[i]], nbr[off[i]+1], ..., nbr[off[i+1]-1]
  //   off a donc n+1 cases ; nbr contient tous les voisins à la suite.
  // ---------------------------------------------------------------------------
  std::vector<int> off;       // début de la liste de voisins de chaque particule
  std::vector<int> nbr;       // indices des voisins
  std::vector<uint8_t> alive; // un par lien (même taille que nbr) : 1 = actif,
                              // 0 = rompu (servira à modéliser la rupture)

  double dx = 0.0; // espacement initial entre particules [m]

  int size() const { return static_cast<int>(x.size()); }
  int numNeighbors(int i) const { return off.empty() ? 0 : off[i + 1] - off[i]; }

  void resize(int n); // alloue n particules, tous les champs à zéro
  void clear();       // vide tout
};

// Contrainte équivalente de von Mises [Pa] : sqrt(3/2 s:s), s = partie déviatorique
double vonMises(const Eigen::Matrix3d& sigma);
