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
  BC_PARTIAL = 3,  // vitesse imposée sur CERTAINES composantes (bcMask), libre sur les autres
                   // (appui glissant, fiche 09)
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
  std::vector<double> epspRate;        // vitesse de déformation plastique ε̇p du dernier pas [1/s]
  std::vector<double> T;               // température [K]
  std::vector<double> damage;          // endommagement D, 0 = sain, 1 = rompu       [-]
  // Contact avec les outils rigides (fiche 10) : numéro de l'outil (1, 2, ...)
  // qui a corrigé la particule AU DERNIER PAS (0 : aucun), et le premier outil
  // qui l'a touchée depuis le début (0 : jamais touchée)
  std::vector<int> contact, contactEver;
  std::vector<unsigned> contactMask;   // bit k : touchée au moins une fois par l'outil k+1
  void markContact(int i, int tool) {  // tool = 1, 2, ...
    contact[i] = tool;
    if (!contactEver[i]) contactEver[i] = tool;
    if (tool <= 32) contactMask[i] |= 1u << (tool - 1);
  }
  std::vector<Eigen::Matrix3d> sigma;  // contrainte de Cauchy [Pa]. Toujours 3x3, même
                                       // en 2D (déformations planes : sigma_zz != 0)

  // ---------------------------------------------------------------------------
  // Conditions limites
  // ---------------------------------------------------------------------------
  std::vector<uint8_t> bcType; // voir enum BCType
  std::vector<Vec> bcValue;    // vitesse imposée si bcType == BC_VELOCITY ou BC_PARTIAL [m/s]
  std::vector<uint8_t> bcMask; // BC_PARTIAL : bit d = composante d imposée (les autres libres)

  // Composante d de la particule i imposée (vitesse donnée par bcValue, ou nulle si encastrée) ?
  bool imposed(int i, int d) const {
    return bcType[i] == BC_FIXED || bcType[i] == BC_VELOCITY || (bcType[i] == BC_PARTIAL && ((bcMask[i] >> d) & 1));
  }

  // ---------------------------------------------------------------------------
  // Voisins, au format CSR (Compressed Sparse Row) :
  //   les voisins de i sont nbr[off[i]], nbr[off[i]+1], ..., nbr[off[i+1]-1]
  //   off a donc n+1 cases ; nbr contient tous les voisins à la suite.
  //   La particule i fait partie de sa propre liste (en première position) :
  //   les sommes Σ_J des fonctions de forme incluent J = i.
  // ---------------------------------------------------------------------------
  std::vector<int> off;       // début de la liste de voisins de chaque particule
  std::vector<int> nbr;       // indices des voisins (i compris)
  std::vector<uint8_t> alive; // un par lien (même taille que nbr) : 1 = actif,
                              // 0 = rompu (servira à modéliser la rupture)

  // ---------------------------------------------------------------------------
  // Fonctions de forme RK (étape 1), alignées sur nbr : pour le lien e allant
  // de la particule i à son voisin J = nbr[e] (off[i] <= e < off[i+1]) :
  //   psi[e]  = Psi_J(X_i)        valeur de la fonction de forme de J en X_i [-]
  //   dpsi[e] = grad Psi_J(X_i)   son gradient par rapport à X               [1/m]
  // Calculées une fois en configuration de référence X0 (voir RKShape.hpp).
  // ---------------------------------------------------------------------------
  std::vector<double> psi;
  std::vector<Vec> dpsi;
  std::vector<uint8_t> rkDegenerate; // par particule : 1 si M n'était pas inversible
                                     // (trop peu de voisins) -> repli de Shepard

  // Masse diagonale de SPG (étape 2), "somme des lignes" de la matrice de masse
  // lissée : Aᵀ mRS = Pᵀ (rho0 V0). C'est la masse d'inertie à utiliser dans
  // l'équation du mouvement en déplacement lissé. [kg] (en 2D : kg/m)
  std::vector<double> mRS;

  // ---------------------------------------------------------------------------
  // Étape 5 (lagrangien actualisé) : configuration de référence DU NOYAU.
  //   Xr   : positions au dernier recalcul des fonctions de forme (vide = X0)
  //   supp : rayon de support propre à chaque point d'évaluation K (vide =
  //          rayon uniforme passé à buildNeighbors / computeRK)          [m]
  // buildNeighbors, computeRK et checkRK travaillent sur refPos().
  // ---------------------------------------------------------------------------
  std::vector<Vec> Xr;
  std::vector<double> supp;
  const std::vector<Vec>& refPos() const { return Xr.empty() ? X0 : Xr; }
  double supportOf(int K, double a) const { return supp.empty() ? a : supp[K]; }

  double dx = 0.0; // espacement initial entre particules [m]

  int size() const { return static_cast<int>(x.size()); }
  int numNeighbors(int i) const { return off.empty() ? 0 : off[i + 1] - off[i]; }

  void resize(int n); // alloue n particules, tous les champs à zéro
  void clear();       // vide tout
};

// Contrainte équivalente de von Mises [Pa] : sqrt(3/2 s:s), s = partie déviatorique
double vonMises(const Eigen::Matrix3d& sigma);
