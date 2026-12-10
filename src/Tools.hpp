#pragma once
// =============================================================================
//  Tools.hpp — outils rigides analytiques et contact (fiche docs/etapes/10_outils_rigides_contact.md)
//
//  Un OUTIL est une surface rigide SÉPARÉE de la pièce (ce ne sont pas des
//  particules) : plan, sphère, cylindre (rouleau), poinçon plat à bord arrondi,
//  cône, matrice annulaire. Sa géométrie est décrite par une DISTANCE SIGNÉE
//  φ(x) [m] : φ > 0 hors de l'outil (là où la matière peut être), φ < 0 dedans,
//  et sa normale sortante n = ∇φ / |∇φ| [-].
//
//  Repère de l'outil : position c [m] et axe unitaire e [-]. Pour le poinçon,
//  le cône et la matrice, e est le SENS D'AVANCE (de l'outil vers la matière) ;
//  pour le plan, e est sa normale côté matière ; pour le cylindre (rouleau),
//  e est l'axe de rotation (ignoré en 2D : le rouleau est un disque).
//  Toutes les formes sont de révolution autour de e : une rotation propre
//  ω autour de e (rouleau, foret) ne change pas la forme, seulement la vitesse
//  de la surface v_outil(x) = V + ω e × (x − c)  (en 2D : ω e_z × (x − c)).
// =============================================================================
#include "Config.hpp"
#include "Regions.hpp"

#include <string>

enum class ToolShape { Plane, Sphere, Cylinder, FlatPunch, Cone, Die, Edge, Cutter };

struct Tool {
  std::string name = "outil";
  ToolShape shape = ToolShape::Plane;
  // --- géométrie (fichier de cas) ---
  Vec pos0 = Vec::Zero();          // position initiale c0 [m] (voir formeNom ci-dessous)
  Vec axis = Vec::UnitX();         // axe / normale e [-] (normalisé à la construction)
  double radius = 1e-3;            // rayon R [m] (sphère, cylindre, poinçon)
  double edgeRadius = 0.0;         // rayon de bord r_b [m] (poinçon, matrice, cylindre fini)
  double length = 0.0;             // longueur L [m] (0 : automatique)
  double innerRadius = 1e-3;       // matrice : rayon du trou R_i [m]
  double outerRadius = 0.0;        // matrice : rayon extérieur R_e [m] (0 : très grand)
  double halfAngle = 30.0;         // cône : demi-angle au sommet [degrés]
  // --- outils coupants (fiche 11) : arête de coupe et fraise ---
  double rakeAngle = 10.0;         // angle de coupe γ [degrés] (face de coupe / normale à la vitesse de coupe)
  double clearanceAngle = 7.0;     // angle de dépouille α [degrés] (face de dépouille / surface usinée)
  double clearanceLength = 0.0;    // longueur de la face de dépouille [m] (0 : = longueur, fraise : 0.3 longueur)
  Vec chipSide = Vec::Zero();      // arête : côté du copeau (de la surface usinée vers le copeau) [-] (0 : axe long)
  int teeth = 2;                   // fraise : nombre de dents
  double height = 0.0;             // fraise 3D : longueur utile le long de l'axe, depuis la face de bout c
                                   //   vers l'arrière (−e) [m] (0 : 2 R) ; ignorée en 2D
  bool preHole = false;            // pré-trou : retirer à la génération les particules qui sont dans l'outil
  double angle0 = 0.0;             // arête, fraise : rotation propre au départ [degrés]
  // --- mouvement ---
  Vec vel = Vec::Zero();           // vitesse de translation V0 [m/s] (× f(t))
  bool dispMode = false;           // déplacement imposé : u(t) = disp × f(t)
  Vec disp = Vec::Zero();          // [m]
  std::string func;                // fonction du temps ("" : 1)
  double omega = 0.0;              // vitesse de rotation propre ω0 [rad/s] autour de e (× f_rot(t))
  std::string funcRot;             // fonction de la rotation ("" : 1)
  double mu = 0.0;                 // frottement de Coulomb [-]
  double depth = 0.0;              // n'agit pas sur une particule à plus de depth DANS l'outil [m] (0 : partout)

  // --- état pendant le calcul (pas dans le fichier) ---
  TimeFunction f, fRot;            // fonctions résolues (buildSolver)
  Vec pos = Vec::Zero();           // position actuelle c [m]
  double angle = 0.0;              // rotation propre cumulée [rad] (affichage)
  Vec V = Vec::Zero();             // vitesse de translation de ce pas [m/s]
  double W = 0.0;                  // vitesse de rotation de ce pas [rad/s]
  double h = 1e-7;                 // pas des différences finies de ∇φ [m]
  Vec impulse = Vec::Zero();       // impulsion cumulée donnée À LA MATIÈRE Σ m̂ Δû̇ [N s]
  Eigen::Vector3d angImpulse = Eigen::Vector3d::Zero(); // moment de cette impulsion autour de c [N m s]
  double work = 0.0;               // travail cumulé de l'outil sur la matière [J]
  double loss = 0.0;               // énergie dissipée par frottement [J]
  Vec force = Vec::Zero();         // force sur la matière au dernier pas [N] (2D : N/m)
  int contacts = 0;                // particules en contact au dernier pas
  int fixes = 0;                   // positions replacées sur la surface au dernier pas
  double maxPenetration = 0.0;     // plus grande pénétration −φ avant correction [m]

  void reset();                    // état initial (pos = pos0, impulsions nulles...)
  double sdf(const Vec& x) const;  // distance signée φ(x) [m] (configuration actuelle)
  Vec normal(const Vec& x) const;  // n = ∇φ/|∇φ| [-]
  Vec surfaceVelocity(const Vec& x) const; // vitesse du point de l'outil en x [m/s]
  // avance [m] : selon e ; fraise : distance parcourue (en 3D, e est l'axe de rotation)
  double course() const { return shape == ToolShape::Cutter ? (pos - pos0).norm() : (pos - pos0).dot(axis); }
  double cutterHeight() const { return height > 0 ? height : 2.0 * radius; } // fraise 3D [m]
  bool rotatesShape() const { return shape == ToolShape::Edge || shape == ToolShape::Cutter; } // forme non de révolution
  double reach() const;            // distance max de la surface utile au centre c [m] (vitesse de rotation × reach)
  // effort axial sur la matière F·e [N] et couple autour de e [N m] pour une impulsion donnée
};

const char* toolShapeName(ToolShape s);
Vec edgeChipDir(const Tool& T); // arête : direction t du copeau (unitaire, ⊥ axe)
void planeFrame(const Vec& e, Vec& p1, Vec& p2); // 3D : (p1, p2, e) orthonormé direct ; 2D : zéros
