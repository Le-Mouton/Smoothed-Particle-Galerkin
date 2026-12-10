#pragma once
// =============================================================================
//  CaseParams.hpp — TOUT ce qui définit un calcul, en un seul endroit
//  (remise en ordre du logiciel, étape A ; docs/architecture_proposition.md)
//
//  Un "cas" = géométrie + matériau + méthode numérique + physique activée +
//  conditions limites/contact + durée + sorties. Chaque champ a une valeur par
//  défaut : un CaseParams construit par défaut est un calcul "neutre"
//  (élastique, sans mur, sans rupture, sans conduction…). Un cas particulier
//  part TOUJOURS de ces défauts et ne change que ce qui le concerne
//  (voir Cases.hpp) : charger un cas ne peut donc plus hériter d'une option
//  laissée par le cas précédent.
//
//  UN SEUL chemin construit le solveur à partir d'un cas : buildSolver().
//  Il est utilisé par l'interface, la commande spg (tools/spg_cli.cpp) et les
//  tests (test_cases, test_stability).
// =============================================================================
#include "Dynamics.hpp"
#include "Geometry.hpp"
#include "Material.hpp"
#include "Particles.hpp"
#include "Regions.hpp"
#include "Tools.hpp"

#include <array>
#include <string>
#include <vector>

class Solver;

// Règle de condition limite : toutes les particules telles que
// X0[axis] < min + tol (side 0) ou X0[axis] > max − tol (side 1) reçoivent kind.
struct BCRule {
  int axis = 0;
  int side = 0;      // 0 = côté min, 1 = côté max
  double tol = 0.0;  // épaisseur de la tranche [m] (0 : une couche, 0.6 dx)
  double tolDx = 0.0; // si > 0 : épaisseur en nombre de dx (prioritaire sur tol)
  int kind = BC_FIXED;
  Vec vel = Vec::Zero(); // vitesse imposée (si kind == BC_VELOCITY) [m/s]
  double tRamp = 0.0;    // > 0 : montée progressive de 0 à vel en tRamp [s] (rampFactor, Solver.hpp)
};

// Méthode numérique (étapes 1, 4, 5, 6 bis)
struct MethodParams {
  double supportFactor = 1.8; // d : support a = d dx (Pan 2019 : 1.8)
  bool boxSupport = false;    // support "boîte" (LS-DYNA) au lieu d'une sphère
  DynScheme scheme = DynScheme::MCSPG;
  PositionUpdate posUpdate = PositionUpdate::INTERPOLATED;
  bool useVCI = false;        // petites déformations seulement (instable en dynamique irrégulière)
  Kinematics kin = Kinematics::LARGE;
  int smStep = 15;            // recalcul du noyau tous les smStep pas
  bool autoDt = true;         // Δt = S × support / c à chaque pas (Pan 2019 éq. 41)
  double cflS = 0.4;          // facteur S
  double dtFactor = 0.3;      // si autoDt = false : Δt = dtFactor × dx / c
  ResetVelocity resetVelocity = ResetVelocity::MATCH;
  int matchIterations = 1;
  ExplicitDynamics::RateMeasure rateMeasure = ExplicitDynamics::RateMeasure::PLASTIC;
  double rateFilterTau = 1e-6; // [s]
  // Symétrie : le mur rigide sans frottement est remplacé par l'image miroir
  // de la barre (choc symétrique de deux barres, fiche 06 bis). Exact pour un
  // mur sans frottement ; 2 fois plus de particules. Barre / cylindre seulement.
  bool mirrorWall = false;
};

// Condition limite PAR RÉGION (fiche 09) : [[conditions.cl]] avec region = "..."
enum class RegionBCKind { Fixed, Velocity, Displacement, Force, Pressure, Temperature };
struct RegionBC {
  std::string region;          // nom de la région ([[conditions.region]])
  RegionBCKind kind = RegionBCKind::Velocity;
  Vec value = Vec::Zero();     // vitesse [m/s], déplacement [m] ou force totale [N] (2D : N/m)
  double scalar = 0.0;         // pression [Pa] ou température [K]
  unsigned mask = (1u << DIM) - 1; // composantes imposées (vitesse, déplacement) : bit d = axe d
  std::string func;            // fonction du temps qui multiplie la valeur ("" : 1)
  bool hasNormal = false;      // pression : direction imposée (sinon normale de la surface libre)
  Vec normal = Vec::UnitX();
};

// Condition initiale PAR RÉGION (fiche 09) : [[conditions.ci]]
struct RegionIC {
  std::string region;
  bool setV = false;
  Vec v = Vec::Zero();         // vitesse initiale [m/s]
  double T = 0.0;              // température initiale [K] (0 : inchangée)
  double epsp = -1.0;          // déformation plastique initiale ε̄p0 [-] (< 0 : inchangée)
  bool setSigma = false;
  std::array<double, 6> sigma{}; // contrainte résiduelle [Pa] : xx, yy, zz, yz, xz, xy
};

// Physique activée en plus du matériau (plasticité, EOS, κ : dans Material)
struct PhysicsParams {
  bool bondFailure = false;   // étape 7b
  double bondFS = 0.4;
  double bondStretch = 1.2;
  bool conduction = false;    // étape 7c
  int thermalEvery = 0;       // 0 = schéma décalé de Pan
};

// Conditions initiales, limites et contact
struct ConditionsParams {
  std::vector<BCRule> rules;
  Vec v0 = Vec::Zero();       // vitesse initiale des particules libres [m/s]
  // Vitesse initiale linéaire (éprouvette) : v[axis] = amp (2 (X − min)/(max − min) − 1)
  int v0LinearAxis = -1;      // −1 : pas de profil linéaire
  double v0LinearAmp = 0.0;   // [m/s]
  Vec gravity = Vec::Zero();  // [m/s²]
  bool wall = false;          // mur rigide plan coord[wallAxis] >= wallPos
  int wallAxis = DIM - 1;
  double wallPos = 0.0;       // [m]
  double wallMu = 0.0;        // frottement de Coulomb (étape 7a)
  RigidWall tool;             // outil rigide mobile (étape 7b) ; tool.enabled = false par défaut
  // Température initiale : T0 (0 : T ambiante du matériau) + Tcos cos(π (X − min)/(max − min + dx))
  // selon l'axe TcosAxis (−1 : pas de profil) — cas de diffusion (étape 7c)
  double T0 = 0.0;            // [K]
  double TcosAmp = 0.0;       // [K]
  int TcosAxis = -1;
  // Rotation initiale de corps rigide dans le plan (x, y), autour du centre de
  // la pièce : v += ω e_z × (X − centre)   [rad/s] (étape 5, bloc en rotation)
  double omega = 0.0;
  // Fiche 09 : régions nommées, fonctions du temps, CL et CI par région
  // (appliquées APRÈS les tranches rules et les conditions initiales globales)
  std::vector<Region> regions;
  std::vector<TimeFunction> functions;
  std::vector<RegionBC> regionBCs;
  std::vector<RegionIC> regionICs;
};

// Type d'analyse : dynamique explicite (défaut), ou contrôle des étapes 1 à 3
// sur le nuage du cas (fonctions de forme, lissage) ou sur une grille de
// noeuds de la boîte du cas (patch test, poutre, spectre ; elasticite statique)
enum class Analysis { Dynamics, ShapeFunctions, Smoothing, PatchTest, Beam, Spectrum };
const char* analysisName(Analysis a); // nom dans les fichiers de cas ("dynamique"...)

struct RunParams {
  double tFinal = 80e-6;      // [s]
  bool thermalOnly = false;   // conduction seule, mécanique figée (étape 7c)
  Analysis analysis = Analysis::Dynamics;
};

struct OutputParams {
  bool autoExport = true;     // VTK à intervalle régulier
  double interval = 5e-6;     // [s]
  std::vector<std::string> measures; // mesures propres au cas (Measures.hpp) : "Lf", "erreur_bout"…
};

// Valeur de référence d'une mesure du cas (validation) ; trois formes :
//   valeur ± tolérance relative : |mesure − valeur| ≤ tolerance × |valeur|
//   maximum                     : mesure ≤ maximum
//   minimum                     : mesure ≥ minimum
struct Reference {
  enum class Kind { VALUE, MAX, MIN } kind = Kind::VALUE;
  std::string name;        // nom de la mesure (ex. "Lf")
  double value = 0.0;      // en unités SI (ou la borne)
  double tolerance = 0.05; // tolérance RELATIVE (forme VALUE)
  int dimension = 0;       // 0 : 2D et 3D ; 2 ou 3 : ne vaut que dans cette dimension
  std::string source;      // d'où vient la valeur (fiche, article, essai)
};

struct CaseParams {
  std::string id = "personnalise"; // identifiant court (ex. "taylor_cuivre")
  int dimension = 0;               // 0 : 2D et 3D ; 2 ou 3 : cas réservé à cette dimension
  // dx dépendant de la dimension (fichier : "dx" et "dx_2d") ; geom.dx = la
  // valeur EFFECTIVE dans cet exécutable (voir setDx)
  double dxFile = 0.0;             // "dx" du fichier (0 : geom.dx)
  double dx2d = 0.0;               // "dx_2d" du fichier (0 : pas de valeur propre à la 2D)
  std::string title = "Cas personnalise";
  std::string step;                // étape de la méthode illustrée ("4", "6", "7b"…)
  std::string expect;              // ce que l'on doit observer (une phrase)
  GeometryParams geom;
  std::vector<std::string> removeRegions; // geometrie.enlever : régions retirées à la génération (fiche 11)
  Material mat = cuivreOFHC();
  MethodParams method;
  PhysicsParams physics;
  ConditionsParams bc;
  RunParams run;
  OutputParams out;
  std::vector<Tool> tools;         // fiche 10 : outils rigides [[outil]]
  std::vector<Reference> refs;
};

// Fixe dx : d3 en 3D, d2 en 2D (d2 <= 0 : d3 partout)
void setDx(CaseParams& c, double d3, double d2 = 0.0);

// Applique une règle de CL ; renvoie le nombre de particules sélectionnées
// (ids : si non nul, reçoit les particules sélectionnées)
int applyBCRule(const BCRule& r, ParticleSet& p, std::vector<int>* ids = nullptr);
// La région « tranche » équivalente à une ancienne CL (fiche 09)
Region slabRegion(const BCRule& r, double dx);
// Fiche 09 : particules d'une région du cas (err : région inconnue...)
std::vector<int> regionIds(const CaseParams& c, const std::string& name, const ParticleSet& p,
                           std::vector<Vec>& areas, std::string* err = nullptr);
// Fiche 09 : CL et CI par région -> solveur (appelée par buildSolver)
void applyRegionConditions(const CaseParams& c, Solver& s);

// Recopie dans le solveur TOUS les réglages du cas (méthode, physique,
// matériau, mur, outil, pesanteur) et les variables globales du noyau
// (support boîte, anisotropie). Ne touche pas aux particules.
void applySettings(const CaseParams& c, Solver& s);

// Seulement les variables globales du noyau (support boîte, anisotropie) : à
// rappeler avant de faire avancer un solveur quand plusieurs calculs alternent
// (onglet Validation de l'interface)
void applyKernelGlobals(const CaseParams& c);

// LE chemin unique : réglages + particules + voisins/RK/lissage + CL + vitesse
// initiale. Après l'appel, le solveur est prêt pour step().
void buildSolver(const CaseParams& c, Solver& s);

// Pas de temps manuel (autoDt = false) : dtFactor × dx / c [s]
double manualTimeStep(const CaseParams& c, const Solver& s);
