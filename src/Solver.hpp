#pragma once
// =============================================================================
//  Solver.hpp — boucle de calcul
//
//  Étape 4 : step() fait de la dynamique explicite (différences centrées)
//  en ÉLASTICITÉ LINÉAIRE, petites déformations, avec le schéma DNI ou
//  MC-SPG (voir Dynamics.hpp), VCI en option. La plasticité Johnson-Cook,
//  les grandes transformations et la rupture viendront aux étapes 5-6 :
//  pour l'instant seuls E et ν du matériau sont utilisés.
// =============================================================================
#include "Dynamics.hpp"
#include "Material.hpp"
#include "Particles.hpp"
#include "RKShape.hpp"
#include "Regions.hpp"
#include "Smoothing.hpp"

#include <cmath>
#include <functional>
#include <string>

// Profil de montée en vitesse : 0 -> 1 en tR, "1 - cos" (accélération nulle au
// départ et à l'arrivée : pas de choc ni d'onde parasite). tR <= 0 : 1 tout de suite.
inline double rampFactor(double t, double tR) {
  if (tR <= 0.0 || t >= tR) return 1.0;
  if (t <= 0.0) return 0.0;
  return 0.5 * (1.0 - std::cos(M_PI * t / tR));
}

class Solver {
public:
  ParticleSet p; // les particules
  Material mat;  // le matériau (un seul pour l'instant)

  RKStats rk;   // bilan des fonctions de forme RK (rempli par init())

  // Suivi de la construction (interface : texte d'avancement, bouton Annuler).
  // init() et buildSolver() l'appellent entre leurs étapes avec le nom de
  // l'étape ; si elle renvoie false, la construction s'arrête et
  // initCancelled = true (solveur inutilisable : il faut regénérer).
  std::function<bool(const char*)> progress;
  bool initCancelled = false;
  bool stage(const char* what) {
    if (progress && !progress(what)) initCancelled = true;
    return !initCancelled;
  }
  SmoothingOperator smooth; // lissage SPG : P, A = P P et sa factorisation (étape 2)

  double time = 0.0;  // temps physique simulé [s]
  long stepCount = 0; // nombre de pas effectués

  double supportFactor = 1.8;      // d : rayon du support a = d * dx  [-] (Pan 2019 : 1.8)

  // --- Dynamique (étape 4) ---
  DynScheme scheme = DynScheme::MCSPG; // DNI ou MC-SPG
  bool useVCI = false;                 // correction VCI des gradients test (option)
  PositionUpdate posUpdate = PositionUpdate::INTERPOLATED; // positions : Pan 2019 (défaut) ou Wu 2020
  // --- Étape 5 : grandes transformations ---
  Kinematics kin = Kinematics::LARGE; // petites déformations (étape 4) ou grandes transformations
  int smStep = 15;                    // recalcul du noyau tous les smStep pas (+ seuils sur F^r)
  bool autoDt = true;                 // pas de temps recalculé à chaque pas (Pan 2019 éq. 41)
  int matchIterations = 1;
  ExplicitDynamics::RateMeasure rateMeasure = ExplicitDynamics::RateMeasure::PLASTIC;
  double rateFilterTau = 1e-6;
  ResetVelocity resetVelocity = ResetVelocity::MATCH; // û̇ au recalcul du noyau (fiche 06 bis)
  double cflS = 0.4;                  // facteur S de Δt = S × support / c (Pan : 0.9 ; trop grand ici, fiche 05 §6)
  bool diverged = false;              // garde-fou : calcul arrêté (énergie ou vitesses non bornées)
  std::string divergenceMessage;
  // Avertissements (le calcul continue) : chacun n'est émis qu'une fois, au
  // premier pas où il se produit. Voir checkDomain() dans Solver.cpp.
  std::vector<std::string> warnings;
  unsigned warnFlags = 0;
  double energyRef = 0.0;             // énergie de référence (max des 10 premiers pas) [J]
  ExplicitDynamics dyn;                // le schéma lui-même
  std::vector<Vec> vciGrad;            // gradients test corrigés (si useVCI)
  double vciDefectBefore = 0, vciDefectAfter = 0; // contrainte d'intégration (diagnostic)
  // Historique (un point par pas) pour les courbes de l'interface
  std::vector<float> histT, histEkin, histEstrain, histEtot;
  Vec gravity = Vec::Zero();       // accélération de pesanteur [m/s²]

  // Mur rigide (plan, sans frottement) : empêche les particules de passer sous
  // coord[axis] = pos. Traité dans ExplicitDynamics::step (contact unilatéral).
  bool wallEnabled = false;
  int wallAxis = DIM - 1;
  double wallPos = 0.0; // [m]
  double wallMu = 0.0;  // frottement de Coulomb au mur (étape 7a) [-]
  // Étape 7b : rupture par liens (LS-DYNA *SECTION_SPG : FS, STRETCH)
  bool bondFailure = false;
  double bondFS = 0.4;      // déformation plastique moyenne critique [-]
  double bondStretch = 1.2; // allongement relatif critique (défaut de la carte LS-DYNA) [-]
  // Montée progressive des vitesses imposées (clé t_rampe des fichiers de cas) :
  // v(t) = v_finale × rampFactor(t, t_rampe), évaluée au milieu du pas
  struct VelocityRamp {
    std::vector<int> ids; // particules pilotées par cette condition
    Vec vel = Vec::Zero(); // vitesse finale [m/s]
    double tRamp = 0.0;    // [s]
  };
  std::vector<VelocityRamp> ramps;
  // Fiche 09 : conditions limites par région, chacune multipliée par une fonction du temps
  struct BCDriver {            // vitesse ou déplacement imposé (composantes de mask)
    std::vector<int> ids;
    unsigned mask = 0;
    Vec value = Vec::Zero();   // vitesse [m/s] ou déplacement [m] (× f(t))
    bool displacement = false; // déplacement : v = value (f(t+Δt) − f(t)) / Δt
    TimeFunction f;
  };
  std::vector<BCDriver> drivers;
  struct LoadDriver {          // force répartie ou pression : f_i = f(t) w_i [N]
    std::vector<int> ids;
    std::vector<Vec> w;        // force de chaque particule pour f = 1 [N] (2D : N/m)
    TimeFunction f;
  };
  std::vector<LoadDriver> loads;
  struct TempDriver {          // température imposée T(t) = T f(t) [K]
    std::vector<int> ids;
    double T = 0.0;
    TimeFunction f;
  };
  std::vector<TempDriver> temps;
  // Conditions initiales par région, appliquées au 1er pas (vides : rien)
  std::vector<double> initialEpsp;            // ε̄p0 [-] (< 0 : inchangée)
  std::vector<Eigen::Matrix3d> initialSigma;  // contrainte résiduelle [Pa]
  std::vector<char> hasInitialSigma;
  double residualImbalance = 0.0; // contraintes résiduelles : max |f_int| / (|σ| dx^(DIM−1)) au départ
  RigidWall tool;           // outil rigide mobile (étape 7b), copié dans dyn au premier pas
  std::vector<Tool> tools;  // fiche 10 : outils rigides analytiques, copiés dans dyn au premier pas
  // Étape 7c : conduction (κ du matériau), schéma décalé de Pan (0) ou tous les N pas
  bool conduction = false;
  int thermalEvery = 0;
  int wallPositionFixes = 0; // particules replacées sur le mur au dernier pas (diagnostic)
  // Température initiale imposée (vide : T ambiante du matériau), appliquée au 1er pas
  std::vector<double> initialT;

  void applyTemperatureBC(double t); // fiche 09 : T imposées -> dyn.fixedT*

  // À appeler après avoir généré les particules : voisins, remise à zéro du temps
  void init();

  // Avance d'un pas de temps dt [s] (schéma explicite). Au premier pas, la
  // dynamique est préparée (masses, VCI, vitesse lissée initiale) : les CL et
  // la vitesse initiale doivent donc être posées AVANT le premier pas.
  void step(double dt);

  // Étape 7c : un pas de CONDUCTION SEULE (la mécanique ne bouge pas) ; sert
  // aux cas de diffusion, où le pas thermique (~0.1 ms) est 10⁴ fois plus
  // grand que le pas mécanique.
  void stepThermalOnly(double dt);
  // Garde-fous physiques après chaque pas : matière retournée (det F <= 0,
  // arrêt), énergie de déformation négative, matériau élastique hors de son
  // domaine, rupture sans plasticité (avertissements)
  void checkDomain();
  // Bilan d'énergie (fiche 08 §8) : écart relatif inexpliqué
  //   (E_cin + E_int + W_frottement + W_recalculs − E0 − W_ext) / max(|E0|, |E|, |W_ext|)
  // où E_int = travail intérieur (élastique + plastique), W_ext = travail
  // extérieur (vitesses imposées, pesanteur, outil). 0 = énergie conservée.
  double energyBalance() const;
  double energyE0 = 0.0, extWork0 = 0.0; // état du bilan au premier pas
  void warnOnce(unsigned flag, const std::string& msg);

  // Prépare la dynamique (appelée automatiquement au premier pas)
  void prepareDynamics();

  double supportRadius() const { return supportFactor * p.dx; } // a [m]

  // Pas de temps critique estimé (condition CFL) : dx / c  [s]
  double criticalTimeStep() const;

  // Pas de temps stable de Pan 2019 (éq. 41) : S × taille du support / c, avec la
  // configuration ACTUELLE (support étiré, masse volumique actuelle)  [s]
  double stableTimeStep() const;
};
