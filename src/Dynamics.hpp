#pragma once
// =============================================================================
//  Dynamics.hpp — dynamique explicite (différences centrées), DNI ou MC-SPG
//  (étape 4)
//
//  Équation du mouvement discrète (Wu et al. 2020, Comput. Part. Mech. 7:177,
//  éq. 5-6) :   M Ü = F_ext − F_int,   F_int_I = Σ_K B_I(X_K)ᵀ σ_K V_K
//  (intégration nodale directe : un seul point d'intégration par particule K).
//
//  DNI "pure" : les vitesses des particules sont avancées directement,
//      v^{n+1/2} = v^{n-1/2} + Δt F^n / m̂ ,  m̂_I = ρ0 V0_I.
//
//  MC-SPG ("momentum-consistent SPG", éq. 13-30) : deux vitesses par particule
//    û̇_I : vitesse NON lissée (peut osciller)                       [m/s]
//    u̇_I : vitesse LISSÉE (physique) : c'est elle qui déplace les
//          particules et donne le taux de déformation                [m/s]
//  Lissage "gather" pondéré par la masse (éq. 13-14, 20) :
//    u̇_I = Σ_J ψ_I(X_J) û̇_J ,  ψ_I(X_J) = m̂_J φ_I(X_J) / m_I ,
//    m_I = Σ_J m̂_J φ_I(X_J)        (masse lissée, sert aussi de masse diagonale)
//  Mise à jour de la vitesse non lissée (éq. 29-30, "scatter") :
//    û̇_I^{n+1/2} = û̇_I^{n-1/2} + Δt Σ_J φ_J(X_I) ü_J^n ,  ü_J = F_J / m_J
//  Ici φ_I = nos fonctions RK Psi_I (étape 1), en configuration initiale.
//
//  Cinématique de cette étape : petites déformations, élasticité linéaire,
//  gradients en configuration de référence X0 (pas de mise à jour du noyau).
//  La contrainte est intégrée sous forme de TAUX (σ += Δt C ε̇) : c'est la
//  structure dont on aura besoin pour la plasticité (étapes 5-6).
// =============================================================================
#include "Elasticity.hpp"
#include "Particles.hpp"
#include "Eos.hpp"
#include "Plasticity.hpp"
#include "Tools.hpp"

#include <cstdint>
#include <unordered_set>
#include <vector>

enum class DynScheme : int {
  DNI = 0,   // intégration nodale directe, aucune stabilisation
  MCSPG = 1, // lissage de la vitesse de MC-SPG
};
const char* dynSchemeName(DynScheme s);

// Mise à jour des positions en MC-SPG (étape 4, comparaison des deux articles) :
//   SMOOTHED     (Wu et al. 2020, éq. 28)          : x_I += Δt u̇_I^{n+1/2} (vitesse lissée)
//   INTERPOLATED (Pan et al. 2019, éq. 23-25, défaut) : U̇*_I = u̇_I^{n-1/2} + Δt ü_I ,
//                ΔU_I = Δt U̇*_I ,  x_I += Σ_J φ_J(X_I) ΔU_J  (déplacement interpolé)
//   La variante 2019 filtre le déplacement une 2e fois : le damier résiduel est
//   ~10 fois plus faible à d = 2 (fiche 04 §9), pour la même précision sur l'onde.
enum class PositionUpdate : int { SMOOTHED = 0, INTERPOLATED = 1 };

// Cinématique (étape 5) :
//   SMALL : petites déformations (étape 4) — gradients en X0, σ = C ε
//   LARGE : grandes transformations, lagrangien ACTUALISÉ par morceaux :
//           noyau calculé en X^r (positions au dernier recalcul), gelé pendant
//           smStep pas ; F^r = ∂x/∂X^r ; L = Ḟ^r (F^r)^-1 ; contrainte
//           hypoélastique objective (Jaumann, rotation de Hughes-Winget) ;
//           forces avec le volume et les gradients ACTUELS (Pan 2019 éq. 16).
enum class Kinematics : int { SMALL = 0, LARGE = 1 };
const char* kinematicsName(Kinematics k);

// Énergies à l'instant t^n [J] (en 2D : J par m d'épaisseur)
struct Energies {
  double kinetic = 0; // ½ Σ m_I |u̇_I|² (vitesse moyenne de n-1/2 et n+1/2)
  double strain = 0;  // ½ Σ_K ε_K · σ_K V_K
  double total() const { return kinetic + strain; }
};

// Mur rigide plan, sans frottement : coord[axis] >= pos (contact unilatéral).
// Traité DANS le pas de temps, comme une condition limite en vitesse qui ne
// s'active que si la particule irait traverser le plan (voir step()).
struct RigidWall {
  bool enabled = false;
  int axis = DIM - 1;
  double pos = 0.0; // [m]
  double mu = 0.0;  // coefficient de frottement de Coulomb (étape 7a) [-]
  // Étape 7b : plan rigide MOBILE et LIMITÉ (outil de coupe orthogonale) :
  //   la matière doit rester du côté sign·(x[axis] − pos) ≥ 0 ; le plan avance
  //   à la vitesse vel (selon axis) ; il n'agit que sur les particules telles
  //   que x[limAxis] > limMin (limAxis < 0 : partout).
  double sign = 1.0;
  double vel = 0.0;    // [m/s]
  int limAxis = -1;
  double limMin = 0.0; // [m]
  double depth = 1e30; // n'agit pas sur une particule à plus de depth DERRIÈRE le plan [m]
  double tRamp = 0.0;  // > 0 : la vitesse monte progressivement de 0 à vel en tRamp [s]
  bool acts(const Vec& x) const { return (limAxis < 0 || x[limAxis] > limMin) && gap(x) > -depth; }
  double gap(const Vec& x) const { return sign * (x[axis] - pos); } // >= 0 : du bon côté
};

// Traitement de la vitesse "brute" û̇ au recalcul du noyau (fiche 06 bis §1)
enum class ResetVelocity { KEEP, PROJECT, MATCH };
inline const char* resetVelocityName(ResetVelocity r) {
  return r == ResetVelocity::KEEP ? "KEEP" : r == ResetVelocity::PROJECT ? "PROJECT" : "MATCH";
}

class ExplicitDynamics {
public:
  DynScheme scheme = DynScheme::MCSPG;
  PositionUpdate posUpdate = PositionUpdate::INTERPOLATED; // MC-SPG seulement
  ElasticMaterial mat; // élasticité linéaire (E, ν ; en 2D déformations planes par défaut)

  // --- grandeurs pré-calculées par setup() ---
  std::vector<double> mhat; // m̂_I = ρ0 V0_I (masse "brute")                       [kg]
  std::vector<double> msm;  // m_I = Σ_J m̂_J φ_I(X_J) (masse lissée, éq. 20)       [kg]
  // Accès "transposé" au stockage CSR : p.psi[e] = Psi_{nbr[e]}(X_owner(e)) est
  // rangé par POINT D'ÉVALUATION. Pour la particule I on veut la liste des
  // points J où Psi_I est non nulle : tOff[I] .. tOff[I+1]-1 dans tEdge (indice
  // e du lien) et tOwner (le point J).
  std::vector<int> tOff, tEdge, tOwner;
  // Gradients utilisés pour les forces (fonctions TEST) : ∇Psi, ou ∇Psi corrigé
  // par la VCI (voir VCI.hpp). Alignés sur p.nbr. Les déformations utilisent
  // toujours ∇Psi non corrigé (fonctions D'ESSAI), ce qui garde l'exactitude
  // pour un champ linéaire.
  std::vector<Vec> testGrad;
  bool vciActive = false;
  RigidWall wall;            // mur rigide (facultatif)
  int wallContacts = 0;      // particules retenues par le mur au dernier pas
  int wallPositionFixes = 0; // MC-SPG : positions replacées sur le plan au dernier pas
  Vec wallImpulse = Vec::Zero(); // impulsion cumulée donnée par le mur [N s] (Σ m̂ Δû̇)
  double frictionWork = 0.0;      // énergie dissipée par frottement au mur (cumulée) [J]
  RigidWall tool;                 // étape 7b : outil rigide mobile (MC-SPG seulement)
  std::vector<Tool> tools;        // fiche 10 : outils rigides analytiques (MC-SPG seulement)
  double contactLoss = 0.0;       // énergie dissipée par frottement au contact des outils [J]
  double toolWorkStep = 0.0;      // travail des outils au dernier pas [J]
  Vec toolImpulse = Vec::Zero();  // impulsion cumulée donnée par l'outil [N s]
  Vec toolForce = Vec::Zero();    // force de l'outil sur la matière au dernier pas [N]

  // --- étape 5 : grandes transformations (kin == LARGE) ---
  Kinematics kin = Kinematics::SMALL;
  double supportFactor = 1.8;  // d : support a0 = d dx (en configuration de référence)  [-]
  bool adaptiveSupport = true; // au recalcul : a_K = a0 max(1, λmax(F_K)) (étirement)
  int smStep = 15;             // recalcul du noyau tous les smStep pas (LS-DYNA : SMSTEP)
  double resetDetMin = 0.5;    // ... ou si min det F^r < resetDetMin
  double resetDevMax = 0.5;    // ... ou si max ||F^r - I|| > resetDevMax
  std::vector<Mat> Fr;         // F^r = ∂x/∂X^r (depuis le dernier recalcul)       [-]
  std::vector<Mat> F0r;        // F totale au dernier recalcul (F = F^r F0r)        [-]
  std::vector<double> Vr;      // volume au dernier recalcul                         [m³]
  int resets = 0;              // nombre de recalculs du noyau
  long stepsSinceReset = 0;
  double minDetF = 1.0;        // min_K det F^r au dernier pas
  double maxDevF = 0.0;        // max_K ||F^r - I|| au dernier pas
  double minDetFtot = 1.0;     // min_K det F (depuis X0) au dernier pas
  ResetVelocity resetVelocity = ResetVelocity::MATCH; // traitement de û̇ au recalcul (resetKernel)
  int matchIterations = 1;     // MATCH : itérations de Richardson
  double matchResidual = 0.0;  // MATCH : |u̇_old − Σ ψ û̇| / |u̇_old| à la dernière itération
  double resetMomentumJump = 0.0; // max |ΔP| / (Σ m̂ |û̇|) observé à un recalcul [-]
  int rkDegenerateLast = 0;    // particules RK dégénérées au dernier recalcul
  double internalWork = 0.0;   // travail des efforts intérieurs ∫ σ:D dV dt (LARGE)  [J]
  // Bilan d'énergie : ce que retirent les recalculs du noyau (projection de û̇,
  // fiche 05 §3). Le reste de l'écart E0 − (E_cin + W_int) est dû au mur.  [J]
  double resetEnergyLoss = 0.0;
  // Travail extérieur cumulé [J] (fiche 08 §8) : vitesses imposées (réaction ×
  // vitesse, y compris la mise en vitesse des particules pilotées), pesanteur,
  // outil mobile (impulsion × vitesse de l'outil). Un mur fixe et un
  // encastrement ne travaillent pas.
  double externalWork = 0.0;
  double resetSmoothedKineticJump = 0.0; // Σ (½ Σ m u̇²)_après − (…)_avant aux recalculs [J]  // Σ (½ Σ m̂ |û̇|²)_avant − (…)_après aux recalculs

  // --- étape 6 : plasticité J2 + Johnson-Cook (grandes transformations seulement) ---
  JohnsonCook jc;              // jc.enabled = false : élastique
  // --- étape 7a : pression par l'équation d'état de Mie-Grüneisen ---
  Gruneisen eos;               // eos.enabled = false : pression hypoélastique (K tr D)
  std::vector<double> eInt;    // énergie interne par volume initial E [J/m³]

  // --- étape 7b : rupture par liens (Wu 2018 éq. 1 ; LS-DYNA *SECTION_SPG, IDAM = 0) ---
  // Le lien K-J casse, pour toujours, si (ε̄p_K + ε̄p_J)/2 > FS ET
  // e_KJ = |x_K − x_J| / |X_K − X_J| > STRETCH (X : configuration initiale).
  struct BondFailure {
    bool enabled = false;
    double FS = 0.4;       // déformation plastique critique [-]
    double stretch = 1.2;  // allongement relatif critique [-]
    double rkRcondMin = 1e-3; // particule ayant perdu des liens : λmin/λmax(M) minimal, sinon Shepard
  } bonds;
  std::unordered_set<uint64_t> brokenPairs; // paires rompues (min(K,J) << 32 | max(K,J))
  std::vector<int> bondCount0;  // nombre initial de voisins (sans soi) par particule
  std::vector<int> brokenCount; // nombre de liens rompus par particule
  long bondsBroken = 0;         // total de liens rompus
  bool bondResetPending = false; // une rupture force un recalcul du noyau
  int isolatedParticles = 0;    // particules sans aucun voisin (au dernier recalcul)
  void checkBonds(ParticleSet& p);       // teste le critère sur les liens actifs
  void removeBrokenBonds(ParticleSet& p); // retire les paires rompues du CSR
  // Vitesse de déformation dans le terme (1 + C ln ε̇*) de JC (fiche 06 bis §2) :
  //   PLASTIC : ε̇p = Δε̄p/Δt du pas (défaut de l'étape 6) ;
  //   TOTAL   : vitesse totale équivalente √(2/3 D':D') du pas ;
  //   TOTAL_FILTERED : la même, filtrée dans le temps (moyenne exponentielle,
  //             constante de temps rateFilterTau).
  enum class RateMeasure { PLASTIC, TOTAL, TOTAL_FILTERED } rateMeasure = RateMeasure::PLASTIC;
  double rateFilterTau = 1e-6; // [s]
  std::vector<double> rateFilt; // vitesse filtrée par particule [1/s]

  // --- étape 7c : conduction de la chaleur (Pan 2019 §3.2, éq. 26-41) ---
  //   p.T = température PARTICULAIRE θ̂ (celle de Johnson-Cook) ;
  //   θ_I = Σ m̂ ψ_I θ̂ / Σ m̂ ψ_I (lissage MC, éq. 28) ; flux par DNI (éq. 35) ;
  //   capacité lumpée C_I = Σ_k ψ_I(X_k) m̂_k cp (éq. 38) ; θ̂ mise à jour par
  //   "scatter" (éq. 39). Bords isolés (pas de flux imposé).
  bool conduction = false;
  double kappa = 0.0;          // conductivité thermique [W/(m K)]
  double thermalS = 0.15;      // facteur S_θ du pas thermique (Pan éq. 41)
  // Couplage dans le temps :
  //   thermalEvery = 0 : schéma décalé de Pan — un pas thermique Δt_θ (stable)
  //                      dès que t_θ + Δt_θ ≤ t_mécanique ;
  //   thermalEvery = N : un pas thermique tous les N pas mécaniques, de durée
  //                      le temps écoulé (découpé si > Δt_θ stable).
  int thermalEvery = 0;
  double mechTime = 0.0, thermalTime = 0.0; // temps mécanique / thermique [s]
  long thermalSteps = 0;
  int stepsSinceThermal = 0;
  std::vector<double> thetaNode; // θ_I lissée (dernier pas thermique) [K]
  std::vector<int> fixedTIds;    // fiche 09 : particules à température imposée...
  std::vector<double> fixedTVal; // ... et leur température [K] (remise avant et après chaque pas thermique)
  double thermalStableStep(const ParticleSet& p) const; // S_θ min ρ cp l² / (2κ) [s]
  void thermalStep(ParticleSet& p, double dt);          // un pas explicite (éq. 36-39)
  double thermalEnergy(const ParticleSet& p) const;     // Σ m̂ cp θ̂ [J]
  double plasticWork = 0.0;    // dissipation plastique cumulée Σ V σy Δε̄p   [J]
  int plasticPoints = 0;       // particules en écoulement plastique au dernier pas
  int newtonItMax = 0;         // itérations de Newton max (depuis le début)
  long newtonCalls = 0, newtonItSum = 0; // pour la moyenne
  double newtonResMax = 0.0;   // |g| / σy final max (doit rester < 1e-10)

  // --- état ---
  std::vector<Vec> vhat;     // û̇ (non lissée) à n-1/2 ; en DNI non utilisée [m/s]
  std::vector<VoigtVec> eps; // déformation en chaque particule (Voigt)       [-]
  std::vector<Vec> fint;     // F_int du dernier pas                          [N]
  Energies energy;           // énergies à t^n (calculées pendant step)
  int minMassIndex = -1;     // particule de plus petite masse lissée
  int negativeMasses = 0;    // nombre de m_I <= 0 (doit être 0 !)
  long steps = 0;

  // Prépare : masses, accès transposé, gradients test. p.psi / p.dpsi doivent
  // être calculés (étape 1). testGradients : facultatif (VCI).
  void setup(const ParticleSet& p, const std::vector<Vec>* testGradients = nullptr);

  // Initialise l'état à partir de p.v (vitesse initiale) et p.x
  void initState(ParticleSet& p);

  // Un pas de différences centrées. Conditions limites prises dans p.bcType /
  // p.bcValue (vitesse imposée sur u̇ ET û̇ : imposition directe, approchée car
  // RK n'est pas interpolant — comme dans les codes explicites usuels).
  // fext : force extérieure par particule [N] (facultatif). Remplit p.x, p.v
  // (vitesse lissée), p.a, p.sigma.
  void step(ParticleSet& p, double dt, const std::vector<Vec>* fext = nullptr);

  // Pas de temps critique estimé : dx / c, c = vitesse des ondes de compression [s]
  double criticalTimeStep(const ParticleSet& p, double rho0) const;

  // Pas de temps stable (Pan et al. 2019 éq. 41) : Δt = S min_K l_K / c_K, avec
  // l_K = taille du support ACTUELLE (rayon a_K étiré par F) et c_K la vitesse des
  // ondes de compression avec la masse volumique ACTUELLE ρ_K = m̂_K / V_K   [s]
  double stableTimeStep(const ParticleSet& p, double S) const;

  // Étape 5 : recalcul du noyau en configuration actuelle (X^r <- x), voir .cpp
  void resetKernel(ParticleSet& p);

  // Mur rigide en MC-SPG : contrainte unilatérale sur û̇ (voir step, 2 bis)
  void wallOnVhat(const ParticleSet& p, double dt);
  void toolsOnVhat(ParticleSet& p, double dt); // fiche 10

  // Gradient de déformation total F = ∂x/∂X0 et volume actuel de la particule K
  Mat totalF(int K) const { return Fr[K] * F0r[K]; }
  double volume(const ParticleSet& p, int K) const;

  // Grandeurs globales (pour les tests de conservation)
  // Énergie cinétique "brute" ½ Σ m̂ |û̇|² (DNI : ½ Σ m̂ |u̇|²). C'est elle que
  // le schéma MC-SPG conserve exactement avec le travail intérieur : le
  // "scatter" (φ) et le "gather" (ψ) sont transposés l'un de l'autre, donc
  // d/dt ½ Σ m̂ |û̇|² = Σ f_I · u̇_I (fiche 06 §5)                       [J]
  double kineticEnergyHat(const ParticleSet& p) const;
  double totalMass() const;                              // Σ m_I  (= Σ m̂ ?)
  Vec linearMomentum(const ParticleSet& p) const;       // Σ m_I u̇_I         [kg m/s]
  Eigen::Vector3d angularMomentum(const ParticleSet& p) const; // Σ x_I × m_I u̇_I [kg m²/s]
  double massOf(int i) const { return scheme == DynScheme::MCSPG ? msm[i] : mhat[i]; }

  // Plus grande déformation principale (en valeur absolue) de la particule K [-].
  // Sert de garde-fou : au-delà de ~1 %, l'hypothèse "petites déformations"
  // de cette étape n'est plus valable (grandes transformations : étape 5).
  double principalStrain(int K) const;
  // Maximum sur toutes les particules (index de la particule dans *where)
  double maxPrincipalStrain(int* where = nullptr) const;
  // Forces intérieures de l'état actuel -> fint (sans avancer ; fiche 09 :
  // auto-équilibre des contraintes résiduelles)
  void computeInternalForces(const ParticleSet& p) { internalForces(p); }

private:
  void computeStressRate(ParticleSet& p, double dt);      // SMALL
  void updateStressLarge(ParticleSet& p, double dt);      // LARGE
  void internalForces(const ParticleSet& p);
  void buildTransposeAndMasses(const ParticleSet& p);
};

// Indice d'oscillation d'un champ vectoriel f : ||f - P f|| / ||f||
// (≈ 0 pour un champ régulier, ≈ 0.4-0.9 pour un damier selon d)
double oscillationIndex(const ParticleSet& p, const std::vector<Vec>& f);
