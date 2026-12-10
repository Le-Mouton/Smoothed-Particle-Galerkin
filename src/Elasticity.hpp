#pragma once
// =============================================================================
//  Elasticity.hpp — élasticité linéaire STATIQUE, DNI contre SPG (étape 3)
//
//  Problème : trouver le déplacement u (m) d'un solide élastique sous charge,
//  sans dynamique (pas d'inertie). Forme faible (Wu et al. 2014, éq. 8) :
//      ∫ ε(δu) : C : ε(u) dΩ = ∫ δu·f dΩ + ∫ δu·t dΓ      pour tout δu
//  ε = déformation [-], C = tenseur d'élasticité [Pa], f = force volumique
//  [N/m³], t = effort surfacique imposé [Pa].
//
//  Discrétisation (éq. 9, 27-30) : u^h(X) = Σ_J Psi_J(X) ũ_J, ũ_J = coefficient
//  "généralisé" de la particule J [m]. Avec l'intégration NODALE DIRECTE (DNI :
//  les intégrales sont des sommes sur les particules K, poids V0_K) :
//      K_IJ = Σ_K B_I(X_K)ᵀ C B_J(X_K) V0_K                           (éq. 29)
//      f_I  = Σ_K Psi_I(X_K) f(X_K) V0_K + Σ_bords Psi_I(X_K) t(X_K) L_K  (éq. 30)
//      K Ũ = f
//  B_J(X_K) = matrice "déformation-déplacement" : ε(X_K) = Σ_J B_J(X_K) ũ_J.
//
//  Ce que fait SPG en statique linéaire (éq. 31-35) : il garde EXACTEMENT ce K
//  et ce f, mais il considère que le déplacement PHYSIQUE des particules est
//  le déplacement lissé u = A Ũ (et pas û = P Ũ comme en DNI). Avec U = A Ũ :
//      A⁻ᵀ K A⁻¹ U = A⁻ᵀ f     (éq. 34)   <=>   A⁻ᵀ K Ũ = A⁻ᵀ f  (éq. 35)
//  Comme A est inversible, ce système a la MÊME solution Ũ que K Ũ = f.
//  Ce qui change vraiment : (1) sur quel champ on impose les conditions aux
//  limites (u = AŨ au lieu de û = PŨ) ; (2) quel champ on appelle "le
//  déplacement" ; (3) l'énergie vue comme fonction du déplacement physique :
//  ½ Uᵀ (A⁻ᵀ K A⁻¹) U. C'est ce dernier point qu'on mesure avec le spectre.
//
//  Variante "SPG_GRAD" (NOTRE construction, pas l'article) : on calcule la
//  déformation comme le gradient du champ lissé lui-même, ε = Σ ∇Φ_J ũ_J avec
//  Φ_J(X) = Σ_L Psi_J(X_L) Psi_L(X), c.-à-d. K' = Pᵀ K P. Sert de comparaison :
//  avec W = P Ũ c'est exactement la DNI écrite en W (même solution physique).
//
//  Notation de Voigt : en 2D (déformations planes, ou contraintes planes)
//      ε = [ε_xx, ε_yy, γ_xy]ᵀ          σ = [σ_xx, σ_yy, σ_xy]ᵀ
//  en 3D ε = [ε_xx, ε_yy, ε_zz, γ_yz, γ_xz, γ_xy]ᵀ  (γ = 2 ε, cisaillement de l'ingénieur)
//  Numérotation des inconnues : ddl (degré de liberté) = DIM * particule + composante.
// =============================================================================
#include "Particles.hpp"
#include "Smoothing.hpp"

#include <Eigen/SparseCore>

#include <string>
#include <vector>

constexpr int NV = (DIM == 2) ? 3 : 6; // nombre de composantes de Voigt
using VoigtVec = Eigen::Matrix<double, NV, 1>;
using VoigtMat = Eigen::Matrix<double, NV, NV>;
using SpMat = Eigen::SparseMatrix<double>;

// Matériau élastique linéaire isotrope
struct ElasticMaterial {
  double E = 70e9;         // module d'Young [Pa]
  double nu = 0.3;         // coefficient de Poisson [-]
  bool planeStress = false; // 2D seulement : contraintes planes (plaque mince, σ_zz = 0)
                            // au lieu de déformations planes (ε_zz = 0, défaut)
};

// Matrice d'élasticité C en notation de Voigt : σ = C ε   [Pa]
VoigtMat elasticityMatrix(const ElasticMaterial& m);

// Matrice B d'une particule J vue depuis le point X_K, à partir de g = ∇Psi_J(X_K) [1/m]
// ε(X_K) = Σ_J B(g_J) ũ_J
Eigen::Matrix<double, NV, DIM> strainMatrix(const Vec& g);

// Contrainte 3x3 complète à partir du vecteur de Voigt (en déformations planes,
// σ_zz = ν (σ_xx + σ_yy) ; en contraintes planes σ_zz = 0)
Eigen::Matrix3d voigtToTensor(const VoigtVec& s, const ElasticMaterial& m);

// Formulation à comparer
enum class Formulation : int {
  DNI = 0,      // intégration nodale directe classique : K Ũ = f, déplacement û = P Ũ
  SPG = 1,      // SPG de l'article (éq. 34-35) : même K, déplacement u = A Ũ
  SPG_GRAD = 2, // variante (notre construction) : K' = Pᵀ K P, déplacement u = A Ũ
};
const char* formulationName(Formulation f);

// Étend une matrice "par particule" (N x N) aux ddl (DIM N x DIM N) :
// T_ddl = T ⊗ I_DIM (même opération sur chaque composante)
SpMat expandToDofs(const SpMat& T);

// Rigidité DNI dans l'espace des coefficients généralisés Ũ (éq. 29).
// Utilise p.dpsi (étape 1) et p.V0. Taille DIM N x DIM N, symétrique.
// testGrad (facultatif, même alignement que p.dpsi) : gradients des fonctions
// TEST corrigés par la VCI (étape 4) -> K_IJ = Σ_K B̂_I(X_K)ᵀ C B_J(X_K) V0_K,
// non symétrique (Petrov-Galerkin : fonctions d'essai inchangées).
SpMat assembleStiffness(const ParticleSet& p, const VoigtMat& C, const std::vector<Vec>* testGrad = nullptr);

// Rigidité de la formulation choisie (DNI et SPG : K ; SPG_GRAD : Pᵀ K P)
SpMat stiffnessFor(Formulation f, const SpMat& K, const SmoothingOperator& S);

// Opérateur "coefficients -> déplacement physique" (N x N) : P (DNI) ou A (SPG)
const SpMat& physicalMap(Formulation f, const SmoothingOperator& S);

// -----------------------------------------------------------------------------
// Problème statique
// -----------------------------------------------------------------------------
struct StaticProblem {
  // Déplacements imposés (Dirichlet) sur le déplacement PHYSIQUE :
  // composante comp de la particule node vaut value [m]
  struct Dirichlet {
    int node, comp;
    double value;
  };
  std::vector<Dirichlet> fixed;
  // Efforts ponctuels équivalents "physiques" F_K [N] appliqués au point X_K
  // (ex. t(X_K) L_K pour un effort de bord). Ils sont projetés sur les ddl
  // généralisés par f_I = Σ_K Psi_I(X_K) F_K (éq. 30), ou Φ_I pour SPG_GRAD.
  std::vector<Vec> pointForce;
};

struct StaticResult {
  bool ok = false;
  std::string message;
  Eigen::VectorXd ut;               // coefficients généralisés Ũ (DIM N)       [m]
  std::vector<Vec> u;               // déplacement physique des particules      [m]
  std::vector<VoigtVec> strain;     // déformation en chaque particule (Voigt)  [-]
  std::vector<VoigtVec> stress;     // contrainte en chaque particule (Voigt)   [Pa]
  double residual = 0;              // résidu relatif du système linéaire
  double tAssemble = 0, tSolve = 0; // [ms]
};

// Résout le problème statique. Les conditions de Dirichlet portent sur le
// déplacement physique (TŨ)_node = valeur, T = P ou A : elles sont imposées
// EXACTEMENT par multiplicateurs de Lagrange (système "point-selle")
//     [ K   Cᵀ ] [ Ũ ]   [ f ]
//     [ C   0  ] [ λ ] = [ g ]       C = lignes de T des ddl imposés
// λ = réactions d'appui [N]. Résolution par LU creuse.
StaticResult solveStatic(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                         Formulation form, const StaticProblem& pb, const std::vector<Vec>* testGrad = nullptr);

// Déformation en chaque particule à partir des coefficients Ũ
std::vector<VoigtVec> strainsFrom(const ParticleSet& p, const SmoothingOperator& S, Formulation form,
                                  const Eigen::VectorXd& ut);

// -----------------------------------------------------------------------------
// Spectre (valeurs propres) : modes de vibration libres K φ = ω² M φ
// -----------------------------------------------------------------------------
struct Spectrum {
  Eigen::VectorXd omega2;       // ω² [rad²/s²] triées par ordre croissant
  Eigen::MatrixXd modes;        // colonnes = formes propres en déplacement PHYSIQUE (normées)
  std::vector<double> osc;      // indice d'oscillation de chaque mode ||φ - Pφ|| / ||φ||
  double oscChecker = 1.0;      // même indice pour le damier parfait (référence : dépend de d)
  int nZero = 0;                // nombre de ω² ≈ 0 (seuil relatif zeroTol × ω²_max)
  double zeroTol = 1e-10;
  // Mode "en damier" : au moins moitié aussi oscillant que le damier parfait
  bool checkerLike(int k) const { return osc[k] > 0.5 * oscChecker; }
};

// Damier : composante x alternée (-1)^(i+j(+k)) d'une particule à sa voisine,
// composante(s) restante(s) nulle(s). Indices retrouvés depuis X0 et p.dx
// (grille de noeuds, éventuellement perturbée de moins de 0.5 dx).
Eigen::VectorXd checkerboard(const ParticleSet& p);

// Calcule le spectre complet (matrices DENSES : petits nuages seulement, N < ~1000).
//   generalized = true  : en coefficients Ũ avec M = diag(ρ0 V0) (DNI "classique")
//   generalized = false : en déplacement physique U = T Ũ : K_phys = T⁻ᵀ K T⁻¹,
//                         M = diag(ρ0 V0) pour DNI, diag(m_RS) pour SPG
Spectrum computeSpectrum(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                         Formulation form, bool generalized, double zeroTol = 1e-10);

// Quotient de Rayleigh ω²(U) = Ũᵀ K Ũ / (Uᵀ M U) d'un déplacement PHYSIQUE U
// donné (DIM N), avec Ũ = T⁻¹ U (ou Ũ = U si generalized). C'est la
// "fréquence au carré" qu'aurait U s'il était un mode propre : un champ
// oscillant de faible ω² est un mode parasite (il ne coûte presque rien).
double rayleighQuotient(const ParticleSet& p, const SmoothingOperator& S, const ElasticMaterial& mat,
                        Formulation form, bool generalized, const Eigen::VectorXd& U);

// -----------------------------------------------------------------------------
// Géométrie pour les tests : grille de NOEUDS (particules sur les bords aussi)
// -----------------------------------------------------------------------------
// Remplit p avec une grille de n[0] x n[1] (x n[2]) particules entre lo et hi
// (bords compris). Volume nodal "tributaire" : dx^DIM, divisé par 2 sur une
// face, par 4 sur une arête... (somme = volume de la boîte). random : les
// particules INTÉRIEURES sont décalées de ±0.3 dx (graine fixe), celles du
// bord restent sur le bord. rho0 [kg/m³].
void makeNodeGrid(const Vec& lo, const Vec& hi, const int n[DIM], bool random, double rho0,
                  ParticleSet& p);

// -----------------------------------------------------------------------------
// Cas de référence 2D : poutre console de Timoshenko (contraintes planes)
//   Encastrée en x = 0, effort tranchant parabolique total P en x = L,
//   bords y = ±D/2 libres. Solution exacte (Timoshenko & Goodier) :
//   σ_xx = -P (L - x) y / I,  σ_yy = 0,  σ_xy = P/(2I) (D²/4 - y²),  I = D³/12
//   (épaisseur unité). Unités cohérentes : ex. L, D en m, E en Pa, P en N/m.
// -----------------------------------------------------------------------------
struct TimoshenkoBeam {
  double L = 48, D = 12; // longueur, hauteur
  double E = 3e7, nu = 0.3;
  double P = 1000; // effort total en bout (par unité d'épaisseur)
  double I() const { return D * D * D / 12; }
  Vec u(const Vec& X) const;          // déplacement exact
  VoigtVec sigma(const Vec& X) const; // contrainte exacte (Voigt)
  ElasticMaterial material() const;   // contraintes planes
  // Grille de noeuds (4(ny-1)+1) x ny, encastrement (u exact imposé sur x = 0)
  // et effort t_y = σ_xy(L, y) × longueur tributaire sur x = L. 2D seulement.
  void build(int ny, bool random, double rho0, ParticleSet& p, StaticProblem& pb) const;
};
