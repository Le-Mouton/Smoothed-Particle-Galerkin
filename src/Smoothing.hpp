#pragma once
// =============================================================================
//  Smoothing.hpp — lissage du déplacement de SPG (étape 2)
//
//  Trois niveaux de "déplacement" coexistent dans SPG (Wu et al. 2014, fig. 1) :
//    ũ_J  : coefficient "généralisé" porté par la particule J (l'inconnue)  [m]
//    û_I  = Σ_J Psi_J(X_I) ũ_J          1re moyenne  ->  û = P ũ           [m]
//    u_I  = Σ_K Psi_K(X_I) û_K          2e  moyenne  ->  u = P û = A ũ     [m]
//  avec  P_IJ = Psi_J(X_I)  et  A = P·P,  c.-à-d.
//    A_IK = Σ_J Psi_J(X_I) Psi_K(X_J)   (éq. 25 et 33 avec Psi~ = Psi).
//  u est le déplacement lissé des particules : c'est lui qui donne leur
//  position x = X + u. Passer de u à ũ demande de résoudre A ũ = u.
//  Astuce : comme A = P P, on résout DEUX fois avec P (P y = u, puis P ũ = y)
//  au lieu d'une fois avec A : P a ~4 fois moins de non-zéros que A.
//  Méthode par défaut : BiCGSTAB (itératif) sur P, avec un préconditionneur
//  diagonal. P est presque diagonale, la convergence est rapide (≈ 10
//  itérations par résolution) et il n'y a rien de coûteux à factoriser.
//  Mesures, barre de Taylor 3D (9027 particules) :
//    LU de A : 73 s de factorisation ; LU de P : 8.7 s ; BiCGSTAB sur P :
//    1 ms de préparation + 0.08 s par résolution.  (voir tests/test_smoothing.cpp)
//
//  Masse (éq. 48 à 50) : la masse diagonale "somme des lignes" vérifie
//    Aᵀ m_RS = m̄,   m̄_K = Σ_N rho0 V0_N Psi_K(X_N)  (= Pᵀ (rho0 V0)).
// =============================================================================
#include "Particles.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <vector>

class SmoothingOperator {
public:
  using SpMat = Eigen::SparseMatrix<double>; // stockage par colonnes (requis par SparseLU)

  enum class Method {
    LU_P = 0,       // LU creuse de P, deux résolutions (exact ; lent à factoriser en 3D)
    BiCGSTAB_P = 1, // itératif sur P (préconditionneur diagonal), deux résolutions (défaut)
    LU_A = 2,       // LU creuse de A directement (très lent en 3D : pour comparaison)
  };
  static const char* methodName(Method m);

  Method method = Method::BiCGSTAB_P;
  double iterTol = 1e-12;   // tolérance relative de chaque résolution BiCGSTAB avec P
  double refineTol = 1e-13; // résidu relatif visé sur le système complet (raffinement)

  SpMat P;  // P_IJ = Psi_J(X_I)        (N x N, ~ voisins par ligne)
  SpMat A;  // A = P P                  (N x N, ~ voisins des voisins par ligne)
  SpMat AT; // Aᵀ
  SpMat PT; // Pᵀ, gardée pour BiCGSTAB transposé

  // Temps mesurés [ms]
  double tBuild = 0, tFactor = 0, tSolve = 0;
  int lastIterations = 0; // itérations BiCGSTAB de la dernière résolution (somme des 2)
  bool ok = false;        // factorisation réussie ?

  // Construit P et A depuis p.psi (calculé à l'étape 1), puis prépare le solveur
  void build(const ParticleSet& p);
  // (Re)prépare le solveur (factorisation LU ou préconditionneur) avec la méthode courante
  bool factorize();

  int size() const { return static_cast<int>(A.rows()); }
  double nnzPerRowP() const { return size() ? double(P.nonZeros()) / size() : 0; }
  double nnzPerRowA() const { return size() ? double(A.nonZeros()) / size() : 0; }

  // Résolutions : A x = b et Aᵀ x = b
  Eigen::VectorXd solveA(const Eigen::VectorXd& b);
  Eigen::VectorXd solveAT(const Eigen::VectorXd& b);
  // Même chose composante par composante pour un champ vectoriel (une valeur Vec par particule)
  std::vector<Vec> solveA(const std::vector<Vec>& b);
  std::vector<Vec> solveAT(const std::vector<Vec>& b);

  // Applications directes (pas de résolution) : P f et A f
  std::vector<Vec> applyP(const std::vector<Vec>& f) const;
  std::vector<Vec> applyA(const std::vector<Vec>& f) const;

private:
  Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> luP_, luA_;
  Eigen::BiCGSTAB<SpMat, Eigen::DiagonalPreconditioner<double>> itP_, itPT_;
};

// Champs vectoriels <-> matrices N x DIM (une colonne par composante)
Eigen::MatrixXd toColumns(const std::vector<Vec>& f);
std::vector<Vec> fromColumns(const Eigen::MatrixXd& M);

// Masse diagonale de SPG : résout Aᵀ m_RS = Pᵀ (rho V0) et range le résultat
// dans p.mRS [kg]. Renvoie false si la résolution a échoué.
bool computeLumpedMass(ParticleSet& p, SmoothingOperator& S);
