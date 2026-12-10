#pragma once
// =============================================================================
//  RKShape.hpp — fonctions de forme à noyau reproduisant (RK, "Reproducing
//  Kernel"), ordre 1 (reproduction linéaire)
//
//  Idée : on veut approcher un champ u (ex. le déplacement) au point x par
//        u(x) ≈ Σ_J Psi_J(x) u_J        (somme sur les voisins J de x)
//  Le noyau brut phi ne suffit pas : près d'un bord les voisins sont tous du
//  même côté et Σ phi_J u_J est faux même pour un champ constant ou linéaire.
//  La "correction RK" multiplie phi par un petit polynôme choisi pour que
//  les champs constants ET linéaires soient reproduits exactement :
//        Σ_J Psi_J(x)        = 1      (partition de l'unité)
//        Σ_J Psi_J(x) X_J    = x      (reproduction linéaire)
//  C'est ce qu'on appelle la "consistance d'ordre 1".
//
//  Ici on n'évalue Psi qu'aux particules (intégration nodale directe) :
//  pour chaque particule K on calcule Psi_J(X_K) et grad Psi_J(X_K) pour tous
//  ses voisins J (elle-même comprise). Les résultats sont rangés dans
//  ParticleSet::psi / dpsi, alignés sur la liste CSR p.nbr.
// =============================================================================
#include "Particles.hpp"

#include <vector>

// Bilan de construction des fonctions de forme
// Les erreurs max sont calculées sur les particules NON dégénérées (pour
// celles-ci la reproduction linéaire doit être exacte à l'arrondi près) ; les
// particules dégénérées sont seulement comptées.
struct RKStats {
  int degenerate = 0;        // particules où M n'est pas inversible (repli de Shepard)
  double minRcond = 1.0;     // plus petit conditionnement inverse λmin/λmax de M
  double maxSumPsiErr = 0;   // max_K |Σ Psi_J - 1|
  double maxLinErr = 0;      // max_K |Σ Psi_J X_J - X_K| / dx
  double maxSumGradErr = 0;  // max_K |Σ grad Psi_J| * dx
  double maxGradLinErr = 0;  // max_K |Σ X_J ⊗ grad Psi_J - I|
};

// Évalue les fonctions de forme RK au point x à partir des positions des
// particules candidates XJ (celles dont le support peut contenir x).
//   psi[j]  = Psi_J(x)        [-]
//   dpsi[j] = grad Psi_J(x)   [1/m]
// Renvoie false si M est (quasi) singulière : on utilise alors le repli de
// Shepard Psi_J = phi_J / Σ phi (qui ne reproduit que les constantes) et
// grad Psi = 0. rcond (facultatif) reçoit λmin/λmax de M ; rcondMin = seuil
// de singularité (<= 0 : défaut 1e-10).
bool evalRK(const Vec& x, const std::vector<Vec>& XJ, double a, std::vector<double>& psi,
            std::vector<Vec>& dpsi, double* rcond = nullptr, double rcondMin = 0.0);

// Calcule p.psi et p.dpsi pour toutes les particules (en parallèle), en
// configuration de référence X0. a = rayon de support [m].
// strict (facultatif, étape 7b) : particules pour lesquelles on exige
// λmin/λmax > strictRcond, sinon repli de Shepard. Sert aux particules qui ont
// perdu des liens : avec quelques voisins presque alignés, M est presque
// singulière, ψ et ∇ψ deviennent énormes et le calcul diverge (fiche 07b §3).
RKStats computeRK(ParticleSet& p, double a, const std::vector<char>* strict = nullptr,
                  double strictRcond = 1e-3);

// Vérifie les conditions de reproduction et remplit les erreurs de RKStats.
// Si sumPsi / linErr ne sont pas nuls, y écrit les valeurs par particule
// (pour l'affichage) : Σ Psi_J et |Σ Psi_J X_J - X_K| / dx.
void checkRK(const ParticleSet& p, RKStats& s, std::vector<double>* sumPsi = nullptr,
             std::vector<double>* linErr = nullptr);

// Gradient d'un champ vectoriel f (une valeur par particule) en K :
//   grad f (K) = Σ_J f_J ⊗ grad Psi_J(X_K)  ->  (grad f)_rc = d f_r / d X_c
// Servira à l'étape 3 pour le gradient de déformation F = I + grad u.
Mat gradientAt(const ParticleSet& p, int K, const std::vector<Vec>& f);
