#pragma once
// =============================================================================
//  VCI.hpp — Variationally Consistent Integration (Chen, Hillman, Rüter 2013,
//  Int. J. Numer. Meth. Engng 95:387-418), étape 4, OPTION (désactivée par défaut)
//
//  Problème (vu à l'étape 3) : l'intégration nodale directe (DNI) remplace
//  ∫ ∇Ψ_I dΩ par Σ_K ∇Ψ_I(X_K) V_K. Le théorème de la divergence impose
//      ∫_Ω ∇Ψ_I dΩ = ∫_Γ Ψ_I n dΓ                      ("contrainte d'intégration")
//  et la somme discrète ne la respecte pas (surtout sur grille perturbée) :
//  une contrainte uniforme produit alors des forces parasites -> patch test raté.
//
//  Correction VCI (forme la plus simple, "ordre 1", constante par fonction) :
//      ∇̂Ψ_I(X_K) = ∇Ψ_I(X_K) + ξ_I        pour K dans le support de I
//  avec ξ_I choisi pour que la version discrète soit EXACTE :
//      Σ_K ∇̂Ψ_I(X_K) V_K = Σ_{K ∈ bord} Ψ_I(X_K) n_K S_K
//  =>  ξ_I = ( Σ_K Ψ_I(X_K) n_K S_K − Σ_K ∇Ψ_I(X_K) V_K ) / Σ_{K ∈ supp I} V_K
//
//  On ne corrige que les fonctions TEST (celles qui donnent les forces) :
//  méthode de Petrov-Galerkin. Les déformations sont calculées avec ∇Ψ non
//  corrigé (fonctions d'essai), qui reproduit exactement un champ linéaire.
//  Conséquence : la matrice de rigidité n'est plus symétrique, et Σ_I ∇̂Ψ_I ≠ 0,
//  donc la quantité de mouvement n'est plus conservée EXACTEMENT (écart petit,
//  mesuré dans test_dynamics).
// =============================================================================
#include "Particles.hpp"

#include <vector>

// Normale extérieure × aire tributaire de bord n_K S_K pour chaque particule K
// (vecteur nul à l'intérieur). [m^(DIM-1)] × normale unitaire.
// Exact pour une grille de NOEUDS remplissant la boîte [lo, hi] (makeNodeGrid) :
// une particule de coin cumule les contributions de ses deux (trois) faces.
std::vector<Vec> boundaryNormalsBox(const ParticleSet& p, const Vec& lo, const Vec& hi);

// Estimation pour une géométrie quelconque (particules au CENTRE de cellules
// dx^DIM, comme generateParticles) : une particule est au bord si le barycentre
// de ses voisins est décalé (le nuage est "coupé" d'un côté) ; n = −décalage
// normalisé, S = dx^(DIM-1). Approximatif (coins, surfaces courbes).
std::vector<Vec> boundaryNormalsEstimate(const ParticleSet& p);

// Gradients test corrigés, alignés sur p.nbr / p.dpsi (même convention :
// grad[e] = ∇̂Ψ_{nbr[e]}(X_owner)). nS : sortie d'une des fonctions ci-dessus.
// maxResidual (facultatif) : max_I |Σ_K ∇̂Ψ_I V_K − Σ_K Ψ_I n_K S_K| après
// correction (doit être ~1e-15, vérification).
std::vector<Vec> computeVCIGradients(const ParticleSet& p, const std::vector<Vec>& nS,
                                     double* maxResidual = nullptr);

// Défaut de la contrainte d'intégration SANS correction, sans dimension :
// max_I |Σ_K ∇Ψ_I(X_K) V_K − Σ_K Ψ_I(X_K) n_K S_K| × dx / dx^DIM
double integrationDefect(const ParticleSet& p, const std::vector<Vec>& nS,
                         const std::vector<Vec>* grad = nullptr);
