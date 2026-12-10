#pragma once
// =============================================================================
//  Cases.hpp — les cas de référence du solveur (un par étape illustrée)
//
//  Chaque fonction part d'un CaseParams PAR DÉFAUT et ne règle que ce qui
//  concerne son cas. Ce sont les cas LIVRÉS : ils sont écrits dans cases/
//  (spg show), et test_cases vérifie que fichiers et code restent identiques.
//  Aussi utilisés par les tests (test_cases, test_stability).
// =============================================================================
#include "CaseParams.hpp"

#include <vector>

// Étape 4 : onde élastique dans une barre encastrée (Wu et al. 2020 §4.1),
// solution exacte en série de Fourier ; c = 1 m/s, période 40 s.
CaseParams caseOndeBarre();

// Étape 6 : barre de Taylor (Pan 2019 §4.3 ; Johnson & Cook 1983).
//   cuivre OFHC 190 m/s, 25.4 x 7.6 mm (aluminium : 6061-T6, 373 m/s,
//   23.46 x 7.82 mm). plastic = false : version élastique (la barre rebondit).
CaseParams caseTaylor(bool plastic = true, bool aluminium = false);

// Étape 7a : Taylor cuivre avec frottement au mur (μ = 0.1) et EOS Mie-Grüneisen
CaseParams caseTaylorFrottementEos();

// Étape 7b : éprouvette en traction (cuivre, 20 x 4 mm, mors à ±10 m/s),
// rupture par liens FS 0.4 / STRETCH 1.2
CaseParams caseTraction();

// Étape 7c : diffusion 1D dans une barre de cuivre isolée (conduction seule),
// T = 300 + 100 cos(π x / L) au départ ; solution exacte
CaseParams caseDiffusion();

// Étape 7b : coupe orthogonale simplifiée (2D seulement ; outil plan à 0°,
// 20 m/s, épaisseur coupée 1 mm, μ = 0.5, FS 0.4)
CaseParams caseCoupe(double dx = 0.2e-3, double v = 20.0, double travel = 8e-3);

// Tous les cas disponibles dans cette dimension (dans l'ordre des étapes)
// Étapes 1 à 3 (analyses, Analyses.hpp) et 5 (grandes transformations)
CaseParams caseFonctionsForme();
CaseParams caseLissage();
CaseParams casePatchTest();
CaseParams casePoutre();   // 2D
CaseParams caseSpectre();
CaseParams caseRotation();
CaseParams caseBarreTiree();

std::vector<CaseParams> allCases();
