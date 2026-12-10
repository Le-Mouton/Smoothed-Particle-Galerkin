#pragma once
// =============================================================================
//  Analyses.hpp — les contrôles des étapes 1 à 3 comme « analyses » d'un cas
//  ([simulation] analyse = ..., voir CaseParams.hpp et la fiche 08 § 10)
//
//    fonctions_forme  (étape 1) : reproduction des fonctions de forme RK sur le
//                     nuage du cas (Σ Psi = 1, Σ Psi X = X, gradients)
//    lissage          (étape 2) : A 1 = 1, A X = X, masse m_RS, effet lissant
//                     (sinus conservé, damier atténué) sur le nuage du cas
//    patch_test       (étape 3) : élasticité statique, u = u0 + G X imposé au bord
//                     d'une grille de noeuds de la boîte du cas ; erreur sur u, σ
//    poutre           (étape 3, 2D) : poutre console de Timoshenko, L = 4 D
//    spectre          (étape 3) : modes propres du carré (cube) libre, DNI et SPG :
//                     modes nuls en trop, coût du damier
//  Les trois dernières utilisent une grille de NOEUDS (particules sur le bord),
//  construite à partir de [geometrie] (boîte Lx, Ly, Lz, dx, grille perturbée),
//  du matériau (E, nu) et de [methode] (d ; schema DNI -> formulation DNI,
//  MC-SPG -> formulation SPG de l'article).
// =============================================================================
#include "Run.hpp"

class Solver;

// Lance l'analyse c.run.analysis (≠ dynamique) et renvoie ses mesures.
// s : le solveur construit par buildSolver(c, s) (nuage du cas, RK, lissage).
// tables : reçoit les tableaux pour les figures (particules, spectre...)
std::vector<Measure> runAnalysis(const CaseParams& c, Solver& s, std::vector<Table>* tables = nullptr);
