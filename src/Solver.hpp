#pragma once
// =============================================================================
//  Solver.hpp — boucle de calcul
//
//  ATTENTION : step() est pour l'instant un PLACEHOLDER (bouche-trou).
//  Il fait seulement bouger les particules (gravité, vitesse initiale,
//  conditions limites, mur rigide) pour tester l'interface et l'export.
//  Le schéma SPG (fonctions de forme lissées, forces internes, Johnson-Cook,
//  rupture par liens) reste à écrire : voir les "TODO SPG" dans Solver.cpp.
// =============================================================================
#include "Material.hpp"
#include "Particles.hpp"
#include "RKShape.hpp"
#include "Smoothing.hpp"

class Solver {
public:
  ParticleSet p; // les particules
  Material mat;  // le matériau (un seul pour l'instant)

  RKStats rk;   // bilan des fonctions de forme RK (rempli par init())
  SmoothingOperator smooth; // lissage SPG : P, A = P P et sa factorisation (étape 2)

  double time = 0.0;  // temps physique simulé [s]
  long stepCount = 0; // nombre de pas effectués

  double supportFactor = 1.5;      // d : rayon du support a = d * dx  [-]
  Vec gravity = Vec::Zero();       // accélération de pesanteur [m/s²]

  // Mur rigide (plan) : empêche les particules de passer sous coord[axis] = pos
  bool wallEnabled = false;
  int wallAxis = DIM - 1;
  double wallPos = 0.0; // [m]

  // À appeler après avoir généré les particules : voisins, remise à zéro du temps
  void init();

  // Avance d'un pas de temps dt [s] (schéma explicite)
  void step(double dt);

  double supportRadius() const { return supportFactor * p.dx; } // a [m]

  // Pas de temps critique estimé (condition CFL) : dx / c  [s]
  double criticalTimeStep() const;
};
