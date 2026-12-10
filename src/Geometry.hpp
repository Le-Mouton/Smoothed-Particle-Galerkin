#pragma once
// =============================================================================
//  Geometry.hpp — génération des particules sur une grille régulière
//
//  On découpe la forme en petits cubes (carrés en 2D) de côté dx ; une
//  particule est placée au centre de chaque cube qui tombe dans la forme.
//  Volume de chaque particule : V0 = dx^DIM ; masse : m = rho0 * V0.
//
//  Convention d'axes : l'axe "long" (axe du cylindre, de la barre) est le
//  DERNIER axe : z en 3D, y en 2D.
// =============================================================================
#include "Particles.hpp"

enum class Shape : int {
  Box = 0,       // boîte (3D) / rectangle (2D), coin en (0,0,0)
  Cylinder = 1,  // cylindre d'axe z posé sur z=0 (3D) / disque centré en 0 (2D)
  TaylorBar = 2, // barre de Taylor : cylindre posé sur z=0 (3D) /
                 // coupe axiale rectangulaire [-R,R] x [0,H] (2D)
};

struct GeometryParams {
  Shape shape = Shape::TaylorBar;
  double Lx = 10e-3, Ly = 10e-3, Lz = 10e-3; // dimensions de la boîte [m]
  double R = 3.8e-3;                         // rayon (cylindre, disque, barre) [m]
  double H = 25.4e-3;                        // hauteur du cylindre / longueur de la barre [m]
  double dx = 0.5e-3;                        // espacement des particules [m]
  double dzAxis = 0.0;                       // espacement selon le DERNIER axe si > 0 (grille anisotrope) [m]
  bool random = false;                       // vrai : grille perturbée de ±0.3 dx (graine fixe)
};


// Remplit p (efface son contenu) ; rho0 = masse volumique initiale [kg/m³]
void generateParticles(const GeometryParams& g, double rho0, ParticleSet& p);

const char* shapeName(Shape s);
