#pragma once
// =============================================================================
//  Regions.hpp — régions nommées, fonctions du temps, surface libre
//  (outils, phase 1 : docs/plan_outils_CL.md ; fiche docs/etapes/09_regions_CL_CI.md)
//
//  Une RÉGION est un ensemble de particules, choisi une fois pour toutes sur
//  les positions de RÉFÉRENCE X0 (avant toute déformation) : une boîte, un
//  cylindre, une sphère, un demi-espace, la surface libre de la pièce, une
//  tranche (les anciennes CL)… et leurs combinaisons (et / ou / sauf).
//
//  Une FONCTION DU TEMPS f(t) (sans unité) multiplie la valeur d'une condition
//  limite : constante, rampe (1 − cos ou linéaire), table interpolée, sinus.
//
//  La SURFACE LIBRE est détectée par le « déficit de moment » : à l'intérieur
//  de la matière, les voisins entourent la particule de tous côtés et leur
//  barycentre (pondéré) est la particule elle-même ; sur le bord, il manque
//  des voisins d'un côté et le barycentre se décale vers l'intérieur. Ce
//  décalage donne la normale sortante n et, après étalonnage sur un réseau
//  régulier, l'aire A associée à la particule (vecteur aire a = A n).
// =============================================================================
#include "Particles.hpp"

#include <string>
#include <vector>

// -----------------------------------------------------------------------------
// Fonctions du temps
// -----------------------------------------------------------------------------
enum class FuncKind { Constant, Ramp, Table, Sine };

struct TimeFunction {
  std::string name;
  FuncKind kind = FuncKind::Constant;
  double value = 1.0;              // constante : f = value
  double duration = 0.0;           // rampe : 0 -> 1 en duration [s] (puis 1)
  bool linear = false;             // rampe linéaire (sinon 1 − cos, comme t_rampe)
  std::vector<double> t, f;        // table : instants [s] croissants et valeurs
  double amp = 1.0, freq = 0.0, phase = 0.0, offset = 0.0; // sinus : offset + amp sin(2π freq t + phase)

  double eval(double time) const;  // f(t) [-]
};

// -----------------------------------------------------------------------------
// Régions
// -----------------------------------------------------------------------------
enum class RegionShape { All, Box, Cylinder, Sphere, HalfSpace, FreeSurface, Slab };

struct Region {
  std::string name;
  RegionShape shape = RegionShape::Box;
  Vec lo = Vec::Zero(), hi = Vec::Zero();     // boîte : coins [m]
  Vec center = Vec::Zero();                   // cylindre (centre de l'axe), sphère [m]
  double radius = 0.0;                        // [m]
  int axis = DIM - 1;                         // cylindre : axe (en 2D : un cylindre = un disque, axe ignoré)
  double height = 0.0;                        // cylindre : longueur (0 : infinie) [m]
  Vec point = Vec::Zero(), normal = Vec::UnitX(); // demi-espace : (X − point)·normal >= 0
  double threshold = 0.5;                     // surface libre : seuil sur |a| / dx^(DIM−1)
  // tranche (anciennes CL [[conditions.cl]] sans region) : X0[axis] < min + tol ou > max − tol
  int slabSide = 0;
  double slabTol = 0.0;   // [m] (> 0), en nombre de dx (< 0), une couche (0)
  // combinaisons, appliquées dans cet ordre : (forme ∪ ou) ∩ et \ sauf
  std::vector<std::string> orR, andR, notR;
};

// Vecteur aire de chaque particule de la surface libre : a_i = A_i n_i [m^(DIM−1)]
// (n sortante ; 0 à l'intérieur). Calculé sur X0.
std::vector<Vec> surfaceAreaVectors(const ParticleSet& p);

// Particules de la région `name` parmi `regions` (combinaisons comprises).
// `areas` : vecteurs aire (surfaceAreaVectors), calculés si vide et nécessaire.
// Renvoie false (et err) si la région est inconnue ou si les combinaisons bouclent.
bool selectRegion(const std::vector<Region>& regions, const std::string& name, const ParticleSet& p,
                  std::vector<Vec>& areas, std::vector<char>& sel, std::string& err);

const Region* findRegion(const std::vector<Region>& regions, const std::string& name);
const TimeFunction* findFunction(const std::vector<TimeFunction>& fs, const std::string& name);
