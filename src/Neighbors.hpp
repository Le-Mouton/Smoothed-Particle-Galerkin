#pragma once
// =============================================================================
//  Neighbors.hpp — recherche des voisins
//
//  Chaque particule interagit avec les particules situées à moins de
//  a = d * dx (rayon du support, d ≈ 1.5 à 2). Tester toutes les paires
//  coûterait n² opérations ; on range donc les particules dans une grille de
//  cellules de côté a : les voisins d'une particule sont forcément dans sa
//  cellule ou dans les cellules adjacentes (3x3 en 2D, 3x3x3 en 3D).
// =============================================================================
#include "Particles.hpp"

struct CellGrid {
  double h = 1.0;                 // côté d'une cellule [m]
  double origin[3] = {0, 0, 0};   // coin inférieur de la grille [m]
  int dims[3] = {1, 1, 1};        // nombre de cellules par direction
  std::vector<int> cellStart;     // particules de la cellule c : sorted[cellStart[c] .. cellStart[c+1]-1]
  std::vector<int> sorted;        // indices de particules triés par cellule

  // Range les points dans des cellules de côté h
  void build(const std::vector<Vec>& pts, double h);

  // Coordonnées entières (i,j,k) de la cellule contenant p (k = 0 en 2D)
  void cellOf(const Vec& p, int c[3]) const;
  int index(int i, int j, int k) const { return (k * dims[1] + j) * dims[0] + i; }

  // Appelle f(j) pour chaque particule j des cellules voisines de p
  template <class F> void forEachNear(const Vec& p, F&& f) const {
    int c[3];
    cellOf(p, c);
    const int kr = (DIM == 3) ? 1 : 0; // en 2D on ne parcourt pas z
    for (int dk = -kr; dk <= kr; ++dk)
      for (int dj = -1; dj <= 1; ++dj)
        for (int di = -1; di <= 1; ++di) {
          const int i = c[0] + di, j = c[1] + dj, k = c[2] + dk;
          if (i < 0 || j < 0 || k < 0 || i >= dims[0] || j >= dims[1] || k >= dims[2]) continue;
          const int cell = index(i, j, k);
          for (int s = cellStart[cell]; s < cellStart[cell + 1]; ++s) f(sorted[s]);
        }
  }
};

// Construit la liste CSR des voisins (p.off, p.nbr, p.alive) à partir des
// positions de référence X0 (approche lagrangienne totale : la liste ne change
// pas pendant le calcul). radius = a = d * dx. Chaque particule est placée en
// tête de sa propre liste (nbr[off[i]] == i), puis ses voisins par indice croissant.
void buildNeighbors(ParticleSet& p, double radius);
