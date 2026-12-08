#include "Neighbors.hpp"

#include <algorithm>
#include <cmath>

void CellGrid::build(const std::vector<Vec>& pts, double hh) {
  h = hh;
  const int n = static_cast<int>(pts.size());

  // 1) Boîte englobante des points
  Vec lo = Vec::Constant(0.0), hi = Vec::Constant(0.0);
  if (n > 0) {
    lo = pts[0];
    hi = pts[0];
    for (const Vec& q : pts) {
      lo = lo.cwiseMin(q);
      hi = hi.cwiseMax(q);
    }
  }
  for (int d = 0; d < 3; ++d) {
    origin[d] = (d < DIM) ? lo[d] : 0.0;
    dims[d] = (d < DIM) ? static_cast<int>(std::floor((hi[d] - lo[d]) / h)) + 1 : 1;
  }
  const int ncell = dims[0] * dims[1] * dims[2];

  // 2) Tri par comptage : on compte les particules par cellule...
  std::vector<int> cellOfParticle(n);
  cellStart.assign(ncell + 1, 0);
  for (int i = 0; i < n; ++i) {
    int c[3];
    cellOf(pts[i], c);
    cellOfParticle[i] = index(c[0], c[1], c[2]);
    cellStart[cellOfParticle[i] + 1]++;
  }
  // ... somme cumulée -> début de chaque cellule ...
  for (int c = 0; c < ncell; ++c) cellStart[c + 1] += cellStart[c];
  // ... puis on range les indices.
  sorted.assign(n, -1);
  std::vector<int> fill(cellStart.begin(), cellStart.end() - 1);
  for (int i = 0; i < n; ++i) sorted[fill[cellOfParticle[i]]++] = i;
}

void CellGrid::cellOf(const Vec& p, int c[3]) const {
  for (int d = 0; d < 3; ++d) {
    if (d >= DIM) {
      c[d] = 0;
      continue;
    }
    const int v = static_cast<int>(std::floor((p[d] - origin[d]) / h));
    c[d] = std::clamp(v, 0, dims[d] - 1);
  }
}

void buildNeighbors(ParticleSet& p, double radius) {
  const int n = p.size();
  const double r2 = radius * radius;

  CellGrid grid;
  grid.build(p.X0, radius);

  // Passe 1 : on compte les voisins de chaque particule (en parallèle).
  // On part de 1 : la particule elle-même fait partie de sa liste.
  std::vector<int> count(n, 1);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < n; ++i) {
    int c = 1;
    grid.forEachNear(p.X0[i], [&](int j) {
      if (j != i && (p.X0[j] - p.X0[i]).squaredNorm() <= r2) ++c;
    });
    count[i] = c;
  }

  // Somme cumulée -> tableau off
  p.off.assign(n + 1, 0);
  for (int i = 0; i < n; ++i) p.off[i + 1] = p.off[i] + count[i];
  p.nbr.assign(p.off[n], -1);
  p.alive.assign(p.off[n], 1); // tous les liens sont actifs au départ

  // Passe 2 : on remplit la liste (chaque particule écrit dans sa propre zone)
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < n; ++i) {
    int w = p.off[i];
    p.nbr[w++] = i; // la particule elle-même en premier
    grid.forEachNear(p.X0[i], [&](int j) {
      if (j != i && (p.X0[j] - p.X0[i]).squaredNorm() <= r2) p.nbr[w++] = j;
    });
    std::sort(p.nbr.begin() + p.off[i] + 1, p.nbr.begin() + p.off[i + 1]); // ordre reproductible
  }
}
