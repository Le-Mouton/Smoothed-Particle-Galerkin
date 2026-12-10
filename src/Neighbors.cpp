#include "Neighbors.hpp"
#include "Kernel.hpp"

#include <algorithm>
#include <cmath>

void CellGrid::build(const std::vector<Vec>& pts, double hh) {
  h = hh;
  const int n = static_cast<int>(pts.size());

  // 1) Boîte englobante des points (positions non finies ignorées : calcul divergé)
  Vec lo = Vec::Constant(0.0), hi = Vec::Constant(0.0);
  bool first = true;
  for (const Vec& q : pts) {
    if (!q.allFinite()) continue;
    if (first) lo = hi = q, first = false;
    lo = lo.cwiseMin(q);
    hi = hi.cwiseMax(q);
  }
  // Nombre de cellules borné : si des particules partent très loin (calcul qui
  // explose), une grille de côté h aurait des milliards de cellules (plantage
  // « length_error » de l'interface, décembre 2026). On agrandit alors les
  // cellules : la recherche reste exacte (côté >= rayon), seulement plus lente.
  if (!(h > 0) || !std::isfinite(h)) h = 1.0;
  const double maxCells = 8.0 * std::max(n, 1) + 64;
  for (int it = 0; it < 200; ++it) {
    double total = 1;
    for (int d = 0; d < DIM; ++d) total *= std::floor((hi[d] - lo[d]) / h) + 1;
    if (total <= maxCells) break;
    h *= 2;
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
    const double f = std::floor((p[d] - origin[d]) / h);
    c[d] = std::isfinite(f) ? static_cast<int>(std::clamp(f, 0.0, double(dims[d] - 1))) : 0;
  }
}

void buildNeighbors(ParticleSet& p, double radius) {
  const int n = p.size();

  // Positions de référence du noyau (X0, ou Xr après un recalcul, étape 5) et
  // rayon propre à chaque particule si p.supp est rempli (radius = le plus grand)
  const std::vector<Vec>& XR = p.refPos();
  if (!p.supp.empty())
    for (double r : p.supp) radius = std::max(radius, r);
  CellGrid grid;
  grid.build(XR, radius * kernel::maxAxisScale()); // support anisotrope : plus grand demi-axe

  // Passe 1 : on compte les voisins de chaque particule (en parallèle).
  // On part de 1 : la particule elle-même fait partie de sa liste.
  std::vector<int> count(n, 1);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < n; ++i) {
    int c = 1;
    const double ri = p.supportOf(i, radius);
    grid.forEachNear(XR[i], [&](int j) {
      if (j != i && kernel::inSupport(XR[j] - XR[i], ri)) ++c;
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
    const double ri = p.supportOf(i, radius);
    grid.forEachNear(XR[i], [&](int j) {
      if (j != i && kernel::inSupport(XR[j] - XR[i], ri)) p.nbr[w++] = j;
    });
    std::sort(p.nbr.begin() + p.off[i] + 1, p.nbr.begin() + p.off[i + 1]); // ordre reproductible
  }
}
