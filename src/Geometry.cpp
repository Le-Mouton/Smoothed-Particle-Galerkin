#include "Geometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <random>

const char* shapeName(Shape s) {
  switch (s) {
  case Shape::Box: return DIM == 3 ? "Boite" : "Rectangle";
  case Shape::Cylinder: return DIM == 3 ? "Cylindre" : "Disque";
  case Shape::TaylorBar: return "Barre de Taylor";
  }
  return "?";
}

namespace {

// Boîte englobante de la forme + test "le point est-il dans la forme ?"
struct ShapeTest {
  Vec lo, hi; // coins de la boîte englobante
  const GeometryParams& g;

  explicit ShapeTest(const GeometryParams& gp) : g(gp) {
    if (g.shape == Shape::Box) {
      lo.setZero();
      hi[0] = g.Lx;
      hi[1] = g.Ly;
      if constexpr (DIM == 3) hi[2] = g.Lz;
    } else if (g.shape == Shape::Cylinder && DIM == 2) {
      lo.setConstant(-g.R); // disque centré en 0
      hi.setConstant(g.R);
    } else {
      // cylindre 3D / barre de Taylor : section de rayon R, axe = dernier axe, de 0 à H
      lo.setConstant(-g.R);
      hi.setConstant(g.R);
      lo[DIM - 1] = 0.0;
      hi[DIM - 1] = g.H;
    }
  }

  bool inside(const Vec& p) const {
    if (g.shape == Shape::Box) return true; // toute la boîte englobante
    if (g.shape == Shape::Cylinder && DIM == 2) return p.squaredNorm() <= g.R * g.R;
    if constexpr (DIM == 3) {
      return p[0] * p[0] + p[1] * p[1] <= g.R * g.R; // distance à l'axe z
    } else {
      return true; // barre de Taylor 2D = rectangle [-R,R]x[0,H]
    }
  }
};

} // namespace

void generateParticles(const GeometryParams& g, double rho0, ParticleSet& p) {
  p.clear();
  if (g.dx <= 0.0) return;

  ShapeTest shape(g);

  // Nombre de cellules dans chaque direction (au moins 1)
  std::array<int, 3> cnt = {1, 1, 1};
  // espacement par axe : dx partout, sauf dzAxis (> 0) sur le dernier axe
  std::array<double, 3> h = {g.dx, g.dx, g.dx};
  if (g.dzAxis > 0) h[DIM - 1] = g.dzAxis;
  for (int d = 0; d < DIM; ++d)
    cnt[d] = std::max(1, static_cast<int>(std::lround((shape.hi[d] - shape.lo[d]) / h[d])));

  // On collecte d'abord les positions, puis on alloue l'ensemble.
  std::vector<Vec> pts;
  for (int k = 0; k < cnt[2]; ++k)
    for (int j = 0; j < cnt[1]; ++j)
      for (int i = 0; i < cnt[0]; ++i) {
        const std::array<int, 3> ijk = {i, j, k};
        Vec q;
        for (int d = 0; d < DIM; ++d) {
          // Si la longueur n'est pas un multiple de dx (ex. 2R/dx = 15.2), la
          // grille ne remplit pas exactement la boîte : on la centre (marge
          // égale des deux côtés) pour garder la symétrie de la pièce.
          const double margin = 0.5 * ((shape.hi[d] - shape.lo[d]) - cnt[d] * h[d]);
          q[d] = shape.lo[d] + margin + (ijk[d] + 0.5) * h[d]; // centre de la cellule
        }
        if (shape.inside(q)) pts.push_back(q);
      }

  const int n = static_cast<int>(pts.size());
  p.resize(n);
  p.dx = g.dx;
  const double V0 = std::pow(g.dx, DIM - 1) * h[DIM - 1];

  // Grille perturbée (option "Random grid") : chaque particule est décalée au
  // hasard de ±0.3 dx dans chaque direction. Graine fixe -> même nuage à
  // chaque génération (résultats reproductibles). Les particules du bord
  // peuvent sortir de la forme d'au plus 0.3 dx.
  std::mt19937 rng(12345);
  std::uniform_real_distribution<double> U(-0.3, 0.3);

  for (int i = 0; i < n; ++i) {
    p.X0[i] = pts[i]; // d'abord la position sur la grille...
    if (g.random)
      for (int k = 0; k < DIM; ++k) p.X0[i][k] += U(rng) * g.dx; // ...puis la perturbation
    p.x[i] = p.X0[i];
    p.V0[i] = V0;
    p.rho[i] = rho0;
    p.m[i] = rho0 * V0;
  }
}
