// =============================================================================
//  Regions.cpp — régions nommées, fonctions du temps, surface libre
//  (voir Regions.hpp et la fiche docs/etapes/09_regions_CL_CI.md)
// =============================================================================
#include "Regions.hpp"
#include "Neighbors.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

// -----------------------------------------------------------------------------
double TimeFunction::eval(double time) const {
  switch (kind) {
  case FuncKind::Constant: return value;
  case FuncKind::Ramp: {
    if (duration <= 0.0 || time >= duration) return 1.0;
    if (time <= 0.0) return 0.0;
    const double s = time / duration;
    return linear ? s : 0.5 * (1.0 - std::cos(M_PI * s)); // même profil que t_rampe (rampFactor)
  }
  case FuncKind::Table: {
    if (t.empty() || f.size() != t.size()) return 0.0;
    if (time <= t.front()) return f.front(); // avant / après la table : valeur du bout
    if (time >= t.back()) return f.back();
    const size_t k = std::upper_bound(t.begin(), t.end(), time) - t.begin(); // t[k-1] <= time < t[k]
    const double s = (time - t[k - 1]) / (t[k] - t[k - 1]);
    return f[k - 1] + s * (f[k] - f[k - 1]);
  }
  case FuncKind::Sine: return offset + amp * std::sin(2.0 * M_PI * freq * time + phase);
  }
  return 1.0;
}

const Region* findRegion(const std::vector<Region>& regions, const std::string& name) {
  for (const Region& r : regions)
    if (r.name == name) return &r;
  return nullptr;
}

const TimeFunction* findFunction(const std::vector<TimeFunction>& fs, const std::string& name) {
  for (const TimeFunction& f : fs)
    if (f.name == name) return &f;
  return nullptr;
}

// -----------------------------------------------------------------------------
// Surface libre : déficit de moment
// -----------------------------------------------------------------------------
namespace {

// Poids de Wendland C2 de rayon h : w = (1 − q)^4 (1 + 4q), q = r/h (lisse, à support compact)
double wendland(double r, double h) {
  const double q = r / h;
  if (q >= 1.0) return 0.0;
  const double u = 1.0 - q;
  return u * u * u * u * (1.0 + 4.0 * q);
}

// Décalage du barycentre pondéré des voisins : m = Σ w (X_j − X_i) / Σ w
template <class Pts, class F> Vec momentDeficit(const Vec& Xi, const Pts& pts, double h, F forEach) {
  Vec s = Vec::Zero();
  double W = 0.0;
  forEach([&](int j) {
    const Vec d = pts[j] - Xi;
    const double w = wendland(d.norm(), h);
    s += w * d;
    W += w;
  });
  return W > 0 ? Vec(s / W) : Vec(Vec::Zero());
}

// Étalonnage : |m| pour une particule d'une face plane d'un réseau régulier
// de pas dx (centres à dx/2 du bord : une demi-grille, la particule sur la
// dernière couche). Dépend seulement de h/dx : calculé sur un petit réseau.
double flatFaceDeficit(double dx, double h) {
  std::vector<Vec> pts;
  const int R = int(std::ceil(h / dx)) + 1;
  const int kz = (DIM == 3) ? R : 0;
  for (int i = -R; i <= R; ++i)
    for (int j = -R; j <= 0; ++j) // demi-espace selon y (la face est y = 0)
      for (int k = -kz; k <= kz; ++k) {
        Vec X = Vec::Zero();
        X[0] = i * dx;
        X[1] = j * dx;
        if constexpr (DIM == 3) X[2] = k * dx;
        pts.push_back(X);
      }
  const Vec m = momentDeficit(Vec::Zero(), pts, h, [&](auto&& f) {
    for (int j = 0; j < (int)pts.size(); ++j) f(j);
  });
  return std::abs(m[1]);
}

} // namespace

std::vector<Vec> surfaceAreaVectors(const ParticleSet& p) {
  const int n = p.size();
  std::vector<Vec> a(n, Vec::Zero());
  if (n == 0 || p.dx <= 0) return a;
  const double dx = p.dx;
  const double h = 2.0 * dx; // deux couches de voisins : le déficit ne voit que le bord
  const double c0 = flatFaceDeficit(dx, h);
  const double A0 = std::pow(dx, DIM - 1); // aire d'une particule de face : dx (2D) ou dx² (3D)
  CellGrid grid;
  grid.build(p.X0, h);
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < n; ++i) {
    const Vec m = momentDeficit(p.X0[i], p.X0, h, [&](auto&& f) { grid.forEachNear(p.X0[i], f); });
    a[i] = -(A0 / c0) * m; // le barycentre est décalé vers l'intérieur : n = −m/|m|
  }
  return a;
}

// -----------------------------------------------------------------------------
// Sélection d'une région
// -----------------------------------------------------------------------------
namespace {

bool selectRec(const std::vector<Region>& regions, const std::string& name, const ParticleSet& p,
               std::vector<Vec>& areas, std::vector<char>& sel, std::string& err, int depth) {
  const int n = p.size();
  sel.assign(n, 0);
  if (depth > 20) {
    err = "region '" + name + "' : combinaisons qui bouclent (une region s'utilise elle-meme ?)";
    return false;
  }
  const Region* r = findRegion(regions, name);
  if (!r) {
    err = "region inconnue : '" + name + "'";
    return false;
  }
  // bornes de la pièce (tranches)
  Vec lo = Vec::Zero(), hi = Vec::Zero();
  if (n > 0) {
    lo = hi = p.X0[0];
    for (const Vec& X : p.X0) lo = lo.cwiseMin(X), hi = hi.cwiseMax(X);
  }
  const double A0 = std::pow(p.dx, DIM - 1);
  if (r->shape == RegionShape::FreeSurface && (int)areas.size() != n) areas = surfaceAreaVectors(p);
  for (int i = 0; i < n; ++i) {
    const Vec& X = p.X0[i];
    bool in = false;
    switch (r->shape) {
    case RegionShape::All: in = true; break;
    case RegionShape::Box: in = (X.array() >= r->lo.array()).all() && (X.array() <= r->hi.array()).all(); break;
    case RegionShape::Sphere: in = (X - r->center).norm() <= r->radius; break;
    case RegionShape::Cylinder: {
      Vec d = X - r->center;
      if constexpr (DIM == 3) {
        const double along = d[r->axis];
        d[r->axis] = 0.0;
        in = d.norm() <= r->radius && (r->height <= 0 || std::abs(along) <= 0.5 * r->height);
      } else {
        in = d.norm() <= r->radius; // 2D : disque
      }
      break;
    }
    case RegionShape::HalfSpace: in = (X - r->point).dot(r->normal) >= 0.0; break;
    case RegionShape::FreeSurface: in = areas[i].norm() >= r->threshold * A0; break;
    case RegionShape::Slab: {
      // slabTol > 0 : [m] ; < 0 : en nombre de dx ; 0 : une couche
      const double tol = r->slabTol > 0 ? r->slabTol : r->slabTol < 0 ? -r->slabTol * p.dx : 0.6 * p.dx;
      in = (r->slabSide == 0) ? (X[r->axis] < lo[r->axis] + tol) : (X[r->axis] > hi[r->axis] - tol);
      break;
    }
    }
    sel[i] = in;
  }
  std::vector<char> other;
  for (const std::string& o : r->orR) {
    if (!selectRec(regions, o, p, areas, other, err, depth + 1)) return false;
    for (int i = 0; i < n; ++i) sel[i] = sel[i] || other[i];
  }
  for (const std::string& o : r->andR) {
    if (!selectRec(regions, o, p, areas, other, err, depth + 1)) return false;
    for (int i = 0; i < n; ++i) sel[i] = sel[i] && other[i];
  }
  for (const std::string& o : r->notR) {
    if (!selectRec(regions, o, p, areas, other, err, depth + 1)) return false;
    for (int i = 0; i < n; ++i) sel[i] = sel[i] && !other[i];
  }
  return true;
}

} // namespace

bool selectRegion(const std::vector<Region>& regions, const std::string& name, const ParticleSet& p,
                  std::vector<Vec>& areas, std::vector<char>& sel, std::string& err) {
  return selectRec(regions, name, p, areas, sel, err, 0);
}
