// =============================================================================
//  Tools.cpp — distances signées des outils rigides (fiche 10 § 2)
// =============================================================================
#include "Tools.hpp"

#include <algorithm>
#include <cmath>

const char* toolShapeName(ToolShape s) {
  switch (s) {
  case ToolShape::Plane: return "plan";
  case ToolShape::Sphere: return "sphere";
  case ToolShape::Cylinder: return "cylindre";
  case ToolShape::FlatPunch: return "poincon";
  case ToolShape::Cone: return "cone";
  case ToolShape::Die: return "matrice";
  case ToolShape::Edge: return "arete";
  case ToolShape::Cutter: return "fraise";
  }
  return "plan";
}

void Tool::reset() {
  if (axis.norm() > 0) axis.normalize();
  else axis = Vec::UnitX();
  pos = pos0;
  angle = rotatesShape() ? angle0 * M_PI / 180.0 : 0.0;
  V.setZero();
  W = 0.0;
  impulse.setZero();
  angImpulse.setZero();
  work = loss = 0.0;
  force.setZero();
  contacts = fixes = 0;
  maxPenetration = 0.0;
}

namespace {

// Rectangle (r, z) de centre (cr, cz), demi-côtés (hr, hz), coins arrondis de rayon rb :
// distance signée 2D (négative dedans). Formule classique : on rétrécit le
// rectangle de rb, on prend la distance, on retire rb.
double roundBox(double r, double z, double cr, double cz, double hr, double hz, double rb) {
  rb = std::clamp(rb, 0.0, std::min(hr, hz));
  const double qx = std::abs(r - cr) - hr + rb, qz = std::abs(z - cz) - hz + rb;
  const double ox = std::max(qx, 0.0), oz = std::max(qz, 0.0);
  return std::sqrt(ox * ox + oz * oz) + std::min(std::max(qx, qz), 0.0) - rb;
}

// Triangle (r, z) : distance signée exacte (Inigo Quilez, sdTriangle)
double triangle(double px, double py, double ax, double ay, double bx, double by, double cx, double cy) {
  auto dot = [](double x1, double y1, double x2, double y2) { return x1 * x2 + y1 * y2; };
  const double e0x = bx - ax, e0y = by - ay, e1x = cx - bx, e1y = cy - by, e2x = ax - cx, e2y = ay - cy;
  const double v0x = px - ax, v0y = py - ay, v1x = px - bx, v1y = py - by, v2x = px - cx, v2y = py - cy;
  auto seg = [&](double vx, double vy, double ex, double ey, double& qx, double& qy) {
    const double t = std::clamp(dot(vx, vy, ex, ey) / dot(ex, ey, ex, ey), 0.0, 1.0);
    qx = vx - ex * t, qy = vy - ey * t;
  };
  double p0x, p0y, p1x, p1y, p2x, p2y;
  seg(v0x, v0y, e0x, e0y, p0x, p0y);
  seg(v1x, v1y, e1x, e1y, p1x, p1y);
  seg(v2x, v2y, e2x, e2y, p2x, p2y);
  const double s = (e0x * e2y - e0y * e2x) > 0 ? 1.0 : -1.0;
  const double d0 = dot(p0x, p0y, p0x, p0y), d1 = dot(p1x, p1y, p1x, p1y), d2 = dot(p2x, p2y, p2x, p2y);
  const double s0 = s * (v0x * e0y - v0y * e0x), s1 = s * (v1x * e1y - v1y * e1x), s2 = s * (v2x * e2y - v2y * e2x);
  const double d = std::min({d0, d1, d2});    // carré de la distance au bord le plus proche
  const double sg = std::min({s0, s1, s2});  // > 0 : dedans (du bon côté des trois arêtes)
  return sg > 0 ? -std::sqrt(d) : std::sqrt(d);
}

// Polygone convexe (sommets dans le sens trigonométrique) : distance signée
// exacte (Inigo Quilez, sdPolygon), négative dedans
double polygon(const double (*v)[2], int N, double px, double py) {
  double d = (px - v[0][0]) * (px - v[0][0]) + (py - v[0][1]) * (py - v[0][1]);
  double s = 1.0;
  for (int i = 0, j = N - 1; i < N; j = i, ++i) {
    const double ex = v[j][0] - v[i][0], ey = v[j][1] - v[i][1];
    const double wx = px - v[i][0], wy = py - v[i][1];
    const double t = std::clamp((wx * ex + wy * ey) / (ex * ex + ey * ey), 0.0, 1.0);
    const double bx = wx - ex * t, by = wy - ey * t;
    d = std::min(d, bx * bx + by * by);
    const bool c1 = py >= v[i][1], c2 = py < v[j][1], c3 = ex * wy > ey * wx;
    if ((c1 && c2 && c3) || (!c1 && !c2 && !c3)) s = -s;
  }
  return s * std::sqrt(d);
}

// Arête de coupe dans son plan (s, u) : s selon la vitesse de coupe (la matière
// non coupée est devant, s > 0), u vers le copeau ; pointe vive en (0, 0).
// Face de coupe : de la pointe vers le copeau, inclinée de γ vers l'arrière.
// Face de dépouille : de la pointe vers l'arrière, relevée de α.
// Le coin est un parallélogramme (longueurs Lr et Lc) dont TOUS les coins sont
// arrondis de rb : on le rétrécit de rb (côtés décalés vers l'intérieur), on
// prend la distance exacte au polygone rétréci, et on retire rb.
double edgeSdf(double s, double u, double gam, double alp, double Lr, double Lc, double rb) {
  const double dr[2] = {-std::sin(gam), std::cos(gam)};  // face de coupe
  const double dc[2] = {-std::cos(alp), std::sin(alp)};  // face de dépouille
  // sommets dans le sens trigonométrique : pointe, haut de la face de coupe, arrière, bout de la dépouille
  double v[4][2] = {{0, 0}, {Lr * dr[0], Lr * dr[1]}, {Lr * dr[0] + Lc * dc[0], Lr * dr[1] + Lc * dc[1]}, {Lc * dc[0], Lc * dc[1]}};
  if (rb > 0) {
    // côté k (v_k -> v_k+1) décalé de rb vers l'intérieur (normale intérieure à gauche) ;
    // nouveau sommet k = intersection des côtés k−1 et k
    double nx[4], ny[4], cst[4];
    for (int k = 0; k < 4; ++k) {
      const double ex = v[(k + 1) % 4][0] - v[k][0], ey = v[(k + 1) % 4][1] - v[k][1], L = std::hypot(ex, ey);
      nx[k] = -ey / L;
      ny[k] = ex / L;
      cst[k] = nx[k] * v[k][0] + ny[k] * v[k][1] + rb; // n·p = cst sur la ligne décalée
    }
    double w[4][2];
    for (int k = 0; k < 4; ++k) {
      const int a = (k + 3) % 4, b = k;
      const double det = nx[a] * ny[b] - ny[a] * nx[b];
      w[k][0] = (cst[a] * ny[b] - ny[a] * cst[b]) / det;
      w[k][1] = (nx[a] * cst[b] - cst[a] * nx[b]) / det;
    }
    return polygon(w, 4, s, u) - rb;
  }
  return polygon(v, 4, s, u);
}

} // namespace

// Repère orthonormé (p1, p2) d'un plan perpendiculaire à e (3D) : (p1, p2, e) direct
void planeFrame(const Vec& e, Vec& p1, Vec& p2) {
  p1 = Vec::Zero();
  p2 = Vec::Zero();
  if constexpr (DIM == 3) {
    const Eigen::Vector3d E(e[0], e[1], e[DIM - 1]);
    const Eigen::Vector3d a = std::abs(E[0]) < 0.9 ? Eigen::Vector3d::UnitX() : Eigen::Vector3d::UnitY();
    const Eigen::Vector3d u = (a - a.dot(E) * E).normalized(), w = E.cross(u);
    for (int d = 0; d < DIM; ++d) p1[d] = u[d], p2[d] = w[d];
  }
}

Vec edgeChipDir(const Tool& T) {
  Vec t = T.chipSide;
  if (t.norm() == 0) t = Vec::Zero(), t[DIM - 1] = 1.0;
  const Vec e = T.axis.normalized();
  return (t - t.dot(e) * e).normalized();
}

double Tool::reach() const {
  switch (shape) {
  case ToolShape::Cutter: return radius;
  case ToolShape::Edge: return std::max(length > 0 ? length : 1e-3, clearanceLength);
  default: return std::max({radius, innerRadius, length});
  }
}

double Tool::sdf(const Vec& x) const {
  const Vec d = x - pos;
  const double rb = edgeRadius;
  if (shape == ToolShape::Edge) {
    // repère (e, t) de l'arête ; en 2D la rotation propre la fait tourner autour de c
    Vec t = chipSide;
    if (t.norm() == 0) t = Vec::Zero(), t[DIM - 1] = 1.0;
    t = (t - t.dot(axis) * axis).normalized();
    Vec q = d;
    if (DIM == 2 && angle != 0.0) {
      const double ca = std::cos(angle), sa = std::sin(angle);
      q[0] = ca * d[0] + sa * d[1]; // rotation de −angle
      q[1] = -sa * d[0] + ca * d[1];
    }
    const double Lr = length > 0 ? length : 1e-3, Lc = clearanceLength > 0 ? clearanceLength : Lr;
    return edgeSdf(q.dot(axis), q.dot(t), rakeAngle * M_PI / 180, clearanceAngle * M_PI / 180, Lr, Lc, rb);
  }
  if (shape == ToolShape::Cutter) {
    // fraise : axe de rotation e (2D : hors du plan) ; coordonnées (a, b) dans le plan de coupe
    double a = d[0], b = d[1];
    if constexpr (DIM == 3) {
      Vec p1, p2;
      planeFrame(axis, p1, p2);
      a = d.dot(p1);
      b = d.dot(p2);
    }
    const double sg = omega < 0 ? -1.0 : 1.0; // sens de rotation : les dents « regardent » vers l'avant
    const double Lr = length > 0 ? length : 0.2 * radius, Lc = clearanceLength > 0 ? clearanceLength : 0.3 * Lr;
    double phi = std::hypot(a, b) - (radius - 0.7 * Lr); // noyau
    for (int k = 0; k < std::max(teeth, 1); ++k) {
      const double th = angle + 2 * M_PI * k / std::max(teeth, 1);
      const double cx = std::cos(th), cy = std::sin(th);
      const double ex = -sg * cy, ey = sg * cx;   // vitesse de coupe de la pointe (tangente)
      const double tx = -cx, ty = -cy;            // vers le copeau : vers le centre
      const double qa = a - radius * cx, qb = b - radius * cy;
      phi = std::min(phi, edgeSdf(qa * ex + qb * ey, qa * tx + qb * ty, rakeAngle * M_PI / 180,
                                  clearanceAngle * M_PI / 180, Lr, Lc, rb));
    }
    if constexpr (DIM == 3) {
      // 3D : la section ci-dessus, extrudée le long de l'axe sur z = d·e ∈ [−H, 0].
      // z = 0 : face de bout (plate, sans dents en bout) ; le corps est en arrière (−e).
      // Distance exacte d'une extrusion : on combine φ_section et la distance à la tranche.
      const double z = d.dot(axis), H = cutterHeight();
      const double dz = std::max(z, -H - z); // < 0 dans la tranche
      const double ox = std::max(phi, 0.0), oz = std::max(dz, 0.0);
      return std::min(std::max(phi, dz), 0.0) + std::sqrt(ox * ox + oz * oz);
    }
    return phi;
  }
  const double z = d.dot(axis);           // coordonnée selon l'axe [m]
  const double r = (d - z * axis).norm(); // distance à l'axe [m] (en 2D : |coordonnée latérale|)
  switch (shape) {
  case ToolShape::Plane: return z;
  case ToolShape::Sphere: return d.norm() - radius;
  case ToolShape::Cylinder:
    if (DIM == 2) return d.norm() - radius; // 2D : rouleau = disque (axe hors du plan)
    if (length <= 0) return r - radius;    // cylindre infini
    return roundBox(r, z, 0.0, 0.0, radius, 0.5 * length, edgeRadius);
  case ToolShape::FlatPunch: {
    // face plane en z = 0 (côté matière z > 0), corps de z = −L à 0, rayon R, bord arrondi r_b
    const double L = length > 0 ? length : 4.0 * radius;
    return roundBox(r, z, 0.0, -0.5 * L, radius, 0.5 * L, edgeRadius);
  }
  case ToolShape::Cone: {
    // pointe en c, corps derrière la pointe (z < 0) sur une longueur L
    const double L = length > 0 ? length : 4.0 * radius;
    const double w = L * std::tan(halfAngle * M_PI / 180.0);
    return triangle(r, z, 0.0, 0.0, w, -L, -w, -L);
  }
  case ToolShape::Die: {
    // plaque de z = −L à 0 (face d'appui z = 0, côté matière z > 0), trou de rayon R_i,
    // arête du trou arrondie r_b
    const double L = length > 0 ? length : 2.0 * innerRadius;
    const double Re = outerRadius > innerRadius ? outerRadius : innerRadius + std::max(1.0, 100.0 * innerRadius);
    return roundBox(r, z, 0.5 * (innerRadius + Re), -0.5 * L, 0.5 * (Re - innerRadius), 0.5 * L, edgeRadius);
  }
  }
  return z;
}

Vec Tool::normal(const Vec& x) const {
  if (shape == ToolShape::Plane) return axis;
  Vec g;
  for (int k = 0; k < DIM; ++k) {
    Vec a = x, b = x;
    a[k] += h;
    b[k] -= h;
    g[k] = (sdf(a) - sdf(b)) / (2 * h);
  }
  const double gn = g.norm();
  return gn > 0 ? Vec(g / gn) : axis;
}

Vec Tool::surfaceVelocity(const Vec& x) const {
  Vec v = V;
  if (W != 0.0) {
    const Vec d = x - pos;
    if constexpr (DIM == 2) {
      v[0] += -W * d[1]; // ω e_z × d
      v[1] += W * d[0];
    } else {
      const Eigen::Vector3d w = W * Eigen::Vector3d(axis[0], axis[1], axis[DIM - 1]);
      const Eigen::Vector3d dd(d[0], d[1], d[DIM - 1]);
      const Eigen::Vector3d c = w.cross(dd);
      for (int k = 0; k < DIM; ++k) v[k] += c[k];
    }
  }
  return v;
}
