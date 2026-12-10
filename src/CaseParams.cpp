#include "CaseParams.hpp"

#include "Kernel.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>

void setDx(CaseParams& c, double d3, double d2) {
  c.dxFile = d3;
  c.dx2d = d2 > 0 ? d2 : 0.0;
  c.geom.dx = (DIM == 2 && d2 > 0) ? d2 : d3;
}

// Une tranche (ancienne CL) est une région « tranche » (fiche 09) : même sélection
Region slabRegion(const BCRule& r, double dx) {
  Region g;
  g.name = "tranche";
  g.shape = RegionShape::Slab;
  g.axis = r.axis;
  g.slabSide = r.side;
  g.slabTol = r.tolDx > 0 ? r.tolDx * dx : r.tol > 0 ? r.tol : 0.6 * dx; // défaut : une couche
  return g;
}

int applyBCRule(const BCRule& r, ParticleSet& p, std::vector<int>* ids) {
  if (p.size() == 0) return 0;
  std::vector<Vec> areas;
  std::vector<char> inSlab;
  std::string err;
  selectRegion({slabRegion(r, p.dx)}, "tranche", p, areas, inSlab, err);
  int count = 0;
  for (int i = 0; i < p.size(); ++i) {
    if (!inSlab[i]) continue;
    p.bcType[i] = static_cast<uint8_t>(r.kind);
    const Vec v0 = (r.kind == BC_VELOCITY) ? Vec(rampFactor(0.0, r.tRamp) * r.vel) : Vec(Vec::Zero());
    p.bcValue[i] = v0;
    if (r.kind != BC_FREE) p.v[i] = v0;
    if (ids) ids->push_back(i);
    ++count;
  }
  return count;
}

void applyKernelGlobals(const CaseParams& c) {
  // variables globales du noyau (Kernel.hpp) : TOUJOURS remises à leur valeur
  kernel::boxSupport() = c.method.boxSupport;
  kernel::axisScale() = Vec::Ones();
  if (c.geom.dzAxis > 0) kernel::axisScale()[DIM - 1] = c.geom.dzAxis / c.geom.dx;
}

void applySettings(const CaseParams& c, Solver& s) {
  const MethodParams& m = c.method;
  s.mat = c.mat;
  s.supportFactor = m.supportFactor;
  s.scheme = m.scheme;
  s.posUpdate = m.posUpdate;
  s.useVCI = m.useVCI;
  s.kin = m.kin;
  s.smStep = std::max(1, m.smStep);
  s.autoDt = m.autoDt;
  s.cflS = m.cflS;
  s.resetVelocity = m.resetVelocity;
  s.matchIterations = m.matchIterations;
  s.rateMeasure = m.rateMeasure;
  s.rateFilterTau = m.rateFilterTau;
  applyKernelGlobals(c);

  const PhysicsParams& ph = c.physics;
  s.bondFailure = ph.bondFailure;
  s.bondFS = ph.bondFS;
  s.bondStretch = ph.bondStretch;
  s.conduction = ph.conduction;
  s.thermalEvery = ph.thermalEvery;

  const ConditionsParams& b = c.bc;
  s.gravity = b.gravity;
  s.wallEnabled = b.wall;
  s.wallAxis = b.wallAxis;
  s.wallPos = b.wallPos;
  s.wallMu = b.wallMu;
  s.tool = b.tool;
  // outils rigides (fiche 10) : fonctions du temps résolues par leur nom
  s.tools = c.tools;
  for (Tool& T : s.tools) {
    if (const TimeFunction* f = findFunction(b.functions, T.func)) T.f = *f;
    else T.f = TimeFunction();
    if (const TimeFunction* f = findFunction(b.functions, T.funcRot)) T.fRot = *f;
    else T.fRot = TimeFunction();
    T.reset();
  }
}

// Garde-fou (fiche 11), après toutes les CL : outil dans la matière au départ
namespace {
void checkToolOverlap(Solver& s) {
  ParticleSet& p = s.p;
  // Garde-fou (fiche 11) : un outil qui CHEVAUCHE la matière au départ. Le contact
  // replace sur la surface, dès le premier pas, toute particule libre qui est dans
  // l'outil : le « trou » serait creusé instantanément, sans couper. On refuse de
  // lancer, avec le nombre de particules et un placement conseillé.
  for (const Tool& T : s.tools) {
    const double tol = 0.25 * p.dx; // une particule posée sur la surface (φ ≈ 0) est admise
    const double cut = T.depth > 0 ? T.depth : 1e30;
    int nIn = 0;
    double dmax = 0.0;
    Vec nsum = Vec::Zero();
    for (int i = 0; i < p.size(); ++i) {
      if (p.bcType[i] != BC_FREE && p.bcType[i] != BC_PARTIAL) continue; // l'outil n'agit pas sur elles
      const double phi = T.sdf(p.x[i]);
      if (phi >= -tol || phi < -cut) continue;
      ++nIn;
      dmax = std::max(dmax, -phi);
      nsum += T.normal(p.x[i]);
    }
    if (nIn == 0) continue;
    // reculer c0 à l'opposé de la normale moyenne (la normale sort de l'outil, vers la matière)
    const Vec nm = nsum.norm() > 0 ? Vec(nsum.normalized()) : Vec(-T.axis.normalized());
    // plus petit recul (par pas de dx/4) qui laisse toute la matière à plus de dx/2 de l'outil
    double back = dmax + 0.5 * p.dx;
    for (double t = 0.25 * p.dx; t < 2.0 * T.reach() + dmax + p.dx; t += 0.25 * p.dx) {
      Tool U = T;
      U.pos = T.pos0 - t * nm;
      bool clear = true;
      for (int i = 0; i < p.size() && clear; ++i)
        if (p.bcType[i] == BC_FREE || p.bcType[i] == BC_PARTIAL) clear = U.sdf(p.x[i]) >= 0.5 * p.dx;
      if (clear) {
        back = t;
        break;
      }
    }
    const Vec c1 = T.pos0 - back * nm;
    char buf[700], pos[120];
    if constexpr (DIM == 2) std::snprintf(pos, sizeof pos, "(%.4g, %.4g) mm", c1[0] * 1e3, c1[1] * 1e3);
    else std::snprintf(pos, sizeof pos, "(%.4g, %.4g, %.4g) mm", c1[0] * 1e3, c1[1] * 1e3, c1[DIM - 1] * 1e3);
    std::snprintf(buf, sizeof buf,
                  "CALCUL REFUSE : %d particules sont DANS l'outil '%s' des le depart (jusqu'a %.3g mm de "
                  "profondeur, tolerance dx/4). Le contact les chasserait au premier pas : le trou serait creuse "
                  "instantanement, sans couper. Placer l'outil hors de la matiere, avec un jeu de dx/2 : par "
                  "exemple position c0 = %s (reculee de %.3g mm). Ou, pour partir d'un avant-trou, cocher "
                  "\"pre-trou\" (pre_trou = true) : ces particules sont alors retirees a la generation.",
                  nIn, T.name.c_str(), dmax * 1e3, pos, back * 1e3);
    s.diverged = true;
    s.divergenceMessage = buf;
    break;
  }
}
} // namespace

void buildSolver(const CaseParams& c, Solver& s) {
  applySettings(c, s);
  s.initCancelled = false;
  if (!s.stage("particules")) return;
  // Symétrie (methode.symetrie) : on ajoute l'image miroir EXACTE de la
  // matière par rapport au plan du mur (particule par particule) ; la moitié
  // image part à la vitesse miroir. Le mur devient le plan de symétrie.
  const bool mirror = c.method.mirrorWall && c.bc.wall;
  const int wax = c.bc.wallAxis;
  if (mirror) {
    ParticleSet q;
    generateParticles(c.geom, c.mat.rho0, q);
    const int n = q.size();
    s.p.resize(2 * n);
    s.p.dx = q.dx;
    for (int i = 0; i < n; ++i)
      for (int k : {i, n + i}) {
        s.p.X0[k] = q.X0[i];
        if (k >= n) s.p.X0[k][wax] = 2 * c.bc.wallPos - q.X0[i][wax];
        s.p.x[k] = s.p.X0[k];
        s.p.V0[k] = q.V0[i];
        s.p.rho[k] = q.rho[i];
        s.p.m[k] = q.m[i];
      }
    s.wallEnabled = false; // le mur EST le plan de symétrie
  } else {
    generateParticles(c.geom, c.mat.rho0, s.p);
  }
  // geometrie.enlever (fiche 11) : on retire les particules des régions données
  // (ex. la matière déjà enlevée par la dent précédente d'une fraise), AVANT de
  // construire voisins et fonctions de forme : la pièce a la forme voulue dès le départ
  // [[outil]] pre_trou = true (fiche 11) : on retire de même les particules qui sont
  // DANS l'outil au départ (φ < 0) : on part d'un avant-trou à la forme de l'outil
  bool preHole = false;
  for (const Tool& T : s.tools) preHole = preHole || T.preHole;
  if (!c.removeRegions.empty() || preHole) {
    std::vector<Vec> areas;
    std::vector<char> drop(s.p.size(), 0);
    for (const Tool& T : s.tools)
      if (T.preHole)
        for (int i = 0; i < s.p.size(); ++i)
          if (T.sdf(s.p.x[i]) < 0.0) drop[i] = 1;
    for (const std::string& nm : c.removeRegions) {
      std::vector<char> sel;
      std::string err;
      if (!selectRegion(c.bc.regions, nm, s.p, areas, sel, err)) {
        s.warnings.push_back("geometrie.enlever : " + err);
        continue;
      }
      for (int i = 0; i < s.p.size(); ++i) drop[i] = drop[i] || sel[i];
    }
    ParticleSet q;
    int nk = 0;
    for (char d : drop) nk += !d;
    q.resize(nk);
    q.dx = s.p.dx;
    for (int i = 0, k = 0; i < s.p.size(); ++i)
      if (!drop[i]) {
        q.X0[k] = s.p.X0[i];
        q.x[k] = s.p.x[i];
        q.V0[k] = s.p.V0[i];
        q.rho[k] = s.p.rho[i];
        q.m[k] = s.p.m[i];
        ++k;
      }
    s.p = std::move(q);
  }
  s.init();
  if (s.initCancelled) return; // construction annulée (Solver::progress)
  ParticleSet& p = s.p;
  s.ramps.clear();
  std::vector<int> owner(p.size(), -1); // dernière condition qui pilote chaque particule
  for (size_t k = 0; k < c.bc.rules.size(); ++k) {
    std::vector<int> ids;
    applyBCRule(c.bc.rules[k], p, &ids);
    for (int i : ids) owner[i] = int(k);
  }
  for (size_t k = 0; k < c.bc.rules.size(); ++k) {
    const BCRule& r = c.bc.rules[k];
    if (r.kind != BC_VELOCITY || r.tRamp <= 0) continue;
    Solver::VelocityRamp ramp;
    ramp.vel = r.vel;
    ramp.tRamp = r.tRamp;
    for (int i = 0; i < p.size(); ++i)
      if (owner[i] == int(k)) ramp.ids.push_back(i);
    s.ramps.push_back(ramp);
  }
  for (int i = 0; i < p.size(); ++i)
    if (p.bcType[i] == BC_FREE) {
      p.v[i] = c.bc.v0;
      if (mirror && p.X0[i][wax] < c.bc.wallPos) p.v[i][wax] = -c.bc.v0[wax]; // moitié image
    }
  if (c.bc.omega != 0.0 && p.size() > 0) {
    // rotation de corps rigide autour du centre de la boîte englobante
    Vec lo = p.X0[0], hi = lo;
    for (const Vec& X : p.X0) {
      lo = lo.cwiseMin(X);
      hi = hi.cwiseMax(X);
    }
    const Vec ctr = 0.5 * (lo + hi);
    for (int i = 0; i < p.size(); ++i)
      if (p.bcType[i] == BC_FREE) {
        p.v[i][0] -= c.bc.omega * (p.X0[i][1] - ctr[1]);
        p.v[i][1] += c.bc.omega * (p.X0[i][0] - ctr[0]);
      }
  }
  const int ax = c.bc.v0LinearAxis;
  if (ax >= 0 && ax < DIM && p.size() > 0) {
    double lo = p.X0[0][ax], hi = lo;
    for (const Vec& X : p.X0) {
      lo = std::min(lo, X[ax]);
      hi = std::max(hi, X[ax]);
    }
    for (int i = 0; i < p.size(); ++i)
      if (p.bcType[i] == BC_FREE && hi > lo) p.v[i][ax] = c.bc.v0LinearAmp * (2 * (p.X0[i][ax] - lo) / (hi - lo) - 1);
  }
  // température initiale (appliquée par le solveur au 1er pas)
  s.initialT.clear();
  const int tax = c.bc.TcosAxis;
  if ((c.bc.T0 > 0 || (tax >= 0 && c.bc.TcosAmp != 0)) && p.size() > 0) {
    const double T0 = c.bc.T0 > 0 ? c.bc.T0 : c.mat.Troom;
    s.initialT.assign(p.size(), T0);
    if (tax >= 0 && tax < DIM) {
      double lo = p.X0[0][tax], hi = lo;
      for (const Vec& X : p.X0) {
        lo = std::min(lo, X[tax]);
        hi = std::max(hi, X[tax]);
      }
      const double L = hi - lo + p.dx; // longueur de matière (centres à dx/2 des bords)
      for (int i = 0; i < p.size(); ++i)
        s.initialT[i] += c.bc.TcosAmp * std::cos(M_PI * (p.X0[i][tax] - lo + 0.5 * p.dx) / L);
    }
  }
  applyRegionConditions(c, s); // fiche 09 : CL et CI par région (après tout le reste)
  checkToolOverlap(s);
}

// -----------------------------------------------------------------------------
// Fiche 09 : conditions limites et initiales par région. Appliquées dans
// l'ordre du fichier, APRÈS les tranches et les conditions initiales globales :
// la dernière condition qui touche une composante d'une particule l'emporte.
// -----------------------------------------------------------------------------
namespace {
TimeFunction functionOf(const CaseParams& c, const std::string& name) {
  if (const TimeFunction* f = findFunction(c.bc.functions, name)) return *f;
  return TimeFunction(); // pas de fonction : constante 1
}
} // namespace

std::vector<int> regionIds(const CaseParams& c, const std::string& name, const ParticleSet& p,
                           std::vector<Vec>& areas, std::string* err) {
  std::vector<char> sel;
  std::string e;
  std::vector<int> ids;
  if (!selectRegion(c.bc.regions, name, p, areas, sel, e)) {
    if (err) *err = e;
    return ids;
  }
  for (int i = 0; i < p.size(); ++i)
    if (sel[i]) ids.push_back(i);
  return ids;
}

void applyRegionConditions(const CaseParams& c, Solver& s) {
  s.drivers.clear();
  s.loads.clear();
  s.temps.clear();
  s.initialEpsp.clear();
  s.initialSigma.clear();
  s.hasInitialSigma.clear();
  ParticleSet& p = s.p;
  const int n = p.size();
  if (n == 0 || (c.bc.regionBCs.empty() && c.bc.regionICs.empty())) return;
  std::vector<Vec> areas; // vecteurs aire de la surface libre (calculés si besoin)
  const unsigned all = (1u << DIM) - 1;
  const double A0 = std::pow(p.dx, DIM - 1);
  auto initialT = [&]() -> std::vector<double>& {
    if ((int)s.initialT.size() != n) s.initialT.assign(n, c.mat.Troom);
    return s.initialT;
  };

  for (const RegionBC& b : c.bc.regionBCs) {
    std::string err;
    const std::vector<int> ids = regionIds(c, b.region, p, areas, &err);
    if (!err.empty()) {
      s.warnings.push_back("CL ignoree : " + err);
      continue;
    }
    const TimeFunction f = functionOf(c, b.func);
    switch (b.kind) {
    case RegionBCKind::Fixed:
    case RegionBCKind::Velocity:
    case RegionBCKind::Displacement: {
      const unsigned mask = b.mask & all;
      const bool fixed = b.kind == RegionBCKind::Fixed;
      Vec v0 = Vec::Zero(); // vitesse au départ
      if (b.kind == RegionBCKind::Velocity) v0 = b.value * f.eval(0.0);
      for (int i : ids) {
        if (mask == all && p.bcType[i] != BC_PARTIAL) {
          // toutes les composantes : encastrement / vitesse imposée classiques
          p.bcType[i] = fixed ? BC_FIXED : BC_VELOCITY;
          p.bcValue[i] = v0;
          p.v[i] = v0;
          continue;
        }
        // certaines composantes seulement : appui glissant (BC_PARTIAL)
        if (p.bcType[i] == BC_FIXED || p.bcType[i] == BC_VELOCITY) {
          p.bcMask[i] = uint8_t(all); // (était entièrement imposée : le reste le reste)
          if (p.bcType[i] == BC_FIXED) p.bcValue[i].setZero();
        } else if (p.bcType[i] == BC_FREE) {
          p.bcMask[i] = 0;
        }
        p.bcType[i] = BC_PARTIAL;
        p.bcMask[i] |= uint8_t(mask);
        for (int d = 0; d < DIM; ++d)
          if ((mask >> d) & 1) p.v[i][d] = p.bcValue[i][d] = v0[d];
      }
      // Garde-fou (fiche 10 § 1) : une CL en déplacement pilote des particules
      // DE LA PIÈCE ; elle n'a pas de contact. Si le chemin imposé dépasse la
      // moitié de la pièce, la zone pilotée va traverser la matière.
      if (!fixed && !ids.empty()) {
        Vec lo = p.X0[0], hi = p.X0[0];
        for (const Vec& X : p.X0) lo = lo.cwiseMin(X), hi = hi.cwiseMax(X);
        const int N = 2000;
        const double T = c.run.tFinal > 0 ? c.run.tFinal : 0.0;
        double path = 0.0; // max |f| (déplacement) ou ∫ |f| dt (vitesse)
        for (int k = 0; k <= N; ++k) {
          const double fk = std::abs(f.eval(T * k / N));
          path = b.kind == RegionBCKind::Displacement ? std::max(path, fk) : path + fk * T / N;
        }
        for (int d = 0; d < DIM; ++d)
          if (((mask >> d) & 1) && std::abs(b.value[d]) * path > 0.5 * (hi[d] - lo[d] + p.dx)) {
            char buf[400];
            std::snprintf(buf, sizeof buf,
                          "CL '%s' : la region pilotee se deplace de %.3g m selon %c, plus de la moitie de la piece "
                          "(%.3g m). Une CL en deplacement pilote des particules de la piece, sans contact : elle va "
                          "traverser la matiere. Pour pousser la matiere, utiliser un outil [[outil]] (fiche 10).",
                          b.region.c_str(), std::abs(b.value[d]) * path, "xyz"[d], hi[d] - lo[d] + p.dx);
            s.warnings.push_back(buf);
          }
      }
      if (!fixed) {
        Solver::BCDriver D;
        D.ids = ids;
        D.mask = mask;
        D.value = b.value;
        D.displacement = b.kind == RegionBCKind::Displacement;
        D.f = f;
        s.drivers.push_back(D);
      }
      break;
    }
    case RegionBCKind::Force: {
      // force totale répartie au prorata du volume : f_i = F V_i / Σ V
      double V = 0;
      for (int i : ids) V += p.V0[i];
      Solver::LoadDriver L;
      L.f = f;
      for (int i : ids) {
        L.ids.push_back(i);
        L.w.push_back(b.value * (V > 0 ? p.V0[i] / V : 0.0));
      }
      s.loads.push_back(L);
      break;
    }
    case RegionBCKind::Pressure: {
      // pression sur la surface libre : f_i = −p A_i n_i
      if ((int)areas.size() != n) areas = surfaceAreaVectors(p);
      Solver::LoadDriver L;
      L.f = f;
      Vec nd = b.normal;
      if (b.hasNormal && nd.norm() > 0) nd.normalize();
      for (int i : ids) {
        const double A = areas[i].norm();
        if (A < 0.5 * A0) continue; // pas sur la surface libre
        Vec w;
        if (b.hasNormal) {
          if (areas[i].dot(nd) < 0.5 * A) continue; // particule d'une autre face
          w = -b.scalar * (p.V0[i] / p.dx) * nd;    // aire tributaire V / dx, normale donnée
        } else {
          w = -b.scalar * areas[i];
        }
        L.ids.push_back(i);
        L.w.push_back(w);
      }
      if (L.ids.empty()) s.warnings.push_back("Pression sur '" + b.region + "' : aucune particule de surface libre");
      s.loads.push_back(L);
      break;
    }
    case RegionBCKind::Temperature: {
      Solver::TempDriver D;
      D.ids = ids;
      D.T = b.scalar;
      D.f = f;
      for (int i : ids) initialT()[i] = b.scalar * f.eval(0.0);
      s.temps.push_back(D);
      break;
    }
    }
  }

  for (const RegionIC& ic : c.bc.regionICs) {
    std::string err;
    const std::vector<int> ids = regionIds(c, ic.region, p, areas, &err);
    if (!err.empty()) {
      s.warnings.push_back("CI ignoree : " + err);
      continue;
    }
    for (int i : ids) {
      if (ic.setV)
        for (int d = 0; d < DIM; ++d)
          if (!p.imposed(i, d)) p.v[i][d] = ic.v[d];
      if (ic.T > 0) initialT()[i] = ic.T;
      if (ic.epsp >= 0) {
        if ((int)s.initialEpsp.size() != n) s.initialEpsp.assign(n, -1.0);
        s.initialEpsp[i] = ic.epsp;
      }
      if (ic.setSigma) {
        if ((int)s.initialSigma.size() != n) {
          s.initialSigma.assign(n, Eigen::Matrix3d::Zero());
          s.hasInitialSigma.assign(n, 0);
        }
        const auto& q = ic.sigma; // xx, yy, zz, yz, xz, xy
        Eigen::Matrix3d S;
        S << q[0], q[5], q[4], q[5], q[1], q[3], q[4], q[3], q[2];
        s.initialSigma[i] = S;
        s.hasInitialSigma[i] = 1;
      }
    }
  }
}

double manualTimeStep(const CaseParams& c, const Solver& s) { return c.method.dtFactor * s.criticalTimeStep(); }

const char* analysisName(Analysis a) {
  switch (a) {
  case Analysis::Dynamics: return "dynamique";
  case Analysis::ShapeFunctions: return "fonctions_forme";
  case Analysis::Smoothing: return "lissage";
  case Analysis::PatchTest: return "patch_test";
  case Analysis::Beam: return "poutre";
  case Analysis::Spectrum: return "spectre";
  }
  return "?";
}
