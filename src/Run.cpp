#include "Run.hpp"

#include "Analyses.hpp"
#include "Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

double radial(const Vec& x) {
  double r2 = 0;
  for (int c = 0; c < DIM - 1; ++c) r2 += x[c] * x[c];
  return std::sqrt(r2);
}

// Onde dans une barre encastrée en x = 0, libre en x = L, vitesse initiale v0
// (série de Fourier, voir tests/test_dynamics.cpp)
double barExactTip(double t, double L, double c, double v0) {
  double u = 0;
  for (int n = 1; n <= 400; ++n) {
    const double k = (2 * n - 1) * M_PI / (2 * L);
    u += 2 * v0 / (L * c * k * k) * std::sin(k * L) * std::sin(c * k * t);
  }
  return u;
}

void range(const ParticleSet& p, int ax, double& lo, double& hi) {
  lo = 1e30;
  hi = -1e30;
  for (const Vec& X : p.X0) {
    lo = std::min(lo, X[ax]);
    hi = std::max(hi, X[ax]);
  }
}

} // namespace

const std::vector<std::pair<std::string, std::string>>& measureCatalog() {
  static const std::vector<std::pair<std::string, std::string>> cat = {
      {"Lf", "Taylor : longueur finale (mur -> sommet) [m]"},
      {"Df", "Taylor : diametre du pied [m]"},
      {"W", "Taylor : largeur a 0.2 L0 du mur [m]"},
      {"v_moyenne_axe_long", "vitesse moyenne (ponderee par la masse) selon l'axe long [m/s]"},
      {"erreur_bout", "onde : erreur RMS du deplacement du bout / amplitude exacte |v0| L / c [-]"},
      {"morceaux", "nombre de morceaux (> 5 % des particules) apres rupture [-]"},
      {"Fx_outil_moyen", "coupe : force moyenne de l'outil selon x apres 2 mm de course [N/m en 2D]"},
      {"erreur_T", "diffusion : max |T - T_exact| / amplitude du cosinus initial [-]"},
      {"derive_energie_thermique", "|E_th(t) - E_th(0)| / E_th(0) (bords isoles : 0) [-]"},
      {"erreur_traction", "barre tiree : |sigma_xx - E' ln lambda| / (E' ln lambda) sur le troncon central [-]"},
      {"derive_moment_cinetique", "rotation : |L - L0| / L0, moment cinetique selon z [-]"},
      {"contrainte_parasite", "rotation : max |sigma| / (rho omega^2 R^2), R = Lx / 2 [-]"},
  };
  return cat;
}

bool CaseRun::want(const char* m) const {
  return std::find(c_.out.measures.begin(), c_.out.measures.end(), m) != c_.out.measures.end();
}

CaseRun::CaseRun(const CaseParams& c, Solver& s) : c_(c), s_(s) {
  tip_ = want("erreur_bout");
  tool_ = c.bc.tool.enabled;
  curveHeader = {"t", "E_cin", "W_int", "W_plast", "T_max", "eps_p_max", "liens_rompus", "W_ext", "bilan_energie"};
  if (tip_) {
    curveHeader.push_back("u_bout");
    curveHeader.push_back("u_bout_exact");
    double lo, hi;
    range(s.p, 0, lo, hi);
    tipL_ = hi - lo + 0.5 * s.p.dx; // de la couche encastrée au bout libre (+ dx/2 de matière)
  }
  if (tool_) {
    curveHeader.push_back("Fx_outil");
    curveHeader.push_back("Fy_outil");
  }
  // outils rigides (fiche 10) : course, effort axial, effort tangentiel, couple, travail
  for (const Tool& T : c.tools)
    for (const char* k : {"_course", "_F", "_Ft", "_couple", "_W"}) curveHeader.push_back(T.name + k);
  const size_t nt = c.tools.size();
  tImp_.assign(nt, Vec::Zero());
  tAng_.assign(nt, Eigen::Vector3d::Zero());
  tT_.assign(nt, 0.0);
  tFmax_.assign(nt, 0.0);
  tHist_.assign(nt, {});
  // arête de coupe : épaisseur coupée h = haut de la matière − pointe, selon le côté copeau
  cut_.assign(nt, {});
  for (size_t k = 0; k < nt; ++k) {
    const Tool& T = c.tools[k];
    if (T.shape != ToolShape::Edge || s.p.size() == 0) continue;
    const Vec t = edgeChipDir(T);
    double top = -1e30;
    for (const Vec& X : s.p.X0) top = std::max(top, (X - T.pos0).dot(t));
    cut_[k].h = top + 0.5 * s.p.dx;
  }
}

// Effort moyen d'un outil depuis le dernier enregistrement : impulsion / durée
void CaseRun::toolWindow(size_t k, Vec& F, double& torque) {
  F.setZero();
  torque = 0.0;
  if (k >= s_.dyn.tools.size()) return;
  const Tool& T = s_.dyn.tools[k];
  const double dt = s_.time - tT_[k];
  if (dt > 0) {
    F = (T.impulse - tImp_[k]) / dt;
    const Eigen::Vector3d M = (T.angImpulse - tAng_[k]) / dt;
    torque = DIM == 2 ? M[2] : M.dot(Eigen::Vector3d(T.axis[0], T.axis[1], T.axis[DIM - 1]));
  }
  tImp_[k] = T.impulse;
  tAng_[k] = T.angImpulse;
  tT_[k] = s_.time;
}

double CaseRun::timeStep() const {
  if (c_.run.analysis != Analysis::Dynamics) return 0.0;
  if (c_.run.thermalOnly) {
    double dt;
    if (s_.stepCount > 0) dt = s_.dyn.thermalStableStep(s_.p);
    else {
      const double l = s_.supportFactor * s_.p.dx; // support initial
      dt = s_.dyn.thermalS * s_.mat.rho0 * s_.mat.cp * l * l / (2.0 * std::max(s_.mat.kappa, 1e-300));
    }
    return std::min(dt, c_.run.tFinal - s_.time); // on finit pile à t_final (comparaison à l'exact)
  }
  return s_.autoDt ? s_.stableTimeStep() : manualTimeStep(c_, s_);
}

bool CaseRun::done() const {
  if (c_.run.analysis != Analysis::Dynamics) return analysisDone_;
  return s_.diverged || s_.time >= c_.run.tFinal * (1 - 1e-12);
}

bool CaseRun::started() const { return analysisDone_ || s_.stepCount > 0; }

void CaseRun::step() {
  if (c_.run.analysis != Analysis::Dynamics) {
    if (!analysisDone_) analysis_ = runAnalysis(c_, s_, &analysisTables_);
    analysisDone_ = true;
    return;
  }
  const double dt = timeStep();
  if (c_.run.thermalOnly) s_.stepThermalOnly(dt);
  else s_.step(dt);
  if (s_.stepCount == 1) {
    E0_ = s_.dyn.kineticEnergyHat(s_.p);
    thermalE0_ = s_.dyn.thermalEnergy(s_.p);
    if (c_.bc.omega != 0.0) L0_ = s_.dyn.angularMomentum(s_.p)[2]; // (masses lissées prêtes après le 1er pas)
  }
  const ParticleSet& p = s_.p;
  if (tip_) {
    double xmax = -1e30;
    for (const Vec& X : p.X0) xmax = std::max(xmax, X[0]);
    double u = 0;
    int n = 0;
    for (int i = 0; i < p.size(); ++i)
      if (p.X0[i][0] > xmax - 0.5 * p.dx) {
        u += p.x[i][0] - p.X0[i][0];
        ++n;
      }
    tipU_ = n ? u / n : 0;
    tipUex_ = barExactTip(s_.time, tipL_, s_.mat.waveSpeed(), c_.bc.v0[0]);
    tipErr2_ += (tipU_ - tipUex_) * (tipU_ - tipUex_);
    ++tipN_;
  }
  if (c_.bc.tool.enabled && ++toolSince_ == 50) {
    toolF_ = (s_.dyn.toolImpulse - toolI_) / (s_.time - toolT_);
    toolI_ = s_.dyn.toolImpulse;
    toolT_ = s_.time;
    toolSince_ = 0;
    if (c_.bc.tool.vel * s_.time > 2e-3) {
      toolFxSum_ += toolF_[0];
      ++toolN_;
    }
  }
  if (s_.stepCount % recordEvery == 0 || done()) record();
}

void CaseRun::record() {
  double Tm = 0, em = 0;
  for (int i = 0; i < s_.p.size(); ++i) {
    Tm = std::max(Tm, s_.p.T[i]);
    em = std::max(em, s_.p.epsp[i]);
  }
  std::vector<double> row = {s_.time, s_.dyn.kineticEnergyHat(s_.p), s_.dyn.internalWork, s_.dyn.plasticWork, Tm, em,
                             double(s_.dyn.bondsBroken), s_.dyn.externalWork - s_.extWork0, s_.energyBalance()};
  if (tip_) {
    row.push_back(tipU_);
    row.push_back(tipUex_);
  }
  if (tool_) {
    row.push_back(toolF_[0]);
    row.push_back(toolF_[1]);
  }
  for (size_t k = 0; k < c_.tools.size(); ++k) {
    Vec F;
    double M;
    toolWindow(k, F, M);
    const Tool& T = k < s_.dyn.tools.size() ? s_.dyn.tools[k] : c_.tools[k];
    const double Fa = F.dot(T.axis), Ft = (F - Fa * T.axis).norm();
    if (s_.stepCount > 0) tFmax_[k] = std::max(tFmax_[k], Fa);
    if (T.shape == ToolShape::Edge && s_.time > 0.5 * c_.run.tFinal) {
      // Fc = F·e (effort de coupe), Ff = −F·t (effort d'avance : la matière pousse l'outil vers le copeau)
      CutStats& cs = cut_[k];
      const Vec t = edgeChipDir(T);
      cs.Fc += Fa;
      cs.Ff += -F.dot(t);
      ++cs.nF;
      // rapport de copeau r = V_copeau / V_c : vitesse, le long de la face de coupe, des
      // particules en contact avec cette face à plus de h de la pointe
      const double g = T.rakeAngle * M_PI / 180, Vc = std::abs(T.V.dot(T.axis));
      const Vec dr = -std::sin(g) * T.axis + std::cos(g) * t;
      const ParticleSet& p = s_.p;
      double sv = 0;
      int nv = 0;
      if (Vc > 0 && (int)p.contact.size() == p.size())
        for (int i = 0; i < p.size(); ++i)
          if (p.contact[i] == int(k) + 1 && (p.x[i] - T.pos).dot(t) > cs.h) {
            sv += (p.v[i] - T.V).dot(dr);
            ++nv;
          }
      if (nv > 0) cs.r += sv / nv / Vc, ++cs.nR;
    }
    for (double v : {T.course(), Fa, Ft, M, T.work}) row.push_back(v);
    std::vector<double> h = {s_.time, T.course(), Fa};
    for (int d = 0; d < DIM; ++d) h.push_back(F[d]);
    // particules en contact au dernier pas, et particules DIFFÉRENTES touchées depuis le début
    int now = 0, ever = 0;
    const ParticleSet& p = s_.p;
    if ((int)p.contact.size() == p.size())
      for (int i = 0; i < p.size(); ++i) {
        now += p.contact[i] == int(k) + 1;
        ever += k < 32 && (p.contactMask[i] >> k & 1u);
      }
    for (double v : {M, T.work, T.loss, double(now), double(ever)}) h.push_back(v);
    tHist_[k].push_back(h);
  }
  curves.push_back(row);
}

void CaseRun::runToEnd() {
  while (!done()) step();
}

void taylorShape(const Solver& s, const CaseParams& c, double& Lf, double& Df, double& W) {
  const double dx = c.geom.dx, dzc = c.geom.dzAxis > 0 ? c.geom.dzAxis : dx;
  const double z0 = c.bc.wallPos, zW = z0 + 0.2 * c.geom.H;
  double zmax = -1e9, rmax = 0, rW = 0;
  for (int i = 0; i < s.p.size(); ++i) {
    const Vec& x = s.p.x[i];
    zmax = std::max(zmax, x[DIM - 1]);
    rmax = std::max(rmax, radial(x));
    if (std::abs(x[DIM - 1] - zW) < 0.5 * dzc) rW = std::max(rW, radial(x));
  }
  Lf = zmax + 0.5 * dzc - z0;
  Df = 2 * (rmax + 0.5 * dx);
  W = 2 * (rW + 0.5 * dx);
}

int countPieces(const Solver& s) {
  const int n = s.p.size();
  std::vector<int> comp(n, -1), stack;
  int big = 0;
  for (int i = 0; i < n; ++i) {
    if (comp[i] >= 0) continue;
    stack.assign(1, i);
    comp[i] = i;
    int sz = 0;
    while (!stack.empty()) {
      const int K = stack.back();
      stack.pop_back();
      ++sz;
      for (int e = s.p.off[K]; e < s.p.off[K + 1]; ++e) {
        const int J = s.p.nbr[e];
        if (comp[J] < 0) {
          comp[J] = i;
          stack.push_back(J);
        }
      }
    }
    if (sz > n / 20) ++big;
  }
  return big;
}

std::vector<Measure> CaseRun::measures() const {
  if (c_.run.analysis != Analysis::Dynamics) return analysis_;
  const ParticleSet& p = s_.p;
  std::vector<Measure> m;
  double Tm = 0, em = 0;
  for (int i = 0; i < p.size(); ++i) {
    Tm = std::max(Tm, p.T[i]);
    em = std::max(em, p.epsp[i]);
  }
  m.push_back({"t", s_.time, "s"});
  m.push_back({"pas", double(s_.stepCount), "-"});
  if (!c_.run.thermalOnly) {
    m.push_back({"W_ext", s_.dyn.externalWork - s_.extWork0, "J"});
    m.push_back({"bilan_energie", s_.energyBalance(), "-"});
  }
  m.push_back({"diverge", s_.diverged ? 1.0 : 0.0, "-"});
  for (size_t k = 0; k < c_.tools.size(); ++k) { // outils rigides (fiche 10)
    const Tool& T = k < s_.dyn.tools.size() ? s_.dyn.tools[k] : c_.tools[k];
    const char* N = DIM == 2 ? "N/m" : "N";
    m.push_back({T.name + "_F_max", tFmax_[k], N});
    m.push_back({T.name + "_course", T.course(), "m"});
    m.push_back({T.name + "_travail", T.work, DIM == 2 ? "J/m" : "J"});
    m.push_back({T.name + "_penetration_max", T.maxPenetration / s_.p.dx, "dx"});
    if (T.shape == ToolShape::Edge && k < cut_.size() && cut_[k].nF > 0) { // coupe (fiche 11)
      const CutStats& cs = cut_[k];
      const double Fc = cs.Fc / cs.nF, Ff = cs.Ff / cs.nF;
      m.push_back({T.name + "_Fc_moyen", Fc, N});
      m.push_back({T.name + "_Ff_moyen", Ff, N});
      m.push_back({T.name + "_h", cs.h, "m"});
      if (DIM == 2) m.push_back({T.name + "_Kc", Fc / cs.h / 1e6, "N/mm2"});
      if (cs.nR > 0) {
        const double r = cs.r / cs.nR, g = T.rakeAngle * M_PI / 180;
        m.push_back({T.name + "_r_copeau", r, "-"});
        m.push_back({T.name + "_hc", cs.h / r, "m"});
        m.push_back({T.name + "_phi", std::atan(r * std::cos(g) / (1 - r * std::sin(g))) * 180 / M_PI, "deg"});
      }
      // frottement apparent sur la face de coupe : tan(beta − gamma) = Ff / Fc
      m.push_back({T.name + "_beta", (std::atan2(Ff, Fc) * 180 / M_PI + T.rakeAngle), "deg"});
    }
  }
  m.push_back({"eps_p_max", em, "-"});
  m.push_back({"T_max", Tm, "K"});
  if (s_.bondFailure) {
    m.push_back({"liens_rompus", double(s_.dyn.bondsBroken), "-"});
    m.push_back({"particules_isolees", double(s_.dyn.isolatedParticles), "-"});
  }
  if (want("Lf") || want("Df") || want("W")) {
    double Lf, Df, W;
    taylorShape(s_, c_, Lf, Df, W);
    if (want("Lf")) m.push_back({"Lf", Lf, "m"});
    if (want("Df")) m.push_back({"Df", Df, "m"});
    if (want("W")) m.push_back({"W", W, "m"});
  }
  if (want("v_moyenne_axe_long")) {
    double M = 0, P = 0;
    for (int i = 0; i < p.size(); ++i) {
      M += s_.dyn.massOf(i);
      P += s_.dyn.massOf(i) * p.v[i][DIM - 1];
    }
    m.push_back({"v_moyenne_axe_long", M > 0 ? P / M : 0.0, "m/s"});
  }
  if (want("erreur_bout")) {
    const double amp = std::abs(c_.bc.v0[0]) * c_.geom.Lx / s_.mat.waveSpeed();
    m.push_back({"erreur_bout", tipN_ ? std::sqrt(tipErr2_ / tipN_) / amp : 0.0, "-"});
  }
  if (want("morceaux")) m.push_back({"morceaux", double(countPieces(s_)), "-"});
  if (want("Fx_outil_moyen")) m.push_back({"Fx_outil_moyen", toolN_ ? toolFxSum_ / toolN_ : 0.0, DIM == 2 ? "N/m" : "N"});
  if (want("erreur_T")) {
    const int ax = c_.bc.TcosAxis >= 0 ? c_.bc.TcosAxis : 0;
    double lo, hi;
    range(p, ax, lo, hi);
    const double L = hi - lo + p.dx, A = c_.bc.TcosAmp;
    const double T0 = c_.bc.T0 > 0 ? c_.bc.T0 : c_.mat.Troom;
    const double alpha = c_.mat.kappa / (c_.mat.rho0 * c_.mat.cp);
    const double decay = std::exp(-alpha * M_PI * M_PI * s_.time / (L * L));
    double err = 0;
    for (int i = 0; i < p.size(); ++i) {
      const double ex = T0 + A * std::cos(M_PI * (p.X0[i][ax] - lo + 0.5 * p.dx) / L) * decay;
      err = std::max(err, std::abs(p.T[i] - ex));
    }
    m.push_back({"erreur_T", std::abs(A) > 0 ? err / std::abs(A) : err, "-"});
  }
  if (want("derive_energie_thermique"))
    m.push_back({"derive_energie_thermique",
                 thermalE0_ > 0 ? std::abs(s_.dyn.thermalEnergy(p) - thermalE0_) / thermalE0_ : 0.0, "-"});
  if (want("erreur_traction")) {
    // tronçon central entre les couches les plus proches de 0.375 L et 0.625 L
    double lo, hi;
    range(p, 0, lo, hi);
    const double L = hi - lo, a = lo + 0.375 * L, b = lo + 0.625 * L;
    double da = 1e30, db = 1e30;
    for (const Vec& X : p.X0) {
      da = std::min(da, std::abs(X[0] - a));
      db = std::min(db, std::abs(X[0] - b));
    }
    double xa = 0, xb = 0, Xa = 0, Xb = 0, sg = 0;
    int na = 0, nb = 0, ns = 0;
    for (int i = 0; i < p.size(); ++i) {
      const double X = p.X0[i][0];
      if (std::abs(std::abs(X - a) - da) < 1e-6 * p.dx) xa += p.x[i][0], Xa += X, ++na;
      if (std::abs(std::abs(X - b) - db) < 1e-6 * p.dx) xb += p.x[i][0], Xb += X, ++nb;
      if (X > a && X < b) sg += p.sigma[i](0, 0), ++ns;
    }
    const double lam = (xb / nb - xa / na) / (Xb / nb - Xa / na);
    const double nu = s_.mat.nu, Ep = (DIM == 2) ? s_.mat.E / (1 - nu * nu) : s_.mat.E;
    const double ex = Ep * std::log(lam);
    m.push_back({"erreur_traction", std::abs(sg / std::max(ns, 1) - ex) / std::abs(ex), "-"});
  }
  if (want("derive_moment_cinetique"))
    m.push_back({"derive_moment_cinetique", std::abs(s_.dyn.angularMomentum(p)[2] - L0_) / std::abs(L0_), "-"});
  if (want("contrainte_parasite")) {
    double smax = 0;
    for (int i = 0; i < p.size(); ++i) smax = std::max(smax, p.sigma[i].cwiseAbs().maxCoeff());
    const double R = 0.5 * c_.geom.Lx, w = c_.bc.omega;
    m.push_back({"contrainte_parasite", smax / (s_.mat.rho0 * w * w * R * R), "-"});
  }
  for (Measure& x : m) {
    x.notApplicable = measureApplicability(x.name, c_);
    if (!x.notApplicable.empty()) x.value = std::nan("");
  }
  return m;
}

std::string measureApplicability(const std::string& name, const CaseParams& c) {
  if (name == "erreur_bout") {
    bool ok = !c.mat.plastic && !c.physics.bondFailure && c.geom.shape == Shape::Box && c.bc.v0[0] != 0.0 &&
              c.bc.gravity.squaredNorm() == 0 && !c.bc.wall && !c.bc.tool.enabled && c.bc.v0LinearAxis < 0;
    for (int d = 1; d < DIM; ++d) ok = ok && c.bc.v0[d] == 0.0;
    int fixedXmin = 0;
    for (const BCRule& r : c.bc.rules) {
      if (r.kind == BC_FIXED && r.axis == 0 && r.side == 0) ++fixedXmin;
      else ok = false; // toute autre condition (vitesse imposée...) sort du cas exact
    }
    if (!ok || fixedXmin != 1)
      return "pas de solution exacte : elle suppose une boite elastique encastree en x min, lancee a vitesse "
             "initiale selon x, sans autre condition (ni pesanteur, mur, vitesse imposee, rupture)";
  }
  if ((name == "Lf" || name == "Df" || name == "W") && (c.geom.shape == Shape::Box || !c.bc.wall))
    return "mesure de la barre de Taylor : demande une barre (ou un cylindre) qui frappe le mur";
  if (name == "Fx_outil_moyen" && !c.bc.tool.enabled) return "pas d'outil dans ce cas";
  if (name == "erreur_T" && (!c.physics.conduction || c.bc.TcosAmp == 0.0 || c.bc.TcosAxis < 0))
    return "pas de solution exacte : demande la conduction et une temperature initiale en cosinus";
  if (name == "derive_energie_thermique" && !c.physics.conduction) return "conduction desactivee";
  if ((name == "derive_moment_cinetique" || name == "contrainte_parasite") && c.bc.omega == 0.0)
    return "pas de rotation initiale (conditions.vitesse_angulaire = 0)";
  if (name == "erreur_traction") {
    bool fixedMin = false, pulledMax = false;
    for (const BCRule& r : c.bc.rules) {
      fixedMin = fixedMin || (r.kind == BC_FIXED && r.axis == 0 && r.side == 0);
      pulledMax = pulledMax || (r.kind == BC_VELOCITY && r.axis == 0 && r.side == 1);
    }
    if (c.geom.shape != Shape::Box || !fixedMin || !pulledMax || c.mat.plastic)
      return "demande une boite elastique encastree en x min et tiree (vitesse imposee) en x max";
  }
  return "";
}

std::string checkStatus(const Check& k) {
  if (!k.m.notApplicable.empty()) return "non applicable";
  if (!k.hasRef) return "";
  return k.ok ? "OK" : "ECHEC";
}

std::vector<Check> checkReferences(const CaseParams& c, const std::vector<Measure>& ms) {
  std::vector<Check> out;
  for (const Measure& m : ms) {
    Check k;
    k.m = m;
    for (const Reference& r : c.refs)
      if (r.name == m.name && (r.dimension == 0 || r.dimension == DIM)) {
        k.hasRef = true;
        k.ref = r;
      }
    if (!m.notApplicable.empty()) k.ok = true; // ni OK ni échec : "non applicable"
    else if (k.hasRef) {
      char b[96];
      const Reference& r = k.ref;
      if (r.kind == Reference::Kind::MAX) {
        k.ok = m.value <= r.value;
        std::snprintf(b, sizeof b, "<= %.4g", r.value);
      } else if (r.kind == Reference::Kind::MIN) {
        k.ok = m.value >= r.value;
        std::snprintf(b, sizeof b, ">= %.4g", r.value);
      } else {
        k.ok = std::abs(m.value - r.value) <= r.tolerance * std::abs(r.value);
        std::snprintf(b, sizeof b, "%.4g +- %.3g %%", r.value, 100 * r.tolerance);
      }
      k.refText = b;
    }
    out.push_back(k);
  }
  // une référence sans mesure correspondante est une erreur (mesure oubliée dans [sorties])
  for (const Reference& r : c.refs) {
    if (r.dimension != 0 && r.dimension != DIM) continue;
    bool found = false;
    for (const Measure& m : ms) found = found || m.name == r.name;
    if (!found) {
      Check k;
      k.m = {r.name, 0.0, "?"};
      k.hasRef = true;
      k.ref = r;
      k.ok = false;
      k.refText = "mesure absente (a ajouter dans [sorties] mesures)";
      out.push_back(k);
    }
  }
  return out;
}

bool writeCurvesCsv(const std::string& path, const CaseRun& run) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) return false;
  for (size_t k = 0; k < run.curveHeader.size(); ++k) std::fprintf(f, "%s%s", k ? "," : "", run.curveHeader[k].c_str());
  std::fprintf(f, "\n");
  for (const auto& r : run.curves) {
    for (size_t k = 0; k < r.size(); ++k) std::fprintf(f, "%s%.6e", k ? "," : "", r[k]);
    std::fprintf(f, "\n");
  }
  std::fclose(f);
  return true;
}

bool writeMeasuresCsv(const std::string& path, const std::vector<Check>& checks) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) return false;
  std::fprintf(f, "mesure,valeur,unite,reference,statut,source\n");
  for (const Check& k : checks) {
    const bool na = !k.m.notApplicable.empty();
    std::fprintf(f, "%s,%.9g,%s,%s,%s,\"%s\"\n", k.m.name.c_str(), k.m.value, k.m.unit.c_str(), k.refText.c_str(),
                 checkStatus(k).c_str(), na ? k.m.notApplicable.c_str() : k.hasRef ? k.ref.source.c_str() : "");
  }
  std::fclose(f);
  return true;
}

bool Table::write(const std::string& path) const {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) return false;
  for (size_t k = 0; k < cols.size(); ++k) std::fprintf(f, "%s%s", k ? "," : "", cols[k].c_str());
  std::fprintf(f, "\n");
  for (const auto& r : rows) {
    for (size_t k = 0; k < r.size(); ++k) std::fprintf(f, "%s%.9g", k ? "," : "", r[k]);
    std::fprintf(f, "\n");
  }
  std::fclose(f);
  return true;
}

std::vector<Table> CaseRun::tables() const {
  if (c_.run.analysis != Analysis::Dynamics) return analysisTables_;
  const ParticleSet& p = s_.p;
  std::vector<Table> out;
  // courbes effort-course des outils (fiche 10) : outil_<nom>.csv
  for (size_t k = 0; k < c_.tools.size(); ++k) {
    Table o;
    o.name = "outil_" + c_.tools[k].name;
    o.cols = {"t", "course", "F_axial"};
    const char* ax[3] = {"F_x", "F_y", "F_z"};
    for (int d = 0; d < DIM; ++d) o.cols.push_back(ax[d]);
    for (const char* n : {"couple", "travail", "dissipation_contact", "contacts", "touchees"}) o.cols.push_back(n);
    o.rows = tHist_[k];
    out.push_back(o);
  }
  Table t;
  t.name = "particules";
  const char* ax[3] = {"x", "y", "z"};
  for (int c = 0; c < DIM; ++c) t.cols.push_back(std::string("X0_") + ax[c]);
  for (int c = 0; c < DIM; ++c) t.cols.push_back(std::string(ax[c]));
  for (int c = 0; c < DIM; ++c) t.cols.push_back(std::string("v_") + ax[c]);
  for (const char* n : {"u", "von_mises", "eps_p", "T", "damage", "bc"}) t.cols.push_back(n);
  const bool ct = !c_.tools.empty() && (int)p.contact.size() == p.size(); // fiche 10
  if (ct) t.cols.push_back("contact"), t.cols.push_back("contact_deja");
  for (int i = 0; i < p.size(); ++i) {
    std::vector<double> r;
    for (int c = 0; c < DIM; ++c) r.push_back(p.X0[i][c]);
    for (int c = 0; c < DIM; ++c) r.push_back(p.x[i][c]);
    for (int c = 0; c < DIM; ++c) r.push_back(p.v[i][c]);
    r.push_back((p.x[i] - p.X0[i]).norm());
    r.push_back(vonMises(p.sigma[i]));
    r.push_back(p.epsp[i]);
    r.push_back(p.T[i]);
    r.push_back(p.damage[i]);
    r.push_back(p.bcType[i]);
    if (ct) r.push_back(p.contact[i]), r.push_back(p.contactEver[i]);
    t.rows.push_back(r);
  }
  out.insert(out.begin(), t);
  return out;
}
