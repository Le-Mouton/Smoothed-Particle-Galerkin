// =============================================================================
//  test_dynamics.cpp — dynamique explicite, DNI contre MC-SPG (étape 4)
//
//    1. masses lissées m_I = Σ_J m̂_J φ_I(X_J) : somme exacte, toutes > 0 ?
//    2. lissage "gather" : conserve EXACTEMENT Σ m u̇ et Σ m X × u̇
//       + quantité de mouvement / moment cinétique au cours du temps
//    3. onde élastique dans une barre (Wu et al. 2020, §4.1) contre la
//       solution exacte en série ; convergence dx = 0.2 / 0.1 / 0.05 ;
//       énergie totale sur ~10 périodes
//    4. modes parasites en dynamique : bruit aléatoire sur la vitesse
//       initiale, composante oscillante du déplacement, DNI contre MC-SPG
//    5. VCI (option) : contrainte d'intégration, patch test statique,
//       onde sur grille perturbée
//
//  Usage : test_dynamics_2d [dossier]   -> écrit aussi des CSV dans [dossier]
//          (courbes tracées par tools/plot_etape4.py)
// =============================================================================
#include "Dynamics.hpp"
#include "Elasticity.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"
#include "Smoothing.hpp"
#include "VCI.hpp"
#include "Kernel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

namespace {

int failures = 0;
std::string outDir; // vide : pas de CSV
// Options globales des runs "barre" (section 6 : variantes de Pan et al. 2019)
double gDtFactor = 0.5;                                // Δt = gDtFactor × dx / c
PositionUpdate gPosUpdate = PositionUpdate::INTERPOLATED;  // mise à jour des positions (défaut du code)
Kinematics gKin = Kinematics::SMALL;                    // cinématique (section 8 : grandes transformations)

#ifdef NDEBUG
constexpr bool kRelease = true;
#else
constexpr bool kRelease = false; // Debug : Eigen non optimisé, tailles réduites
#endif

void expect(const char* name, double v, double tol, bool lessThan = true) {
  const bool ok = lessThan ? (v <= tol) : (v >= tol);
  std::printf("    %-56s %10.3e   %s\n", name, v, ok ? "OK" : "ECHEC");
  if (!ok) ++failures;
}

FILE* openCsv(const std::string& name) {
  if (outDir.empty()) return nullptr;
  return std::fopen((outDir + "/" + name).c_str(), "w");
}

void prepare(ParticleSet& p, double d) {
  buildNeighbors(p, d * p.dx);
  computeRK(p, d * p.dx);
}

ParticleSet box(const Vec& lo, const Vec& hi, double dx, bool random, double rho0) {
  int n[DIM];
  for (int c = 0; c < DIM; ++c) n[c] = (int)std::lround((hi[c] - lo[c]) / dx) + 1;
  ParticleSet p;
  makeNodeGrid(lo, hi, n, random, rho0, p);
  return p;
}

// -----------------------------------------------------------------------------
// (1) Masses lissées
// -----------------------------------------------------------------------------
void testMasses() {
  std::printf("\n(1) Masses lissees m_I = sum_J m^_J phi_I(X_J)  (carre unite)\n");
  const double dx = (DIM == 2) ? 0.1 : 0.2;
  for (bool random : {false, true})
    for (double d : {1.5, 2.0}) {
      ParticleSet p = box(Vec::Zero(), Vec::Ones(), dx, random, 1000.0);
      prepare(p, d);
      ExplicitDynamics dyn;
      dyn.setup(p);
      double sh = 0, sm = 0, rmin = 1e30, rmax = 0;
      for (int i = 0; i < p.size(); ++i) {
        sh += dyn.mhat[i];
        sm += dyn.msm[i];
        rmin = std::min(rmin, dyn.msm[i] / dyn.mhat[i]);
        rmax = std::max(rmax, dyn.msm[i] / dyn.mhat[i]);
      }
      std::printf("    grille %-9s d = %.1f : |sum m - sum m^|/sum m^ = %.1e   m/m^ dans [%.3f, %.3f]   m <= 0 : %d\n",
                  random ? "perturbee" : "reguliere", d, std::abs(sm - sh) / sh, rmin, rmax, dyn.negativeMasses);
      if (std::abs(sm - sh) / sh > 1e-12) ++failures;
      if (dyn.negativeMasses > 0) {
        std::printf("    ATTENTION : masses lissees negatives ou nulles !\n");
        ++failures;
      }
    }
}

// -----------------------------------------------------------------------------
// (2) Conservation
// -----------------------------------------------------------------------------
void testConservation() {
  std::printf("\n(2) Conservation (bloc libre, vitesse initiale aleatoire)\n");
  const double dx = (DIM == 2) ? 0.1 : 0.2, d = 1.5;
  ParticleSet p0 = box(Vec::Zero(), Vec::Ones(), dx, true, 1000.0);
  prepare(p0, d);
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> U(-1, 1);
  std::vector<Vec> vrand(p0.size());
  for (auto& v : vrand)
    for (int c = 0; c < DIM; ++c) v[c] = 1e-3 * U(gen); // petit : u reste << dx (petites déformations)

  // (a) un seul lissage : identités exactes (éq. 23-24 de Wu et al.)
  {
    ParticleSet p = p0;
    p.v = vrand;
    ExplicitDynamics dyn;
    dyn.setup(p);
    Vec P0 = Vec::Zero();
    Eigen::Vector3d L0 = Eigen::Vector3d::Zero();
    for (int i = 0; i < p.size(); ++i) {
      P0 += dyn.mhat[i] * p.v[i];
      Eigen::Vector3d x = Eigen::Vector3d::Zero(), v = Eigen::Vector3d::Zero();
      x.head<DIM>() = p.X0[i];
      v.head<DIM>() = p.v[i];
      L0 += dyn.mhat[i] * x.cross(v);
    }
    dyn.initState(p); // p.v <- vitesse lissée
    const Vec P1 = dyn.linearMomentum(p);
    const Eigen::Vector3d L1 = dyn.angularMomentum(p);
    std::printf("    (a) un lissage gather, vitesses aleatoires :\n");
    expect("|sum m u. - sum m^ u^.| / |sum m^ u^.|", (P1 - P0).norm() / P0.norm(), 1e-12);
    expect("|sum m X x u. - sum m^ X x u^.| / |L|", (L1 - L0).norm() / L0.norm(), 1e-12);
  }

  // (b) au cours du temps : bloc libre, 400 pas
  std::printf("    (b) 400 pas, bloc libre (E = 1e4 Pa, rho = 1000, |u.| ~ 1e-3), derive relative :\n");
  for (DynScheme sch : {DynScheme::DNI, DynScheme::MCSPG})
    for (bool vci : {false, true}) {
      if (vci && sch == DynScheme::DNI) continue;
      ParticleSet p = p0;
      p.v = vrand;
      ExplicitDynamics dyn;
      dyn.scheme = sch;
      dyn.mat.E = 1e4;
      dyn.mat.nu = 0.3;
      std::vector<Vec> tg;
      if (vci) {
        tg = computeVCIGradients(p, boundaryNormalsBox(p, Vec::Zero(), Vec::Ones()));
        dyn.setup(p, &tg);
      } else
        dyn.setup(p);
      dyn.initState(p);
      const double dt = 0.5 * dyn.criticalTimeStep(p, 1000.0);
      const Vec P0 = dyn.linearMomentum(p);
      const Eigen::Vector3d L0 = dyn.angularMomentum(p);
      // échelles de normalisation : Σ m |u.| et Σ m |x - x_G| |u.|
      double pscale = 0, lscale = 0;
      Vec xg = Vec::Zero();
      for (int i = 0; i < p.size(); ++i) xg += p.x[i] / p.size();
      for (int i = 0; i < p.size(); ++i) {
        pscale += dyn.massOf(i) * p.v[i].norm();
        lscale += dyn.massOf(i) * (p.x[i] - xg).norm() * p.v[i].norm();
      }
      for (int s = 0; s < 400; ++s) dyn.step(p, dt);
      const double dP = (dyn.linearMomentum(p) - P0).norm() / pscale;
      const double dL = (dyn.angularMomentum(p) - L0).norm() / lscale;
      std::printf("        %-7s%-6s  qdm : %.2e   moment cinetique : %.2e\n", dynSchemeName(sch),
                  vci ? "+VCI" : "", dP, dL);
      if (!vci) expect("          quantite de mouvement conservee (arrondi)", dP, 1e-11);
    }
  std::printf("    (normalisation : qdm / sum m|u.|, moment cinetique / sum m |x - xG| |u.|)\n"
              "    (info) le moment cinetique n'est pas exactement conserve : en petites\n"
              "    deformations le couple sum x x F vaut sum u x F = O(u) ; il faudra la\n"
              "    cinematique en grandes transformations (etape 5) pour l'annuler.\n");
}

// -----------------------------------------------------------------------------
// (3) Onde élastique dans une barre
//   E = 100, ν = 0, ρ = 100 -> c = 1 ; L = 10, largeur 1.2 ; u(0) = 0, bout libre,
//   vitesse initiale u̇0 = -0.01. Solution (séparation des variables) :
//     u(x,t) = Σ_n a_n sin(k_n x) sin(ω_n t), k_n = (2n-1)π/(2L), ω_n = c k_n,
//     a_n = 2 u̇0 / (L c k_n²)
//   (déplacement du bout en "triangle" d'amplitude |u̇0| L / c = 0.1 et de
//   période 4L/c = 40 ; contrainte en créneau ±ρ c u̇0 = ±1).
// -----------------------------------------------------------------------------
struct BarExact {
  double E = 100, rho = 100, L = 10, v0 = -0.01;
  double c() const { return std::sqrt(E / rho); }
  void eval(double x, double t, double& u, double& s, int nTerms = 4000) const {
    u = s = 0;
    for (int n = 1; n <= nTerms; ++n) {
      const double k = (2 * n - 1) * M_PI / (2 * L), w = c() * k;
      const double a = 2 * v0 / (L * c() * k * k);
      u += a * std::sin(k * x) * std::sin(w * t);
      s += E * a * k * std::cos(k * x) * std::sin(w * t);
    }
  }
};

struct BarResult {
  double errTip = 0;   // erreur RMS (en temps) du déplacement du bout / amplitude
  double errSig = 0;   // erreur RMS de σ_xx à mi-longueur / (ρ c |u̇0|)
  double energyDrift = 0; // max |E(t) - E(0)| / E(0)
  double oscU = 0;     // indice d'oscillation du déplacement à la fin
  int n = 0;
  std::vector<Vec> u;  // déplacement final
  ParticleSet p;       // état final (pour les mesures)
};

// Moyenne de σ_xx sur les particules de la section x ≈ X (lissée sur la largeur)
double sectionStress(const ParticleSet& p, double X, double dx) {
  double s = 0;
  int c = 0;
  for (int i = 0; i < p.size(); ++i)
    if (std::abs(p.X0[i][0] - X) < 0.51 * dx) {
      s += p.sigma[i](0, 0);
      ++c;
    }
  return c ? s / c : 0;
}

double sectionDisp(const ParticleSet& p, double X, double dx) {
  double s = 0;
  int c = 0;
  for (int i = 0; i < p.size(); ++i)
    if (std::abs(p.X0[i][0] - X) < 0.51 * dx) {
      s += p.x[i][0] - p.X0[i][0];
      ++c;
    }
  return c ? s / c : 0;
}

BarResult runBar(DynScheme sch, double dx, double tEnd, bool random, bool vci, double noise,
                 const std::string& csv, double d = 1.5) {
  const BarExact ex;
  Vec lo = Vec::Zero(), hi = Vec::Constant(1.2);
  hi[0] = ex.L;
  ParticleSet p = box(lo, hi, dx, random, ex.rho);
  prepare(p, d);
  std::mt19937 gen(99);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int i = 0; i < p.size(); ++i) {
    p.v[i] = Vec::Zero();
    p.v[i][0] = ex.v0;
    if (noise > 0)
      for (int c = 0; c < DIM; ++c) p.v[i][c] += noise * std::abs(ex.v0) * U(gen);
    if (p.X0[i][0] < 1e-9) {
      p.bcType[i] = BC_FIXED;
      p.v[i].setZero();
    }
  }
  ExplicitDynamics dyn;
  dyn.scheme = sch;
  dyn.mat.E = ex.E;
  dyn.mat.nu = 0.0;
  std::vector<Vec> tg;
  if (vci) {
    tg = computeVCIGradients(p, boundaryNormalsBox(p, lo, hi));
    dyn.setup(p, &tg);
  } else
    dyn.setup(p);
  dyn.kin = gKin;
  dyn.supportFactor = d;
  dyn.initState(p);
  dyn.posUpdate = gPosUpdate;
  const double dt = gDtFactor * dyn.criticalTimeStep(p, ex.rho);
  const int nSteps = (int)std::ceil(tEnd / dt);
  FILE* f = csv.empty() ? nullptr : openCsv(csv);
  if (f) std::fprintf(f, "t,u_tip,u_tip_ex,s_mid,s_mid_ex,Ekin,Estrain\n");
  BarResult R;
  R.n = p.size();
  double E0 = -1, e2u = 0, e2s = 0;
  int cnt = 0;
  const double sScale = ex.rho * ex.c() * std::abs(ex.v0), uScale = std::abs(ex.v0) * ex.L / ex.c();
  for (int s = 0; s <= nSteps; ++s) {
    const double t = s * dt;
    // grandeurs à t (avant le pas : x^n, σ^n)
    const double ut = sectionDisp(p, ex.L, dx), sm = sectionStress(p, 0.5 * ex.L, dx);
    double uex, sdum, uex2, smex;
    ex.eval(ex.L, t, uex, sdum);
    ex.eval(0.5 * ex.L, t, uex2, smex);
    e2u += (ut - uex) * (ut - uex);
    e2s += (sm - smex) * (sm - smex);
    ++cnt;
    if (s == nSteps) break;
    dyn.step(p, dt);
    // énergie à t^n (calculée pendant le pas)
    if (E0 < 0) E0 = dyn.energy.total();
    R.energyDrift = std::max(R.energyDrift, std::abs(dyn.energy.total() - E0) / E0);
    if (f && s % std::max(1, nSteps / 1500) == 0)
      std::fprintf(f, "%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", t, ut, uex, sm, smex, dyn.energy.kinetic,
                   dyn.energy.strain);
  }
  if (f) std::fclose(f);
  R.errTip = std::sqrt(e2u / cnt) / uScale;
  R.errSig = std::sqrt(e2s / cnt) / sScale;
  std::vector<Vec> u(p.size());
  for (int i = 0; i < p.size(); ++i) u[i] = p.x[i] - p.X0[i];
  R.oscU = oscillationIndex(p, u);
  R.u = u;
  // instantané final (pour les figures) : X0, u, σ_xx
  if (!csv.empty()) {
    FILE* g = openCsv("snap_" + csv);
    if (g) {
      std::fprintf(g, "X,Y,ux,uy,sxx\n");
      for (int i = 0; i < p.size(); ++i)
        std::fprintf(g, "%.6g,%.6g,%.6g,%.6g,%.6g\n", p.X0[i][0], p.X0[i][1], u[i][0], u[i][1], p.sigma[i](0, 0));
      std::fclose(g);
    }
  }
  R.p = p;
  return R;
}

void testWave() {
  std::printf("\n(3) Onde elastique dans une barre (E=100, nu=0, rho=100, L=10, u.0=-0.01, c=1)\n");
  std::printf("    erreurs RMS sur t in [0, 120] : bout / 0.1 et sigma(L/2) / 1\n");
  std::vector<double> dxs = (DIM == 2) ? std::vector<double>{0.2, 0.1, 0.05} : std::vector<double>{0.2};
  if (!kRelease) dxs = (DIM == 2) ? std::vector<double>{0.2, 0.1} : std::vector<double>{0.4};
  const double tEnd = (DIM == 2 || kRelease) ? 120.0 : 40.0;
  double prevU[2] = {0, 0};
  for (double dx : dxs) {
    std::printf("    dx = %.2f :", dx);
    int k = 0;
    for (DynScheme sch : {DynScheme::DNI, DynScheme::MCSPG}) {
      char name[64];
      std::snprintf(name, sizeof name, "bar_%s_dx%03d.csv", sch == DynScheme::DNI ? "dni" : "mcspg",
                    (int)std::lround(dx * 1000));
      const BarResult R = runBar(sch, dx, tEnd, false, false, 0.0, name);
      std::printf("  %-6s (n=%d) bout %.3f  sigma %.3f |", dynSchemeName(sch), R.n, R.errTip, R.errSig);
      if (prevU[k] > 0) std::printf(" (rapport %.2f)", prevU[k] / R.errTip);
      prevU[k++] = R.errTip;
    }
    std::printf("\n");
  }
  expect("MC-SPG, dx le plus fin : erreur RMS du bout / amplitude", prevU[1], 0.1);
  // Énergie totale sur ~10 périodes (dx = 0.1, ou 0.2 en Debug / 3D)
  const double dxE = (DIM == 2 && kRelease) ? 0.1 : (DIM == 2 ? 0.2 : 0.4);
  const double tE = (DIM == 2 || kRelease) ? 400.0 : 80.0;
  std::printf("    energie totale sur t in [0, %.0f] (%.0f periodes), dx = %.1f :\n", tE, tE / 40, dxE);
  for (DynScheme sch : {DynScheme::DNI, DynScheme::MCSPG}) {
    const BarResult R = runBar(sch, dxE, tE, false, false, 0.0,
                               std::string("energy_") + (sch == DynScheme::DNI ? "dni" : "mcspg") + ".csv");
    char label[96];
    std::snprintf(label, sizeof label, "%s : max |E(t) - E(0)| / E(0)", dynSchemeName(sch));
    expect(label, R.energyDrift, 0.01);
  }
}

// -----------------------------------------------------------------------------
// (4) Modes parasites en dynamique
//   (a) "transmission" du damier par le lissage : λ = <S c, c> / <c, c> pour
//       une vitesse non lissée en damier c (particules loin du bord). Le damier
//       a une déformation NULLE aux particules (étape 3) : aucune force ne le
//       freine. En DNI il est transmis tel quel (λ = 1) ; en MC-SPG la vitesse
//       qui déplace les particules est S c ≈ λ c.
//   (b) même barre + bruit aléatoire de 20 % sur la vitesse initiale. On
//       compare δu = u(avec bruit) − u(sans bruit) : sa composante en damier
//       (amplitude A = <δu, c>/<c, c>) dérive linéairement en temps.
// -----------------------------------------------------------------------------
double checkerTransmission(double d) {
  const double dx = (DIM == 2) ? 0.05 : 0.1;
  ParticleSet p = box(Vec::Zero(), Vec::Ones(), dx, false, 1000.0);
  prepare(p, d);
  const Eigen::VectorXd c = checkerboard(p);
  for (int i = 0; i < p.size(); ++i) p.v[i] = c.segment<DIM>(DIM * i);
  ExplicitDynamics dyn;
  dyn.setup(p);
  dyn.initState(p); // p.v <- S c
  double num = 0, den = 0;
  const double m = d * dx + 1e-9;
  for (int i = 0; i < p.size(); ++i) {
    bool in = true;
    for (int k = 0; k < DIM; ++k) in = in && p.X0[i][k] > m && p.X0[i][k] < 1 - m;
    if (!in) continue;
    num += p.v[i].dot(c.segment<DIM>(DIM * i));
    den += c.segment<DIM>(DIM * i).squaredNorm();
  }
  return num / den;
}

void testSpurious() {
  std::printf("\n(4) Modes parasites en dynamique\n");
  std::printf("    (a) transmission du damier par le lissage MC-SPG, lambda = <S c, c>/<c, c> :\n       ");
  for (double d : {1.5, 2.0, 2.5, 3.0}) std::printf("  d = %.1f : %+.3f", d, checkerTransmission(d));
  std::printf("\n");
  // (b) vitesse initiale = damier pur (le mode parasite lui-même), barre
  //     dans un carré 4 x 4 encastré sur tout son bord, sans autre sollicitation.
  //     Amplitude du damier mesurée sur les particules intérieures (loin du bord).
  //     Mode d'énergie nulle : en DNI il dérive en A(t) ≈ 1e-3 t.
  std::printf("    (b) vitesse initiale = damier pur 1e-3 m/s, carre 4x4 encastre, t in [0, 20] :\n");
  const double dx = (DIM == 2) ? 0.1 : (kRelease ? 0.2 : 0.4);
  FILE* f = openCsv("checker_growth.csv");
  if (f) std::fprintf(f, "d,scheme,t,A\n");
  for (double d : {1.5, 2.0, 2.5}) {
    double Aend[2];
    int k = 0;
    for (DynScheme sch : {DynScheme::DNI, DynScheme::MCSPG}) {
      const double Lb = (DIM == 2) ? 4.0 : 2.0;
      ParticleSet p = box(Vec::Zero(), Vec::Constant(Lb), dx, false, 100.0);
      prepare(p, d);
      Eigen::VectorXd c = checkerboard(p);
      for (int i = 0; i < p.size(); ++i) {
        p.v[i] = 1e-3 * c.segment<DIM>(DIM * i);
        bool bd = false, in = true;
        for (int k = 0; k < DIM; ++k) {
          bd = bd || p.X0[i][k] < 1e-9 || p.X0[i][k] > Lb - 1e-9;
          in = in && p.X0[i][k] > 0.25 * Lb && p.X0[i][k] < 0.75 * Lb;
        }
        if (bd) {
          p.bcType[i] = BC_FIXED;
          p.v[i].setZero();
        }
        if (!in) c.segment<DIM>(DIM * i).setZero(); // mesure sur le quart central
      }
      const double cc = c.squaredNorm();
      ExplicitDynamics dyn;
      dyn.scheme = sch;
      dyn.mat.E = 100;
      dyn.mat.nu = 0.0;
      dyn.setup(p);
      dyn.initState(p);
      const double dt = 0.5 * dyn.criticalTimeStep(p, 100.0);
      const int nSteps = (int)std::ceil(20.0 / dt);
      double A = 0;
      for (int s = 0; s <= nSteps; ++s) {
        double num = 0;
        for (int i = 0; i < p.size(); ++i) num += (p.x[i] - p.X0[i]).dot(c.segment<DIM>(DIM * i));
        A = num / cc;
        if (f && s % 10 == 0) std::fprintf(f, "%.1f,%s,%.5g,%.6g\n", d, dynSchemeName(sch), s * dt, A);
        if (s < nSteps) dyn.step(p, dt);
      }
      Aend[k++] = A;
    }
    std::printf("        d = %.1f : amplitude du damier a t = 20 : DNI %.3e m   MC-SPG %.3e m   rapport %.3f\n", d, Aend[0],
                Aend[1], Aend[1] / Aend[0]);
    if (d == 2.5) expect("        d = 2.5 : |rapport damier MC-SPG / DNI| (< 0.01)", std::abs(Aend[1] / Aend[0]), 0.01);
  }
  if (f) std::fclose(f);

  // (c) bruit aléatoire (information) : δu = u(bruit 20 %) − u(sans bruit)
  std::printf("    (c) barre + bruit 20 %% sur u.0, t in [0, 40] : indice d'oscillation de delta u = u(bruit) - u(sans bruit)\n");
  for (double d : {1.5, 2.0}) {
    std::printf("        d = %.1f :", d);
    for (DynScheme sch : {DynScheme::DNI, DynScheme::MCSPG}) {
      const std::string tag = std::string(sch == DynScheme::DNI ? "dni" : "mcspg") + (d > 1.75 ? "_d2" : "");
      const BarResult R0 = runBar(sch, dx, 40.0, false, false, 0.0, "", d);
      const BarResult R1 = runBar(sch, dx, 40.0, false, false, 0.2, "noise_" + tag + ".csv", d);
      std::vector<Vec> du(R0.u.size());
      for (size_t i = 0; i < du.size(); ++i) du[i] = R1.u[i] - R0.u[i];
      std::printf("  %-6s %.3f", dynSchemeName(sch), oscillationIndex(R1.p, du));
    }
    std::printf("\n");
  }
}

// -----------------------------------------------------------------------------
// (5) VCI
// -----------------------------------------------------------------------------
void testVCI() {
  std::printf("\n(5) VCI : contrainte d'integration sum_K grad^Psi_I V_K = sum_K Psi_I n_K S_K\n");
  const double dx = (DIM == 2) ? 0.1 : 0.2;
  for (bool random : {false, true}) {
    ParticleSet p = box(Vec::Zero(), Vec::Ones(), dx, random, 1000.0);
    prepare(p, 1.5);
    const auto nS = boundaryNormalsBox(p, Vec::Zero(), Vec::Ones());
    double res = 0;
    const auto g = computeVCIGradients(p, nS, &res);
    const auto nSe = boundaryNormalsEstimate(p);
    std::printf("    grille %-9s : defaut sans VCI %.2e   avec VCI %.2e   (normales estimees : sans VCI %.2e)\n",
                random ? "perturbee" : "reguliere", integrationDefect(p, nS), res, integrationDefect(p, nSe));
    if (res > 1e-10) ++failures;
  }

  // Patch test statique (DNI), u linéaire imposé sur tout le bord
  std::printf("    patch test statique (DNI, d = 1.5), erreur relative max sur sigma :\n");
  for (bool random : {false, true}) {
    const int nps = (DIM == 2) ? 11 : 6;
    double es[2];
    for (int v = 0; v < 2; ++v) {
      ParticleSet p;
      Vec lo = Vec::Zero(), hi = Vec::Ones();
      int n[DIM];
      for (int c = 0; c < DIM; ++c) n[c] = nps;
      makeNodeGrid(lo, hi, n, random, 1000.0, p);
      SmoothingOperator S;
      prepare(p, 1.5);
      S.method = SmoothingOperator::Method::LU_P;
      S.build(p);
      ElasticMaterial mat;
      mat.E = 1.0;
      mat.nu = 0.3;
      Mat G;
      if constexpr (DIM == 2) G << 2e-3, 3e-3, 1.5e-3, -2.5e-3;
      else G << 2e-3, 3e-3, -1e-3, 1.5e-3, -2.5e-3, 0.5e-3, 1e-3, 0.7e-3, 1.2e-3;
      StaticProblem pb;
      for (int i = 0; i < p.size(); ++i) {
        bool bd = false;
        for (int c = 0; c < DIM; ++c) bd = bd || p.X0[i][c] < 1e-12 || p.X0[i][c] > 1 - 1e-12;
        if (bd) {
          const Vec ue = G * p.X0[i];
          for (int c = 0; c < DIM; ++c) pb.fixed.push_back({i, c, ue[c]});
        }
      }
      std::vector<Vec> tg;
      if (v) tg = computeVCIGradients(p, boundaryNormalsBox(p, lo, hi));
      const StaticResult R = solveStatic(p, S, mat, Formulation::DNI, pb, v ? &tg : nullptr);
      VoigtVec epsEx;
      if constexpr (DIM == 2) epsEx << G(0, 0), G(1, 1), G(0, 1) + G(1, 0);
      else epsEx << G(0, 0), G(1, 1), G(2, 2), G(1, 2) + G(2, 1), G(0, 2) + G(2, 0), G(0, 1) + G(1, 0);
      const VoigtVec sEx = elasticityMatrix(mat) * epsEx;
      es[v] = 0;
      for (int i = 0; i < p.size(); ++i) es[v] = std::max(es[v], (R.stress[i] - sEx).norm() / sEx.norm());
    }
    std::printf("        grille %-9s : sans VCI %.2e   avec VCI %.2e\n", random ? "perturbee" : "reguliere", es[0],
                es[1]);
    if (random) expect("        patch test grille perturbee avec VCI", es[1], 1e-8);
  }

  // Onde sur grille perturbée
  if (DIM == 2) {
    const double dx = kRelease ? 0.1 : 0.2;
    std::printf("    onde, dx = %.1f, MC-SPG, t in [0, 120] :\n", dx);
    for (bool random : {false, true})
      for (bool vci : {false, true}) {
        const std::string name = std::string("bar_") + (random ? "perturbee" : "reguliere") + (vci ? "_vci" : "") + ".csv";
        const BarResult R = runBar(DynScheme::MCSPG, dx, 120.0, random, vci, 0.0, name);
        std::printf("        grille %-9s %-9s : erreur bout %.3g  sigma %.3g  derive energie %.2e\n",
                    random ? "perturbee" : "reguliere", vci ? "avec VCI" : "sans VCI", R.errTip, R.errSig, R.energyDrift);
      }
  }
}

// -----------------------------------------------------------------------------
// (6) Variantes de Pan et al. 2019 (Comput. Mech. 64:625) :
//   (a) support en boîte (« cuboidal ») contre sphère : voisins, transmission λ
//   (b) positions interpolées (éq. 23-25) contre vitesse lissée (2020, éq. 28)
//   (c) pas de temps basé sur la taille du support (éq. 41) : Δt = 0.9 d dx / c
// -----------------------------------------------------------------------------
// Amplitude du damier à t = 20 s (carré 4x4 encastré, cf. section 4b)
double checkerAmp(DynScheme sch, double d, double dtFactor) {
  const double dx = (DIM == 2) ? 0.1 : (kRelease ? 0.2 : 0.4), Lb = (DIM == 2) ? 4.0 : 2.0;
  ParticleSet p = box(Vec::Zero(), Vec::Constant(Lb), dx, false, 100.0);
  prepare(p, d);
  Eigen::VectorXd c = checkerboard(p);
  for (int i = 0; i < p.size(); ++i) {
    p.v[i] = 1e-3 * c.segment<DIM>(DIM * i);
    bool bd = false, in = true;
    for (int k = 0; k < DIM; ++k) {
      bd = bd || p.X0[i][k] < 1e-9 || p.X0[i][k] > Lb - 1e-9;
      in = in && p.X0[i][k] > 0.25 * Lb && p.X0[i][k] < 0.75 * Lb;
    }
    if (bd) {
      p.bcType[i] = BC_FIXED;
      p.v[i].setZero();
    }
    if (!in) c.segment<DIM>(DIM * i).setZero();
  }
  ExplicitDynamics dyn;
  dyn.scheme = sch;
  dyn.posUpdate = gPosUpdate;
  dyn.mat.E = 100;
  dyn.mat.nu = 0.0;
  dyn.setup(p);
  dyn.initState(p);
  const double dt = dtFactor * dyn.criticalTimeStep(p, 100.0);
  const int nSteps = (int)std::ceil(20.0 / dt);
  for (int s = 0; s < nSteps; ++s) dyn.step(p, dt);
  double num = 0;
  for (int i = 0; i < p.size(); ++i) num += (p.x[i] - p.X0[i]).dot(c.segment<DIM>(DIM * i));
  return num / c.squaredNorm();
}

void testPan2019() {
  std::printf("\n(6) Variantes de Pan et al. 2019\n");
  std::printf("    (a) forme du support : voisins moyens (particule comprise) et transmission du damier lambda\n");
  for (bool boxS : {false, true}) {
    kernel::boxSupport() = boxS;
    std::printf("        %-7s:", boxS ? "boite" : "sphere");
    for (double d : {1.5, 1.8, 2.0}) {
      ParticleSet p = box(Vec::Zero(), Vec::Ones(), (DIM == 2) ? 0.05 : 0.1, false, 1000.0);
      prepare(p, d);
      // voisins d'une particule centrale
      int ic = 0;
      for (int i = 0; i < p.size(); ++i)
        if ((p.X0[i] - Vec::Constant(0.5)).norm() < (p.X0[ic] - Vec::Constant(0.5)).norm()) ic = i;
      std::printf("  d = %.1f : %3d voisins, lambda %+.3f |", d, p.numNeighbors(ic), checkerTransmission(d));
    }
    std::printf("\n");
  }
  kernel::boxSupport() = false;

  std::printf("    (b) positions : vitesse lissee (2020) contre interpolees (2019), MC-SPG\n");
  const double dxw = (DIM == 2 && kRelease) ? 0.1 : (DIM == 2 ? 0.2 : 0.4);
  for (PositionUpdate pu : {PositionUpdate::SMOOTHED, PositionUpdate::INTERPOLATED}) {
    gPosUpdate = pu;
    const BarResult R = runBar(DynScheme::MCSPG, dxw, 120.0, false, false, 0.0, "");
    const char* nm = (pu == PositionUpdate::SMOOTHED) ? "lissee 2020" : "interp. 2019";
    std::printf("        %-12s : onde dx = %.1f : bout %.4f  sigma %.3f  derive E %.2e | damier t = 20 : d = 1.5 %.2e m, d = 1.8 %.2e m\n",
                nm, dxw, R.errTip, R.errSig, R.energyDrift, checkerAmp(DynScheme::MCSPG, 1.5, 0.5),
                checkerAmp(DynScheme::MCSPG, 1.8, 0.5));
  }
  gPosUpdate = PositionUpdate::INTERPOLATED;

  std::printf("    (c) pas de temps : dt = f dx / c (onde, dx = %.1f, 120 s)\n", dxw);
  for (bool boxS : {false, true})
    for (double d : {1.5, 1.8}) {
      kernel::boxSupport() = boxS;
      std::printf("        %-6s d = %.1f :", boxS ? "boite" : "sphere", d);
      for (double f : {0.5, 0.9, 0.9 * d, 1.2 * d}) {
        gDtFactor = f;
        const BarResult R = runBar(DynScheme::MCSPG, dxw, 120.0, false, false, 0.0, "", d);
        const bool stable = R.energyDrift < 0.05;
        std::printf("  f = %.2f : %s bout %.3g dE %.1e |", f, stable ? "stable  " : "INSTABLE", R.errTip, R.energyDrift);
      }
      std::printf("\n");
    }
  kernel::boxSupport() = false;
  gDtFactor = 0.5;
}

} // namespace

// -----------------------------------------------------------------------------
// (7) Mur rigide : rebond élastique d'une barre (ν = 0, c = 1 m/s)
//   Théorie 1D : la barre (longueur L) arrive à v0 sur le mur, une onde de
//   compression monte, se réfléchit au bout libre, redescend : contact pendant
//   2 L / c, puis la barre repart à +v0 ; aucune énergie perdue (mur parfait).
//   Avant le correctif (mur corrigé APRÈS la mise à jour des déformations),
//   la barre de Taylor perdait ~50 % de son énergie (fiche 04, §11).
// -----------------------------------------------------------------------------
void testWall() {
  std::printf("\n(7) Mur rigide : rebond elastique d'une barre (L = 4, c = 1, v0 = 1e-3)\n");
  std::printf("    (perte attendue ~ masse de la 1re couche / masse totale : la couche qui\n"
              "     touche est arretee d'un coup -> O(dx / L), tend vers 0 avec dx)\n");
  const double dx = (DIM == 2) ? 0.1 : (kRelease ? 0.2 : 0.4), L = 4.0, W = 1.0;
  // variante 0..1 : DNI / MC-SPG avec le mur dans le pas (version actuelle)
  // variante 2    : MC-SPG avec l'ANCIEN mur (corrigé après le pas) : comparaison
  for (int var = 0; var < 3; ++var) {
    Vec hi = Vec::Constant(W);
    hi[DIM - 1] = L;
    ParticleSet p = box(Vec::Zero(), hi, dx, false, 100.0);
    prepare(p, 1.8);
    const double v0 = 1e-3;
    for (int i = 0; i < p.size(); ++i) p.v[i][DIM - 1] = -v0;
    ExplicitDynamics dyn;
    dyn.scheme = (var == 0) ? DynScheme::DNI : DynScheme::MCSPG;
    dyn.mat.E = 100;
    dyn.mat.nu = 0.0;
    dyn.wall.enabled = (var < 2);
    dyn.wall.axis = DIM - 1;
    dyn.wall.pos = 0.0;
    dyn.setup(p);
    dyn.initState(p);
    double mLayer = 0;
    for (int i = 0; i < p.size(); ++i)
      if (p.X0[i][DIM - 1] < 0.5 * dx) mLayer += dyn.massOf(i);
    const double dt = 0.5 * dyn.criticalTimeStep(p, 100.0);
    double E0 = -1, tLast = 0, pen = 0;
    for (double t = 0; t < 12.0; t += dt) {
      dyn.step(p, dt);
      if (E0 < 0) E0 = dyn.energy.total();
      if (var == 2) { // ancien mur : correction après coup (positions ET vitesses)
        for (int i = 0; i < p.size(); ++i)
          if (p.x[i][DIM - 1] < 0) {
            p.x[i][DIM - 1] = 0;
            p.v[i][DIM - 1] = std::max(p.v[i][DIM - 1], 0.0);
            dyn.vhat[i][DIM - 1] = std::max(dyn.vhat[i][DIM - 1], 0.0);
            tLast = t + dt;
          }
      }
      if (dyn.wallContacts > 0) tLast = t + dt;
      for (int i = 0; i < p.size(); ++i) pen = std::max(pen, -p.x[i][DIM - 1]);
    }
    const double vz = dyn.linearMomentum(p)[DIM - 1] / dyn.totalMass();
    const double loss = std::abs(dyn.energy.total() - E0) / E0;
    std::printf("  %-20s : contact %.2f s (2L/c = %.1f), v rebond / v0 = %.3f, E perdue %.1f %% "
                "(1re couche : %.1f %% de la masse)\n",
                var == 2 ? "MC-SPG, ANCIEN mur" : dynSchemeName(dyn.scheme), tLast, 2 * L, vz / v0, 100 * loss,
                100 * mLayer / dyn.totalMass());
    if (var == 2) continue; // comparaison seulement
    expect("|duree de contact - 2L/c| / (2L/c)", std::abs(tLast - 2 * L) / (2 * L), 0.1);
    expect("v rebond / v0 (doit etre ~1)", vz / v0, 0.9, false);
    // perte "de l'ordre de" la masse de la 1re couche (choc mou de cette couche) ;
    // le mur MC-SPG agit sur û̇ (étape 6, fiche 06 §5) : 1.04 fois cette masse
    expect("energie perdue / masse relative 1re couche (~1)", loss / (mLayer / dyn.totalMass()), 1.5);
    expect("penetration max dans le mur / dx", pen / dx, 0.01);
  }
}

// -----------------------------------------------------------------------------
// (8) Étape 5 : l'onde de la barre en GRANDES transformations doit redonner le
//     résultat des petites déformations (déformations ~1e-3), y compris avec
//     les recalculs du noyau ; puis avec le pas de temps de Pan (éq. 41) :
//     Δt = 0.9 × taille du support / c = 0.9 d dx / c.
// -----------------------------------------------------------------------------
void testLargeWave() {
  std::printf("\n(8) Onde dans la barre : petites deformations / grandes transformations (d = 1.8, dx = 0.1)\n");
  const double tEnd = kRelease ? 40.0 : 20.0;
  gKin = Kinematics::SMALL;
  const BarResult A = runBar(DynScheme::MCSPG, 0.1, tEnd, false, false, 0.0, "", 1.8);
  gKin = Kinematics::LARGE;
  const BarResult B = runBar(DynScheme::MCSPG, 0.1, tEnd, false, false, 0.0, "", 1.8);
  const double f0 = gDtFactor;
  gDtFactor = 0.4 * 1.8; // défaut du code : S = 0.4 (fiche 05)
  const BarResult C = runBar(DynScheme::MCSPG, 0.1, tEnd, false, false, 0.0, "", 1.8);
  gDtFactor = 0.9 * 1.8; // Pan 2019 éq. 41 : S = 0.9
  const BarResult D = runBar(DynScheme::MCSPG, 0.1, tEnd, false, false, 0.0, "", 1.8);
  gDtFactor = f0;
  gKin = Kinematics::SMALL;
  std::printf("  petites def.        : erreur bout %.4f, derive E %.1e\n", A.errTip, A.energyDrift);
  std::printf("  grandes transf.     : erreur bout %.4f, derive E %.1e\n", B.errTip, B.energyDrift);
  std::printf("  grandes, S = 0.4    : erreur bout %.4f, derive E %.1e  (dt = 0.72 dx/c au lieu de 0.5)\n", C.errTip,
              C.energyDrift);
  std::printf("  grandes, S = 0.9    : erreur bout %.4f, derive E %.1e  (dt = 1.62 dx/c, Pan ; grille aux noeuds)\n",
              D.errTip, D.energyDrift);
  expect("|erreur(grandes) - erreur(petites)|", std::abs(B.errTip - A.errTip), 2e-3);
  expect("grandes, S = 0.4 : erreur bout", C.errTip, 0.02);
  expect("grandes, S = 0.4 : derive d'energie (recalculs dissipatifs, fiche 05)", C.energyDrift, 3e-2);
}

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc > 1) outDir = argv[1];
  std::printf("=== test_dynamics (DIM = %d, %s) ===\n", DIM, kRelease ? "Release" : "Debug : tailles reduites");
  testMasses();
  testConservation();
  testWave();
  testSpurious();
  testVCI();
  testPan2019();
  testWall();
  testLargeWave();
  std::printf("\n%s (%d echec(s))\n", failures ? "ECHEC" : "SUCCES", failures);
  return failures ? 1 : 0;
}
