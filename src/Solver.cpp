#include "Solver.hpp"

#include "Neighbors.hpp"

void Solver::init() {
  time = 0.0;
  stepCount = 0;
  rk = RKStats();
  if (p.size() == 0) return;

  // 1) Voisins dans le rayon de support a (en configuration de référence X0)
  buildNeighbors(p, supportRadius());

  // 2) ÉTAPE 1 : fonctions de forme RK Psi_J(X_K) et leurs gradients, une fois
  //    pour toutes en X0 (formulation lagrangienne totale)
  rk = computeRK(p, supportRadius());

  // 3) ÉTAPE 2 : opérateur de lissage A = P P (éq. 25 et 33 de Wu et al. 2014),
  //    factorisé une fois, puis masse diagonale m_RS (éq. 50) : Aᵀ m_RS = Pᵀ(rho0 V0)
  smooth.build(p);
  computeLumpedMass(p, smooth);
}

double Solver::criticalTimeStep() const {
  const double c = mat.waveSpeed();
  if (c <= 0.0 || p.dx <= 0.0) return 0.0;
  return p.dx / c;
}

void Solver::step(double dt) {
  const int n = p.size();

  // ===========================================================================
  // TODO SPG : remplacer ce bloc par le vrai schéma Smoothed Particle Galerkin
  //   1. gradient de déformation F_i à partir des déplacements des voisins
  //      (fonctions de forme lissées / intégration nodale stabilisée) ;
  //   2. loi de comportement (élasticité + plasticité Johnson-Cook, retour
  //      radial) -> p.sigma[i], p.epsp[i] ;
  //   3. forces internes f_int (et stabilisation "bond-based") ;
  //   4. a_i = (f_ext - f_int) / m_i ;
  //   5. critère de rupture -> p.damage[i], p.alive[lien] = 0.
  //
  // PLACEHOLDER actuel : chaque particule est indépendante ; seules la gravité,
  // la vitesse initiale et les conditions limites agissent. Les contraintes
  // restent nulles.
  // ===========================================================================
#ifdef SPG_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < n; ++i) {
    switch (p.bcType[i]) {
    case BC_FIXED: // encastrement : ne bouge pas
      p.v[i].setZero();
      p.a[i].setZero();
      break;
    case BC_VELOCITY: // vitesse imposée
      p.v[i] = p.bcValue[i];
      p.a[i].setZero();
      break;
    default: // libre : Euler symplectique (v puis x)
      p.a[i] = gravity;
      p.v[i] += dt * p.a[i];
      break;
    }
    p.x[i] += dt * p.v[i];

    // Mur rigide : la particule ne peut pas traverser le plan
    if (wallEnabled && p.x[i][wallAxis] < wallPos) {
      p.x[i][wallAxis] = wallPos;
      if (p.v[i][wallAxis] < 0.0) p.v[i][wallAxis] = 0.0;
    }
  }

  time += dt;
  ++stepCount;
}
