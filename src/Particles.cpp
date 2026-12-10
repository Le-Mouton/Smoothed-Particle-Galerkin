#include "Particles.hpp"

#include <cmath>

void ParticleSet::resize(int n) {
  X0.assign(n, Vec::Zero());
  x.assign(n, Vec::Zero());
  v.assign(n, Vec::Zero());
  a.assign(n, Vec::Zero());
  m.assign(n, 0.0);
  V0.assign(n, 0.0);
  rho.assign(n, 0.0);
  epsp.assign(n, 0.0);
  epspRate.assign(n, 0.0);
  T.assign(n, 293.0);
  damage.assign(n, 0.0);
  contact.assign(n, 0);
  contactEver.assign(n, 0);
  contactMask.assign(n, 0u);
  sigma.assign(n, Eigen::Matrix3d::Zero());
  bcType.assign(n, BC_FREE);
  bcMask.assign(n, 0);
  bcValue.assign(n, Vec::Zero());
  off.assign(n + 1, 0); // aucun voisin tant que buildNeighbors n'a pas tourné
  nbr.clear();
  alive.clear();
  psi.clear();
  dpsi.clear();
  rkDegenerate.assign(n, 0);
  mRS.assign(n, 0.0);
  Xr.clear();
  supp.clear();
}

void ParticleSet::clear() {
  resize(0);
  off.clear();
}

double vonMises(const Eigen::Matrix3d& s) {
  // s_dev = sigma - (trace/3) * Identité
  const Eigen::Matrix3d dev = s - (s.trace() / 3.0) * Eigen::Matrix3d::Identity();
  // (dev.array()*dev.array()).sum() = produit doublement contracté dev:dev
  return std::sqrt(1.5 * (dev.array() * dev.array()).sum());
}
