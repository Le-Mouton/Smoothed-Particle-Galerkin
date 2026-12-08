#pragma once
// =============================================================================
//  VtkWriter.hpp — export pour ParaView
//
//  Chaque instant est écrit dans un fichier .vtu (VTK UnstructuredGrid, XML
//  ASCII lisible) : un point par particule + une cellule "vertex" par point.
//  Un fichier .pvd liste tous les .vtu avec leur temps : ouvrir le .pvd dans
//  ParaView donne directement l'animation.
//
//  Champs exportés : displacement, velocity, stress (tenseur 3x3), von_mises,
//  epsp, damage, bcType, mass.  En 2D, la coordonnée z vaut 0.
// =============================================================================
#include "Particles.hpp"

#include <string>
#include <utility>
#include <vector>

// Écrit un fichier .vtu ; renvoie false en cas d'erreur
bool writeVtu(const std::string& path, const ParticleSet& p, double time);

// Série temporelle : output/<base>_000000.vtu, ... + output/<base>.pvd
class VtkSeries {
public:
  std::string dir = "output";
  std::string base = "spg";

  void reset() { entries_.clear(); } // nouvelle série (nouvelle géométrie)

  // Écrit un .vtu pour l'instant time, met à jour le .pvd ; renvoie le chemin
  // du .vtu (chaîne vide si erreur)
  std::string write(const ParticleSet& p, double time);

  int count() const { return static_cast<int>(entries_.size()); }
  std::string pvdPath() const { return dir + "/" + base + ".pvd"; }

private:
  std::vector<std::pair<double, std::string>> entries_; // (temps, nom de fichier)
  bool writePvd() const;
};
