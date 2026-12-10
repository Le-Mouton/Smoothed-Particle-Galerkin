#include "VtkWriter.hpp"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>

namespace {

// Écrit un vecteur de dimension DIM en 3 composantes (z = 0 en 2D)
void put3(std::ofstream& f, const Vec& v) {
  for (int d = 0; d < 3; ++d) f << (d < DIM ? v[d] : 0.0) << ' ';
  f << '\n';
}

// Un tableau scalaire (une valeur par particule) calculé par la fonction get(i)
template <class F>
void scalarArray(std::ofstream& f, const char* type, const char* name, int n, F get) {
  f << "        <DataArray type=\"" << type << "\" Name=\"" << name << "\" format=\"ascii\">\n";
  for (int i = 0; i < n; ++i) f << get(i) << '\n';
  f << "        </DataArray>\n";
}

} // namespace

bool writeVtu(const std::string& path, const ParticleSet& p, double time) {
  std::ofstream f(path);
  if (!f) return false;
  f << std::setprecision(10);
  const int n = p.size();

  f << "<?xml version=\"1.0\"?>\n"
    << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
    << "  <UnstructuredGrid>\n"
    << "    <FieldData>\n"
    << "      <DataArray type=\"Float64\" Name=\"TIME\" NumberOfTuples=\"1\" format=\"ascii\">" << time
    << "</DataArray>\n"
    << "    </FieldData>\n"
    << "    <Piece NumberOfPoints=\"" << n << "\" NumberOfCells=\"" << n << "\">\n";

  // --- Données aux points ---
  f << "      <PointData Scalars=\"von_mises\" Vectors=\"velocity\">\n";

  f << "        <DataArray type=\"Float64\" Name=\"displacement\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (int i = 0; i < n; ++i) put3(f, p.x[i] - p.X0[i]);
  f << "        </DataArray>\n";

  f << "        <DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (int i = 0; i < n; ++i) put3(f, p.v[i]);
  f << "        </DataArray>\n";

  f << "        <DataArray type=\"Float64\" Name=\"stress\" NumberOfComponents=\"9\" format=\"ascii\">\n";
  for (int i = 0; i < n; ++i) {
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c) f << p.sigma[i](r, c) << ' ';
    f << '\n';
  }
  f << "        </DataArray>\n";

  scalarArray(f, "Float64", "von_mises", n, [&](int i) { return vonMises(p.sigma[i]); });
  scalarArray(f, "Float64", "epsp", n, [&](int i) { return p.epsp[i]; });
  scalarArray(f, "Float64", "damage", n, [&](int i) { return p.damage[i]; });
  scalarArray(f, "Float64", "mass", n, [&](int i) { return p.m[i]; });
  // contact avec les outils (fiche 10) : n° de l'outil au dernier pas / premier outil touché (0 : aucun)
  if ((int)p.contact.size() == n) {
    scalarArray(f, "Int32", "contact", n, [&](int i) { return p.contact[i]; });
    scalarArray(f, "Int32", "contact_deja", n, [&](int i) { return p.contactEver[i]; });
  }
  scalarArray(f, "UInt8", "bcType", n, [&](int i) { return static_cast<int>(p.bcType[i]); });
  f << "      </PointData>\n";

  // --- Positions (configuration déformée) ---
  f << "      <Points>\n"
    << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (int i = 0; i < n; ++i) put3(f, p.x[i]);
  f << "        </DataArray>\n"
    << "      </Points>\n";

  // --- Cellules : un "vertex" (type VTK 1) par particule ---
  f << "      <Cells>\n";
  scalarArray(f, "Int32", "connectivity", n, [](int i) { return i; });
  scalarArray(f, "Int32", "offsets", n, [](int i) { return i + 1; });
  scalarArray(f, "UInt8", "types", n, [](int) { return 1; });
  f << "      </Cells>\n"
    << "    </Piece>\n"
    << "  </UnstructuredGrid>\n"
    << "</VTKFile>\n";
  return static_cast<bool>(f);
}

std::string VtkSeries::write(const ParticleSet& p, double time) {
  std::error_code ec;
  std::filesystem::create_directories(dir, ec);
  char name[256];
  std::snprintf(name, sizeof(name), "%s_%06d.vtu", base.c_str(), count());
  const std::string path = dir + "/" + name;
  if (!writeVtu(path, p, time)) return "";
  entries_.emplace_back(time, name);
  writePvd();
  return path;
}

bool VtkSeries::writePvd() const {
  std::ofstream f(pvdPath());
  if (!f) return false;
  f << std::setprecision(10);
  f << "<?xml version=\"1.0\"?>\n"
    << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
    << "  <Collection>\n";
  for (const auto& [t, file] : entries_)
    f << "    <DataSet timestep=\"" << t << "\" group=\"\" part=\"0\" file=\"" << file << "\"/>\n";
  f << "  </Collection>\n"
    << "</VTKFile>\n";
  return static_cast<bool>(f);
}
