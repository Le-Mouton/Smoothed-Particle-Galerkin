// =============================================================================
// spg_cli.cpp — la commande « spg » (sans fenêtre), étape C de
// docs/architecture_proposition.md. Compilée en spg_2d et spg_3d ; le
// lanceur « spg » (tools/spg_launcher.cpp) choisit la bonne dimension.
//
//   spg list                         les cas livrés (solver/cases)
//   spg show  <cas> [--set k=v]...   le cas complet tel qu'il sera calculé
//   spg run   <cas> [--set k=v]... [--out dossier] [--vtk 0|1]
//                                    calcule, mesure, compare aux références,
//                                    écrit dans le dossier de sortie :
//                                      cas.toml (le cas exact), mesures.csv,
//                                      courbes.csv, journal.txt, VTK (.pvd)
//   spg validate [cas...] [--set k=v]...
//                                    rejoue les cas qui ont des références
//                                    dans cette dimension ; tableau OK/ECHEC
//
//   <cas> = identifiant d'un cas livré (ex. taylor_cuivre) ou chemin d'un .toml
// =============================================================================
#include "CaseIO.hpp"
#include "Cases.hpp"
#include "Run.hpp"
#include "Solver.hpp"
#include "VtkWriter.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

struct Args {
  std::string cmd;
  std::vector<std::string> names, sets;
  std::string out;
  int vtk = -1; // -1 : celui du cas
  bool quiet = false;
  bool delivered = false; // validate : seulement les cas livrés (Cases.cpp), pas ceux ajoutés dans cases/
};

void usage() {
  std::printf(
      "Usage : spg [--2d|--3d] <commande> ...\n"
      "  list                               cas livres (%s)\n"
      "  show <cas> [--set section.cle=valeur]...\n"
      "  run  <cas> [--set section.cle=valeur]... [--out dossier] [--vtk 0|1]\n"
      "  validate [cas...] [--set ...]      rejoue les cas ayant des references (%dD)\n"
      "  validate --livres                  seulement les cas livres (ceux de src/Cases.cpp)\n"
      "<cas> : identifiant (ex. taylor_cuivre) ou chemin d'un fichier .toml\n"
      "Exemples :\n"
      "  spg run taylor_cuivre --set geometrie.dx=0.35e-3\n"
      "  spg run eprouvette_traction --set physique.FS=0.6 --out essai_fs06\n",
      casesDir().c_str(), DIM);
}

bool load(const std::string& name, const std::vector<std::string>& sets, CaseParams& c, std::string& path) {
  path = findCase(name);
  std::string err;
  if (path.empty()) {
    std::fprintf(stderr, "ERREUR : cas '%s' introuvable (ni fichier, ni dans %s)\n", name.c_str(), casesDir().c_str());
    return false;
  }
  if (!readCaseFile(path, c, err) || !applyOverrides(c, sets, err)) {
    std::fprintf(stderr, "ERREUR : %s\n", err.c_str());
    return false;
  }
  return true;
}

std::vector<std::string> listCaseFiles() {
  std::vector<std::string> v;
  std::error_code ec;
  for (const auto& e : fs::directory_iterator(casesDir(), ec))
    if (e.path().extension() == ".toml") v.push_back(e.path().string());
  std::sort(v.begin(), v.end());
  return v;
}

std::string fmtv(double v) {
  char b[40];
  std::snprintf(b, sizeof b, "%.6g", v);
  return b;
}

// Calcule un cas et écrit ses sorties ; renvoie le nombre de références en échec
int runCase(const CaseParams& c, const std::string& outDir, int vtk, bool quiet, double* seconds = nullptr,
            std::vector<Check>* checksOut = nullptr) {
  std::error_code ec;
  fs::create_directories(outDir, ec);
  if (!fs::is_directory(outDir)) {
    std::fprintf(stderr, "ERREUR : impossible de creer le dossier de sortie %s\n", outDir.c_str());
    return 1;
  }
  std::string err;
  writeCaseFile(outDir + "/cas.toml", c, err); // le cas EXACT qui a été calculé
  FILE* log = std::fopen((outDir + "/journal.txt").c_str(), "w");
  auto say = [&](const char* fmt, auto... a) {
    if (!quiet) std::printf(fmt, a...);
    if (log) std::fprintf(log, fmt, a...);
  };
  Solver s;
  buildSolver(c, s);
  say("Cas %s (etape %s) : %s\n  %dD, %d particules, %zu liens, dx = %.4g m, t_final = %.4g s%s\n", c.id.c_str(),
      c.step.c_str(), c.title.c_str(), DIM, s.p.size(), s.p.nbr.size(), c.geom.dx, c.run.tFinal,
      c.run.thermalOnly ? " (conduction seule)" : "");
  if (c.run.analysis != Analysis::Dynamics) say("  analyse : %s (etapes 1 a 3, sans calcul en temps)\n", analysisName(c.run.analysis));
  say("  attendu : %s\n", c.expect.c_str());
  VtkSeries series;
  series.dir = outDir;
  series.base = c.id;
  const bool doVtk = (vtk < 0 ? c.out.autoExport : vtk != 0) && c.run.analysis == Analysis::Dynamics;
  double nextVtk = 0.0;
  CaseRun run(c, s);
  const auto t0 = std::chrono::steady_clock::now();
  double lastPrint = 0;
  size_t nWarn = 0;
  while (!run.done()) {
    if (doVtk && s.time >= nextVtk) {
      series.write(s.p, s.time);
      nextVtk += c.out.interval;
    }
    run.step();
    while (nWarn < s.warnings.size()) say("  %s\n", s.warnings[nWarn++].c_str());
    const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!quiet && el - lastPrint > 5.0) {
      lastPrint = el;
      std::printf("  ... t = %.4g s (%.0f %%), %ld pas, %.0f s\n", s.time, 100 * s.time / c.run.tFinal, s.stepCount, el);
    }
  }
  if (doVtk) series.write(s.p, s.time);
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (seconds) *seconds = sec;
  if (s.diverged) say("  %s\n", s.divergenceMessage.c_str());

  if (c.run.analysis == Analysis::Dynamics) writeCurvesCsv(outDir + "/courbes.csv", run);
  std::string tableNames;
  for (const Table& t : run.tables()) {
    t.write(outDir + "/" + t.name + ".csv");
    tableNames += ", " + t.name + ".csv";
  }
  // mesures + références
  const std::vector<Check> checks = checkReferences(c, run.measures());
  int fails = 0;
  writeMeasuresCsv(outDir + "/mesures.csv", checks);
  say("  Mesures (%.1f s de calcul) :\n", sec);
  for (const Check& k : checks) {
    const std::string st = checkStatus(k);
    if (st == "ECHEC") ++fails;
    const bool na = !k.m.notApplicable.empty();
    say("    %-26s %14s %-4s %-32s %s\n", k.m.name.c_str(), na ? "-" : fmtv(k.m.value).c_str(), k.m.unit.c_str(),
        k.refText.c_str(), st.c_str());
    if (na) say("      (%s)\n", k.m.notApplicable.c_str());
  }
  say("  Sorties : %s (cas.toml, mesures.csv%s, journal.txt%s%s)\n", outDir.c_str(),
      c.run.analysis == Analysis::Dynamics ? ", courbes.csv" : "", tableNames.c_str(),
      doVtk ? (", " + c.id + ".pvd").c_str() : "");
  if (log) std::fclose(log);
  if (checksOut) *checksOut = checks;
  return fails + (s.diverged ? 1 : 0);
}

std::string defaultOut(const CaseParams& c) {
  return (fs::path(casesDir()).parent_path() / "output" / (c.id + "_" + std::to_string(DIM) + "d")).string();
}

} // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  Args a;
  for (int i = 1; i < argc; ++i) {
    const std::string k = argv[i];
    if (k == "--set" && i + 1 < argc) a.sets.push_back(argv[++i]);
    else if (k == "--out" && i + 1 < argc) a.out = argv[++i];
    else if (k == "--vtk" && i + 1 < argc) a.vtk = std::atoi(argv[++i]);
    else if (k == "--quiet") a.quiet = true;
    else if (k == "--livres") a.delivered = true;
    else if (k == "--help" || k == "-h") a.cmd = "help";
    else if (k == "--2d" || k == "--3d") continue; // déjà traité par le lanceur
    else if (a.cmd.empty()) a.cmd = k;
    else a.names.push_back(k);
  }
  if (a.cmd.empty() || a.cmd == "help") {
    usage();
    return a.cmd.empty() ? 1 : 0;
  }

  if (a.cmd == "list") {
    std::printf("Cas livres (%s) :\n", casesDir().c_str());
    for (const std::string& f : listCaseFiles()) {
      CaseParams c;
      std::string err;
      if (!readCaseFile(f, c, err) && err.find("reserve au calcul") == std::string::npos) {
        std::printf("  %-24s ERREUR : %s\n", fs::path(f).stem().string().c_str(), err.c_str());
        continue;
      }
      if (!err.empty()) { // cas d'une autre dimension : on relit sans le contrôle
        c.id = fs::path(f).stem().string();
      }
      std::printf("  %-24s etape %-4s %-3s %s\n", c.id.c_str(), c.step.c_str(),
                  c.dimension ? (std::to_string(c.dimension) + "D").c_str() : "2/3D", c.title.c_str());
    }
    return 0;
  }

  if (a.cmd == "show" || a.cmd == "run") {
    if (a.names.size() != 1) {
      usage();
      return 1;
    }
    CaseParams c;
    std::string path;
    if (!load(a.names[0], a.sets, c, path)) return 1;
    if (a.cmd == "show") {
      std::printf("%s", caseToToml(c).c_str());
      return 0;
    }
    return runCase(c, a.out.empty() ? defaultOut(c) : a.out, a.vtk, a.quiet) ? 2 : 0;
  }

  if (a.cmd == "validate") {
    std::vector<std::string> files;
    if (a.delivered)
      for (const CaseParams& c : allCases()) files.push_back(findCase(c.id));
    else if (a.names.empty()) files = listCaseFiles();
    else
      for (const std::string& n : a.names) files.push_back(findCase(n));
    struct Row {
      std::string id, step;
      double sec;
      std::vector<Check> checks;
    };
    std::vector<Row> rows;
    int fails = 0;
    for (const std::string& f : files) {
      CaseParams c;
      std::string err;
      if (f.empty() || !readCaseFile(f, c, err) || !applyOverrides(c, a.sets, err)) {
        if (err.find("reserve au calcul") != std::string::npos) continue; // autre dimension
        std::printf("ERREUR : %s\n", f.empty() ? "cas introuvable" : err.c_str());
        ++fails;
        continue;
      }
      bool hasRef = false;
      for (const Reference& r : c.refs) // une référence de cette dimension, sur une mesure qui a un sens ici
        hasRef = hasRef || ((r.dimension == 0 || r.dimension == DIM) && measureApplicability(r.name, c).empty());
      if (!hasRef) continue;
      std::printf("[%dD] %s ...\n", DIM, c.id.c_str());
      Row r{c.id, c.step, 0, {}};
      fails += runCase(c, defaultOut(c), 0, true, &r.sec, &r.checks) ? 1 : 0;
      rows.push_back(r);
    }
    std::printf("\nVALIDATION %dD\n", DIM);
    std::printf("  %-22s %-5s %-22s %14s  %-30s %s\n", "cas", "etape", "mesure", "valeur", "reference", "statut");
    for (const Row& r : rows) {
      bool first = true;
      for (const Check& k : r.checks) {
        if (!k.hasRef) continue;
        std::printf("  %-22s %-5s %-22s %14s  %-30s %s\n", first ? r.id.c_str() : "", first ? r.step.c_str() : "",
                    k.m.name.c_str(), fmtv(k.m.value).c_str(), k.refText.c_str(), checkStatus(k).c_str());
        first = false;
      }
      std::printf("  %-22s %-5s (%.1f s)\n", "", "", r.sec);
    }
    std::printf("\n%s : %d cas, %d en echec\n", fails ? "ECHEC" : "OK", (int)rows.size(), fails);
    return fails ? 3 : 0;
  }
  usage();
  return 1;
}
