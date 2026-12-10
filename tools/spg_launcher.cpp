// =============================================================================
// spg_launcher.cpp — la commande « spg » : choisit spg_3d (défaut) ou spg_2d
// et lui passe les arguments. La 2D est choisie si l'on écrit --2d, ou si le
// cas demandé contient « dimension = 2 ». « spg validate » sans --2d/--3d
// valide les DEUX dimensions.
// =============================================================================
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <regex>
#include <string>
#include <unistd.h>
#include <vector>

#ifndef SPG_CASES_DIR_DEFAULT
#define SPG_CASES_DIR_DEFAULT "cases"
#endif

namespace {

std::string selfDir(const char* argv0) {
  std::string s = argv0;
  const size_t k = s.find_last_of('/');
  return k == std::string::npos ? "." : s.substr(0, k);
}

// le cas (fichier ou identifiant) est-il réservé à la 2D ?
bool caseIs2D(const std::string& n) {
  const char* env = std::getenv("SPG_CASES_DIR");
  const std::string dir = env ? env : SPG_CASES_DIR_DEFAULT;
  for (const std::string& p : {n, dir + "/" + n + ".toml", dir + "/" + n}) {
    std::ifstream f(p);
    if (!f) continue;
    std::string line;
    const std::regex re(R"(^\s*dimension\s*=\s*2\b)");
    // seulement l'en-tête du fichier (avant la première section [..]) : les
    // [[reference]] ont aussi une clé « dimension »
    while (std::getline(f, line)) {
      if (!line.empty() && line.find_first_not_of(" \t") != std::string::npos &&
          line[line.find_first_not_of(" \t")] == '[')
        return false;
      if (std::regex_search(line, re)) return true;
    }
    return false;
  }
  return false;
}

int run(const std::string& exe, int argc, char** argv) {
  std::string cmd = "\"" + exe + "\"";
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i], q;
    for (char ch : a) q += (ch == '"' || ch == '\\' || ch == '$' || ch == '`') ? std::string("\\") + ch : std::string(1, ch);
    cmd += " \"" + q + "\"";
  }
  const int r = std::system(cmd.c_str());
  return WIFEXITED(r) ? WEXITSTATUS(r) : 1;
}

} // namespace

int main(int argc, char** argv) {
  const std::string dir = selfDir(argv[0]);
  int dim = 0;
  std::string cmd, first;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--2d") dim = 2;
    else if (a == "--3d") dim = 3;
    else if (a == "--set" || a == "--out" || a == "--vtk") ++i;
    else if (a[0] != '-' && cmd.empty()) cmd = a;
    else if (a[0] != '-' && first.empty()) first = a;
  }
  if (cmd == "validate" && dim == 0) {
    const int r3 = run(dir + "/spg_3d", argc, argv);
    const int r2 = run(dir + "/spg_2d", argc, argv);
    return r3 ? r3 : r2;
  }
  if (dim == 0) dim = (!first.empty() && caseIs2D(first)) ? 2 : 3;
  return run(dir + (dim == 2 ? "/spg_2d" : "/spg_3d"), argc, argv);
}
