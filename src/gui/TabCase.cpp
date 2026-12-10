// =============================================================================
// gui/TabCase.cpp — onglet Cas : les fichiers de solver/cases (un fichier = un calcul)
// =============================================================================
#include "gui/App.hpp"

namespace gui {

// -----------------------------------------------------------------------------
// Panneau "Cas" : les fichiers de solver/cases (un fichier = un calcul complet)
// -----------------------------------------------------------------------------
struct CaseFile {
  std::string path, id, step, title, expect, err;
};
std::vector<CaseFile> caseFiles;

void scanCaseFiles() {
  caseFiles.clear();
  std::error_code ec;
  for (const auto& e : std::filesystem::directory_iterator(casesDir(), ec)) {
    if (e.path().extension() != ".toml") continue;
    CaseFile f;
    f.path = e.path().string();
    CaseParams c;
    if (readCaseFile(f.path, c, f.err)) {
      f.id = c.id;
      f.step = c.step;
      f.title = c.title;
      f.expect = c.expect;
    } else {
      f.id = e.path().stem().string();
      f.step = "?";
    }
    caseFiles.push_back(f);
  }
  std::sort(caseFiles.begin(), caseFiles.end(),
            [](const CaseFile& a, const CaseFile& b) { return a.step != b.step ? a.step < b.step : a.id < b.id; });
}

void loadCaseFile(const std::string& path) {
  CaseParams c;
  std::string err;
  if (!readCaseFile(path, c, err)) {
    S.message = "ERREUR : " + err;
    return;
  }
  loadCase(c, path);
}

void tabCase() {
  if (caseFiles.empty()) scanCaseFiles();
  const bool modified = caseToToml(S.cas) != S.caseSnapshot;
  ImGui::Text("Cas actuel : %s%s", S.cas.title.c_str(), modified ? "  (modifie *)" : "");
  ImGui::TextDisabled("%s", S.casePath.empty() ? "(cas du code, pas de fichier)" : S.casePath.c_str());
  if (!S.cas.expect.empty()) ImGui::TextWrapped("Attendu : %s", S.cas.expect.c_str());
  if (!S.casePath.empty() && ImGui::Button("Recharger le fichier")) loadCaseFile(S.casePath);
  if (ImGui::IsItemHovered()) ImGui::SetTooltip("Annule les modifications : remet le cas tel qu'il est dans son fichier");
  ImGui::SetNextItemWidth(160);
  ImGui::InputText("##nom", S.saveName, sizeof S.saveName);
  {
    // nouveau nom : c'est un AUTRE cas -> titre et attendu à réécrire, références
    // du cas d'origine non recopiées par défaut (elles ne valent que pour lui)
    std::string name = S.saveName;
    if (name.size() > 5 && name.substr(name.size() - 5) == ".toml") name.resize(name.size() - 5);
    if (name != S.saveNameSeen) {
      const bool same = (name == S.cas.id);
      if (S.saveNameSeen == S.cas.id && !same) {
        std::snprintf(S.saveTitle, sizeof S.saveTitle, "Variante de : %s", S.cas.title.c_str());
        S.saveExpect[0] = '\0';
      }
      if (same) {
        std::snprintf(S.saveTitle, sizeof S.saveTitle, "%s", S.cas.title.c_str());
        std::snprintf(S.saveExpect, sizeof S.saveExpect, "%s", S.cas.expect.c_str());
      }
      S.saveKeepRefs = same;
      S.saveNameSeen = name;
    }
  }
  ImGui::SameLine();
  const bool doSave = ImGui::Button("Enregistrer sous");
  ImGui::InputText("titre", S.saveTitle, sizeof S.saveTitle);
  ImGui::InputText("attendu", S.saveExpect, sizeof S.saveExpect);
  if (!S.cas.refs.empty() || !S.cas.out.measures.empty()) {
    ImGui::Checkbox("garder les mesures et references du cas d'origine", &S.saveKeepRefs);
    if (ImGui::IsItemHovered())
      ImGui::SetTooltip("Les references (valeurs attendues) ne valent que pour le cas d'origine.\n"
                        "Decoche : le nouveau cas n'a ni references ni mesures propres\n"
                        "(t, pas, eps_p_max, T_max... restent mesures).");
  }
  if (doSave) {
    std::string name = S.saveName;
    if (name.size() < 5 || name.substr(name.size() - 5) != ".toml") name += ".toml";
    const std::string path = name.find('/') == std::string::npos ? casesDir() + "/" + name : name;
    std::string err;
    CaseParams c = S.cas;
    c.id = std::filesystem::path(path).stem().string();
    c.title = S.saveTitle;
    c.expect = S.saveExpect;
    if (!S.saveKeepRefs) {
      c.refs.clear();
      c.out.measures.clear();
    }
    if (writeCaseFile(path, c, err)) {
      S.cas = c;
      S.casePath = path;
      S.caseSnapshot = caseToToml(S.cas);
      S.saveNameSeen = c.id;
      S.saveKeepRefs = true;
      S.message = "Cas enregistre : " + path;
      scanCaseFiles();
    } else {
      S.message = "ERREUR : " + err;
    }
  }
  ImGui::SetNextItemWidth(160);
  ImGui::InputText("##ouvrir", S.openPath, sizeof S.openPath);
  ImGui::SameLine();
  if (ImGui::Button("Ouvrir un fichier .toml")) loadCaseFile(S.openPath);
  ImGui::Separator();
  ImGui::Text("Cas livres (%d) :", (int)caseFiles.size());
  ImGui::SameLine();
  if (ImGui::SmallButton("actualiser")) scanCaseFiles();
  for (const CaseFile& f : caseFiles) {
    if (!f.err.empty()) {
      ImGui::TextDisabled("  %s : %s", f.id.c_str(), f.err.find("reserve au calcul") != std::string::npos
                                                          ? "autre dimension"
                                                          : "fichier en erreur");
      if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", f.err.c_str());
      continue;
    }
    const std::string label = "Etape " + f.step + " : " + f.title + "##" + f.id;
    if (ImGui::Button(label.c_str())) loadCaseFile(f.path);
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s\n%s", f.expect.c_str(), f.path.c_str());
  }
}


} // namespace gui
