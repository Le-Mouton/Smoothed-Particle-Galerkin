// =============================================================================
// gui/TabValidation.cpp — onglet Validation : les cas de référence, étape par
// étape (1 à 7c), rejoués et comparés à leurs références, comme « spg validate ».
//
// Les cas tournent dans leur PROPRE fil de travail (SimThread VAL, solveur à
// part : celui de l'onglet Simulation n'est pas touché) : l'interface reste
// utilisable. Si une simulation tourne aussi, les deux calculs avancent à tour
// de rôle par tranches de ~30 ms (variables globales du noyau : SimThread.hpp).
// =============================================================================
#include "gui/App.hpp"

#include <chrono>
#include <deque>

namespace gui {

namespace {

enum State { NOT_RUN, QUEUED, RUNNING, DONE, FAILED_TO_LOAD };

struct ValRow {
  std::string path, id, step, title;
  bool delivered = false; // cas livré (Cases.cpp) ou cas personnel de cases/
  State state = NOT_RUN;
  std::string err;
  double sec = 0;
  int fails = 0;
  std::vector<Check> checks;
};

std::vector<ValRow> rows;
bool scanned = false, showMine = false;
std::deque<int> queue;

// le calcul en cours de validation : fil de travail à part
int cur = -1;
SimThread VAL;
SimSnapshot vsnap;      // son dernier instantané (temps simulé)
bool vGenerated = false; // génération finie, calcul lancé
std::chrono::steady_clock::time_point vt0;

// Le cas a-t-il une référence qui a un sens dans cette dimension ?
bool hasApplicableRef(const CaseParams& c) {
  for (const Reference& r : c.refs)
    if ((r.dimension == 0 || r.dimension == DIM) && measureApplicability(r.name, c).empty()) return true;
  return false;
}

void scan() {
  rows.clear();
  queue.clear();
  cur = -1;
  std::vector<std::string> delivered;
  for (const CaseParams& c : allCases()) delivered.push_back(c.id);
  std::error_code ec;
  for (const auto& e : std::filesystem::directory_iterator(casesDir(), ec)) {
    if (e.path().extension() != ".toml") continue;
    CaseParams c;
    std::string err;
    if (!readCaseFile(e.path().string(), c, err)) continue; // autre dimension ou fichier invalide
    if (!hasApplicableRef(c)) continue;
    ValRow r;
    r.path = e.path().string();
    r.id = c.id;
    r.step = c.step.empty() ? "?" : c.step;
    r.title = c.title;
    r.delivered = std::find(delivered.begin(), delivered.end(), c.id) != delivered.end();
    rows.push_back(r);
  }
  std::sort(rows.begin(), rows.end(), [](const ValRow& a, const ValRow& b) {
    return a.step != b.step ? a.step < b.step : a.id < b.id;
  });
  scanned = true;
}

void enqueue(int k) {
  if (rows[k].state == QUEUED || rows[k].state == RUNNING) return;
  rows[k].state = QUEUED;
  rows[k].checks.clear();
  queue.push_back(k);
}

void stopAll() {
  for (int k : queue) rows[k].state = NOT_RUN;
  queue.clear();
  if (cur >= 0) rows[cur].state = NOT_RUN;
  cur = -1;
  VAL.cancel();
  VAL.wait();
}

// Rapport : output/validation_<dim>d.csv
void writeReport() {
  const std::string path = (std::filesystem::path(casesDir()).parent_path() / "output" /
                            ("validation_" + std::to_string(DIM) + "d.csv")).string();
  std::error_code ec;
  std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) {
    S.message = "ERREUR : impossible d'ecrire " + path;
    return;
  }
  std::fprintf(f, "etape,cas,mesure,valeur,reference,statut,source\n");
  for (const ValRow& r : rows)
    for (const Check& k : r.checks)
      if (k.hasRef)
        std::fprintf(f, "%s,%s,%s,%.9g,%s,%s,\"%s\"\n", r.step.c_str(), r.id.c_str(), k.m.name.c_str(), k.m.value,
                     k.refText.c_str(), checkStatus(k).c_str(), k.ref.source.c_str());
  std::fclose(f);
  S.message = "Rapport de validation : " + path;
}

} // namespace

// Appelée à chaque image (main.cpp), que l'onglet soit affiché ou non :
// enchaîne génération -> calcul -> mesures, cas après cas, dans le fil VAL
void validationTick() {
  VAL.latest(vsnap);
  if (VAL.busy()) return;
  VAL.wait();
  if (cur >= 0) {
    ValRow& r = rows[cur];
    if (!vGenerated) { // génération finie : on lance le calcul
      vGenerated = true;
      if (VAL.ready()) {
        VAL.start();
        return;
      }
      r.state = FAILED_TO_LOAD;
      r.err = "generation impossible";
      cur = -1;
      return;
    }
    // calcul fini (fil arrêté : on peut lire VAL.run)
    r.checks = checkReferences(VAL.cas, VAL.run->measures());
    r.fails = 0;
    for (const Check& k : r.checks)
      if (checkStatus(k) == "ECHEC") ++r.fails;
    r.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - vt0).count();
    r.state = DONE;
    cur = -1;
  }
  if (queue.empty()) return;
  cur = queue.front();
  queue.pop_front();
  ValRow& r = rows[cur];
  CaseParams c;
  if (!readCaseFile(r.path, c, r.err)) {
    r.state = FAILED_TO_LOAD;
    cur = -1;
    return;
  }
  r.state = RUNNING;
  vt0 = std::chrono::steady_clock::now();
  vGenerated = false;
  VAL.snapshotFields = false;
  VAL.generate(c);
}

void validationRunAll() {
  if (!scanned) scan();
  for (int k = 0; k < (int)rows.size(); ++k)
    if (rows[k].delivered) enqueue(k);
}

bool validationBusy() { return cur >= 0 || !queue.empty(); }

void tabValidation() {
  if (!scanned) scan();
  ImGui::TextWrapped("Les cas de reference de chaque etape de la methode (1 a 7c), rejoues et compares a leurs "
                     "references (comme 'spg validate'). Ils tournent a part : le calcul de l'onglet Simulation "
                     "n'est pas touche.");
  const bool busy = cur >= 0 || !queue.empty();
  if (ImGui::Button("Tout lancer"))
    for (int k = 0; k < (int)rows.size(); ++k)
      if (rows[k].delivered || showMine) enqueue(k);
  ImGui::SameLine();
  if (!busy) ImGui::BeginDisabled();
  if (ImGui::Button("Arreter")) stopAll();
  if (!busy) ImGui::EndDisabled();
  ImGui::SameLine();
  if (busy) ImGui::BeginDisabled();
  if (ImGui::Button("Actualiser la liste")) scan();
  if (busy) ImGui::EndDisabled();
  ImGui::SameLine();
  if (ImGui::Button("Exporter le rapport (CSV)")) writeReport();
  ImGui::Checkbox("Inclure mes cas (fichiers de cases/ avec des references)", &showMine);

  int nOk = 0, nBad = 0, nRun = 0;
  for (const ValRow& r : rows)
    if (r.delivered || showMine) {
      nOk += r.state == DONE && r.fails == 0;
      nBad += (r.state == DONE && r.fails > 0) || r.state == FAILED_TO_LOAD;
      nRun += r.state == DONE || r.state == FAILED_TO_LOAD;
    }
  ImGui::Text("%d cas faits : %d OK, %d en ecart", nRun, nOk, nBad);
  if (cur >= 0)
    ImGui::Text("En cours : %s  (t = %.3g / %.3g s)", rows[cur].id.c_str(), vsnap.time, vsnap.tFinal);

  const ImGuiTableFlags fl = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingFixedFit;
  if (!ImGui::BeginTable("validation", 5, fl)) return;
  ImGui::TableSetupColumn("etape");
  ImGui::TableSetupColumn("cas", ImGuiTableColumnFlags_WidthStretch);
  ImGui::TableSetupColumn("etat");
  ImGui::TableSetupColumn("temps");
  ImGui::TableSetupColumn("");
  ImGui::TableHeadersRow();
  const ImVec4 green(0.3f, 0.9f, 0.3f, 1), red(1, 0.35f, 0.3f, 1), grey(0.6f, 0.6f, 0.6f, 1);
  for (int k = 0; k < (int)rows.size(); ++k) {
    ValRow& r = rows[k];
    if (!r.delivered && !showMine) continue;
    ImGui::PushID(k);
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::TextUnformatted(r.step.c_str());
    ImGui::TableNextColumn();
    const bool open = ImGui::TreeNodeEx(r.id.c_str(), r.state == DONE ? 0 : ImGuiTreeNodeFlags_Leaf, "%s%s",
                                        r.id.c_str(), r.delivered ? "" : "  (mon cas)");
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", r.title.c_str());
    ImGui::TableNextColumn();
    switch (r.state) {
    case NOT_RUN: ImGui::TextColored(grey, "non lance"); break;
    case QUEUED: ImGui::TextColored(grey, "en attente"); break;
    case RUNNING: ImGui::TextColored(ImVec4(0.4f, 0.8f, 1, 1), "en cours..."); break;
    case DONE:
      if (r.fails == 0) ImGui::TextColored(green, "OK");
      else ImGui::TextColored(red, "ECART (%d)", r.fails);
      break;
    case FAILED_TO_LOAD: ImGui::TextColored(red, "illisible"); break;
    }
    ImGui::TableNextColumn();
    if (r.state == DONE) ImGui::Text("%.1f s", r.sec);
    ImGui::TableNextColumn();
    if (ImGui::SmallButton("Lancer")) enqueue(k);
    ImGui::SameLine();
    if (ImGui::SmallButton("Ouvrir") && !SIM.busy()) {
      loadCaseFile(r.path);
      S.selectTab = 0, S.selectFrames = 2; // onglet Cas
    }
    if (open) {
      if (r.state == FAILED_TO_LOAD) ImGui::TextWrapped("%s", r.err.c_str());
      for (const Check& c : r.checks) {
        if (!c.hasRef) continue;
        const std::string st = checkStatus(c);
        ImGui::TextColored(st == "OK" ? green : st == "ECHEC" ? red : grey, "%-24s %11.4g %-26s %s",
                           c.m.name.c_str(), c.m.value, c.refText.c_str(), st.c_str());
        if (ImGui::IsItemHovered() && !c.ref.source.empty()) ImGui::SetTooltip("%s", c.ref.source.c_str());
      }
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  ImGui::EndTable();
}

} // namespace gui
