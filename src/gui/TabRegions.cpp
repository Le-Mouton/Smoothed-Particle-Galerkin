// =============================================================================
// gui/TabRegions.cpp — régions nommées, fonctions du temps, CL et CI par
// région (fiche docs/etapes/09_regions_CL_CI.md), dans l'onglet Conditions.
//
//   - Régions : liste, ajout, édition, suppression ; « Surligner » colore en
//     rouge les particules de la région (champ « region : <nom> » du nuage).
//   - Fonctions du temps : édition et tracé f(t) sur [0, t_final].
//   - CL et CI par région : région et fonction choisies dans des listes.
// Tout modifie le cas S.cas ; « Appliquer (regenerer) » les met dans le solveur.
// =============================================================================
#include "gui/App.hpp"

#include <algorithm>
#include <cstring>

namespace gui {

namespace {

// Texte std::string édité dans un tampon fixe
bool inputString(const char* label, std::string& s) {
  char buf[128];
  std::snprintf(buf, sizeof buf, "%s", s.c_str());
  if (!ImGui::InputText(label, buf, sizeof buf)) return false;
  s = buf;
  return true;
}

// Liste de noms "a, b, c" <-> vecteur
bool inputNames(const char* label, std::vector<std::string>& v) {
  std::string s;
  for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + v[i];
  if (!inputString(label, s)) return false;
  v.clear();
  std::string cur;
  for (char ch : s + ",") {
    if (ch == ',') {
      cur.erase(0, cur.find_first_not_of(' '));
      cur.erase(cur.find_last_not_of(' ') + 1);
      if (!cur.empty()) v.push_back(cur);
      cur.clear();
    } else {
      cur += ch;
    }
  }
  return true;
}

// Choix d'un nom dans une liste (allowNone : "(aucune)" = "")
void nameCombo(const char* label, std::string& cur, const std::vector<std::string>& names, bool allowNone) {
  const char* shown = cur.empty() ? "(aucune)" : cur.c_str();
  if (!ImGui::BeginCombo(label, shown)) return;
  if (allowNone && ImGui::Selectable("(aucune)", cur.empty())) cur.clear();
  for (const std::string& n : names)
    if (ImGui::Selectable(n.c_str(), n == cur)) cur = n;
  ImGui::EndCombo();
}

std::vector<std::string> regionNames() {
  std::vector<std::string> v;
  for (const Region& r : S.cas.bc.regions) v.push_back(r.name);
  return v;
}
std::vector<std::string> functionNames() {
  std::vector<std::string> v;
  for (const TimeFunction& f : S.cas.bc.functions) v.push_back(f.name);
  return v;
}

std::string uniqueName(const std::string& base, const std::vector<std::string>& used) {
  for (int k = 1;; ++k) {
    const std::string n = base + std::to_string(k);
    if (std::find(used.begin(), used.end(), n) == used.end()) return n;
  }
}

// Composantes imposées : une case par axe
void maskBoxes(unsigned& mask) {
  ImGui::TextUnformatted("Composantes imposees :");
  for (int d = 0; d < DIM; ++d) {
    ImGui::SameLine();
    bool on = (mask >> d) & 1;
    if (ImGui::Checkbox(kAxisNames[d], &on)) mask = on ? (mask | (1u << d)) : (mask & ~(1u << d));
  }
  helpMarker("Toutes cochees : vitesse (ou deplacement) imposee en entier.\n"
             "Certaines seulement : appui glissant (rouleau) ; les autres composantes restent libres.");
}

// Surligne la région sur le nuage : champ 0 / 1 (rouge = dans la région)
std::string highlighted;
} // namespace

void highlightRegion(const std::string& name) {
  polyscope::PointCloud* cloud = polyscope::getPointCloud(kCloud);
  if (!cloud || SIM.busy() || solver.p.size() == 0) {
    S.message = "Surligner : generer d'abord les particules (et attendre la fin du calcul)";
    return;
  }
  std::vector<Vec> areas;
  std::vector<char> sel;
  std::string err;
  if (!selectRegion(S.cas.bc.regions, name, solver.p, areas, sel, err)) {
    S.message = "Region : " + err;
    return;
  }
  if ((int)cloud->nPoints() != solver.p.size()) return;
  std::vector<double> f(sel.begin(), sel.end());
  const int count = (int)std::count(sel.begin(), sel.end(), 1);
  auto* q = cloud->addScalarQuantity("region : " + name, f);
  q->setColorMap("reds");
  q->setMapRange({0.0, 1.0});
  q->setEnabled(true);
  highlighted = name;
  S.message = "Region '" + name + "' : " + std::to_string(count) + " particules (positions de reference X0)";
}

namespace {

void regionEditor(Region& g) {
  inputString("Nom", g.name);
  const char* shapes[7] = {"tout", "boite", "cylindre", "sphere", "demi-espace", "surface libre", "tranche"};
  int k = int(g.shape);
  if (ImGui::Combo("Forme", &k, shapes, 7)) g.shape = RegionShape(k);
  switch (g.shape) {
  case RegionShape::Box:
    inputVec("min [m]", g.lo);
    inputVec("max [m]", g.hi);
    break;
  case RegionShape::Sphere:
    inputVec("centre [m]", g.center);
    ImGui::InputDouble("rayon [m]", &g.radius, 0, 0, "%.4g");
    break;
  case RegionShape::Cylinder:
    inputVec("centre [m]", g.center);
    ImGui::InputDouble("rayon [m]", &g.radius, 0, 0, "%.4g");
    if (DIM == 3) {
      ImGui::Combo("axe", &g.axis, kAxisNames, DIM);
      ImGui::InputDouble("hauteur [m] (0 : infinie)", &g.height, 0, 0, "%.4g");
    } else {
      ImGui::TextDisabled("(en 2D : un disque)");
    }
    break;
  case RegionShape::HalfSpace:
    inputVec("point [m]", g.point);
    inputVec("normale", g.normal);
    ImGui::TextDisabled("particules telles que (X0 - point) . normale >= 0");
    break;
  case RegionShape::FreeSurface:
    ImGui::InputDouble("seuil (x dx^(d-1))", &g.threshold, 0, 0, "%.2f");
    helpMarker("Detection automatique (deficit de moment, fiche 09 §2) : une particule est sur la\n"
               "surface libre si son aire |a| depasse seuil x dx^(d-1). 0.5 par defaut.");
    break;
  case RegionShape::Slab: {
    ImGui::Combo("axe", &g.axis, kAxisNames, DIM);
    const char* sides[2] = {"cote min", "cote max"};
    ImGui::Combo("cote", &g.slabSide, sides, 2);
    ImGui::InputDouble("epaisseur [m] (0 : une couche ; < 0 : en dx)", &g.slabTol, 0, 0, "%.4g");
    break;
  }
  case RegionShape::All: break;
  }
  inputNames("ou (union)", g.orR);
  inputNames("et (intersection)", g.andR);
  inputNames("sauf", g.notR);
  helpMarker("Noms d'autres regions separes par des virgules.\n"
             "Ordre : (forme OU ...) ET ... SAUF ...");
}

void functionEditor(TimeFunction& f) {
  inputString("Nom", f.name);
  const char* kinds[4] = {"constante", "rampe", "table", "sinus"};
  int k = int(f.kind);
  if (ImGui::Combo("Type", &k, kinds, 4)) f.kind = FuncKind(k);
  switch (f.kind) {
  case FuncKind::Constant: ImGui::InputDouble("valeur", &f.value, 0, 0, "%.4g"); break;
  case FuncKind::Ramp: {
    ImGui::InputDouble("duree [s]", &f.duration, 0, 0, "%.3e");
    int prof = f.linear;
    const char* profs[2] = {"1 - cos (sans a-coup)", "lineaire"};
    if (ImGui::Combo("profil", &prof, profs, 2)) f.linear = prof;
    break;
  }
  case FuncKind::Table: {
    int del = -1;
    for (size_t i = 0; i < f.t.size(); ++i) {
      ImGui::PushID(int(i));
      ImGui::SetNextItemWidth(110);
      ImGui::InputDouble("##t", &f.t[i], 0, 0, "%.3e");
      ImGui::SameLine();
      ImGui::SetNextItemWidth(110);
      ImGui::InputDouble("t [s], f##f", &f.f[i], 0, 0, "%.4g");
      ImGui::SameLine();
      if (ImGui::SmallButton("x")) del = int(i);
      ImGui::PopID();
    }
    if (del >= 0) {
      f.t.erase(f.t.begin() + del);
      f.f.erase(f.f.begin() + del);
    }
    if (ImGui::SmallButton("Ajouter un point")) {
      f.t.push_back(f.t.empty() ? 0.0 : f.t.back() + std::max(1e-6, S.cas.run.tFinal / 10));
      f.f.push_back(f.f.empty() ? 0.0 : f.f.back());
    }
    bool sorted = true;
    for (size_t i = 1; i < f.t.size(); ++i) sorted = sorted && f.t[i] > f.t[i - 1];
    if (!sorted) ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "Les instants t doivent etre strictement croissants");
    break;
  }
  case FuncKind::Sine:
    ImGui::InputDouble("amplitude", &f.amp, 0, 0, "%.4g");
    ImGui::InputDouble("frequence [Hz]", &f.freq, 0, 0, "%.4g");
    ImGui::InputDouble("phase [rad]", &f.phase, 0, 0, "%.4g");
    ImGui::InputDouble("decalage", &f.offset, 0, 0, "%.4g");
    break;
  }
  // tracé sur [0, t_final]
  const double T = S.cas.run.tFinal > 0 ? S.cas.run.tFinal : 1.0;
  std::vector<float> y(200);
  float lo = 1e30f, hi = -1e30f;
  for (int i = 0; i < 200; ++i) {
    y[i] = float(f.eval(T * i / 199.0));
    lo = std::min(lo, y[i]), hi = std::max(hi, y[i]);
  }
  if (hi - lo < 1e-6f) lo -= 0.5f, hi += 0.5f;
  char ov[96];
  std::snprintf(ov, sizeof ov, "f(t), t de 0 a %.3g s ; [%.3g, %.3g]", T, lo, hi);
  ImGui::PlotLines("##trace", y.data(), 200, 0, ov, lo, hi, ImVec2(320, 70));
}

const char* kBCKinds[6] = {"encastre", "vitesse", "deplacement", "force totale", "pression", "temperature"};

void bcEditor(RegionBC& c) {
  nameCombo("Region", c.region, regionNames(), false);
  int k = int(c.kind);
  if (ImGui::Combo("Type", &k, kBCKinds, 6)) c.kind = RegionBCKind(k);
  switch (c.kind) {
  case RegionBCKind::Fixed: maskBoxes(c.mask); break;
  case RegionBCKind::Velocity:
    inputVec("vitesse [m/s]", c.value);
    maskBoxes(c.mask);
    break;
  case RegionBCKind::Displacement:
    inputVec("deplacement [m]", c.value);
    maskBoxes(c.mask);
    helpMarker("u(t) = deplacement x f(t) : la vitesse imposee est (f(t+dt) - f(t)) / dt x deplacement.");
    break;
  case RegionBCKind::Force:
    inputVec(DIM == 2 ? "force totale [N/m]" : "force totale [N]", c.value);
    ImGui::TextDisabled("repartie sur les particules au prorata de leur volume");
    break;
  case RegionBCKind::Pressure:
    ImGui::InputDouble("pression [Pa]", &c.scalar, 0, 0, "%.4g");
    ImGui::Checkbox("direction imposee", &c.hasNormal);
    if (c.hasNormal) inputVec("normale sortante", c.normal);
    else ImGui::TextDisabled("normales de la surface libre detectees automatiquement");
    helpMarker("f_i = -p A_i n_i : seules les particules de la surface libre de la region sont chargees.");
    break;
  case RegionBCKind::Temperature: ImGui::InputDouble("temperature [K]", &c.scalar, 0, 0, "%.4g"); break;
  }
  nameCombo("Fonction du temps", c.func, functionNames(), true);
  helpMarker("La valeur est multipliee par f(t). (aucune) : f = 1.");
}

void icEditor(RegionIC& c) {
  nameCombo("Region", c.region, regionNames(), false);
  ImGui::Checkbox("vitesse", &c.setV);
  if (c.setV) inputVec("v [m/s]", c.v);
  bool hasT = c.T > 0;
  if (ImGui::Checkbox("temperature", &hasT)) c.T = hasT ? 293.0 : 0.0;
  if (hasT) ImGui::InputDouble("T [K]", &c.T, 0, 0, "%.4g");
  bool hasE = c.epsp >= 0;
  if (ImGui::Checkbox("pre-ecrouissage", &hasE)) c.epsp = hasE ? 0.1 : -1.0;
  if (hasE) {
    ImGui::InputDouble("eps_p0 [-]", &c.epsp, 0, 0, "%.4g");
    const Material& m = S.cas.mat;
    ImGui::TextDisabled("limite d'elasticite de depart : A + B eps_p0^n = %.4g MPa",
                        (m.A + m.B * std::pow(std::max(c.epsp, 0.0), m.n)) / 1e6);
  }
  ImGui::Checkbox("contraintes residuelles", &c.setSigma);
  if (c.setSigma) {
    ImGui::InputScalarN("xx, yy, zz [Pa]", ImGuiDataType_Double, c.sigma.data(), 3, nullptr, nullptr, "%.4g");
    ImGui::InputScalarN("yz, xz, xy [Pa]", ImGuiDataType_Double, c.sigma.data() + 3, 3, nullptr, nullptr, "%.4g");
    helpMarker("Grandes transformations seulement. Un avertissement est donne au 1er pas si elles ne sont\n"
               "pas auto-equilibrees (div sigma != 0, ou sigma n != 0 sur un bord libre).");
  }
}

} // namespace

void tabRegions() {
  ConditionsParams& b = S.cas.bc;
  if (!ImGui::CollapsingHeader("Regions, fonctions du temps, CL et CI par region (fiche 09)",
                               ImGuiTreeNodeFlags_DefaultOpen))
    return;
  ImGui::TextDisabled("Regions choisies sur les positions de reference X0 ; appliquees APRES les CL par tranche.");

  ImGui::SeparatorText("Regions");
  int del = -1;
  for (size_t k = 0; k < b.regions.size(); ++k) {
    Region& g = b.regions[k];
    ImGui::PushID(int(1000 + k));
    char head[160];
    std::snprintf(head, sizeof head, "%s%s###reg", g.name.c_str(), g.name == highlighted ? "  (surlignee)" : "");
    const bool open = ImGui::TreeNode(head);
    ImGui::SameLine();
    if (ImGui::SmallButton("Surligner")) highlightRegion(g.name);
    if (open) {
      regionEditor(g);
      if (ImGui::Button("Supprimer cette region")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) b.regions.erase(b.regions.begin() + del);
  if (ImGui::Button("Ajouter une region")) {
    Region g;
    g.name = uniqueName("region_", regionNames());
    g.shape = RegionShape::Box;
    b.regions.push_back(g);
  }

  ImGui::SeparatorText("Fonctions du temps");
  del = -1;
  for (size_t k = 0; k < b.functions.size(); ++k) {
    ImGui::PushID(int(2000 + k));
    if (ImGui::TreeNode(b.functions[k].name.c_str())) {
      functionEditor(b.functions[k]);
      if (ImGui::Button("Supprimer cette fonction")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) b.functions.erase(b.functions.begin() + del);
  if (ImGui::Button("Ajouter une fonction")) {
    TimeFunction f;
    f.name = uniqueName("f_", functionNames());
    f.kind = FuncKind::Ramp;
    f.duration = S.cas.run.tFinal / 4;
    b.functions.push_back(f);
  }

  ImGui::SeparatorText("CL par region");
  del = -1;
  for (size_t k = 0; k < b.regionBCs.size(); ++k) {
    RegionBC& c = b.regionBCs[k];
    ImGui::PushID(int(3000 + k));
    char head[200];
    std::snprintf(head, sizeof head, "CL %d : %s sur '%s'%s%s###clr", int(k + 1), kBCKinds[int(c.kind)],
                  c.region.c_str(), c.func.empty() ? "" : " x ", c.func.c_str());
    if (ImGui::TreeNode(head)) {
      bcEditor(c);
      if (ImGui::Button("Supprimer cette CL")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) b.regionBCs.erase(b.regionBCs.begin() + del);
  if (ImGui::Button("Ajouter une CL par region")) {
    RegionBC c;
    if (!b.regions.empty()) c.region = b.regions.front().name;
    b.regionBCs.push_back(c);
  }

  ImGui::SeparatorText("CI par region");
  del = -1;
  for (size_t k = 0; k < b.regionICs.size(); ++k) {
    RegionIC& c = b.regionICs[k];
    ImGui::PushID(int(4000 + k));
    char head[160];
    std::snprintf(head, sizeof head, "CI %d sur '%s'###cir", int(k + 1), c.region.c_str());
    if (ImGui::TreeNode(head)) {
      icEditor(c);
      if (ImGui::Button("Supprimer cette CI")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) b.regionICs.erase(b.regionICs.begin() + del);
  if (ImGui::Button("Ajouter une CI par region")) {
    RegionIC c;
    if (!b.regions.empty()) c.region = b.regions.front().name;
    b.regionICs.push_back(c);
  }
  // noms introuvables : signalés tout de suite
  for (const RegionBC& c : b.regionBCs)
    if (!findRegion(b.regions, c.region) || (!c.func.empty() && !findFunction(b.functions, c.func)))
      ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "CL sur '%s' : region ou fonction introuvable (ignoree)",
                         c.region.c_str());
  if (!SIM.busy())
    for (const std::string& w : solver.warnings)
      if (w.find("CL ignoree") == 0 || w.find("CI ignoree") == 0 || w.find("Pression sur") == 0 ||
          w.find("Contraintes residuelles") == 0)
        ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "%s", w.c_str());
}

} // namespace gui
