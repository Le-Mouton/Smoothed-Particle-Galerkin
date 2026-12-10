// =============================================================================
// gui/TabRun.cpp — onglets Simulation (lancer, suivre) et Résultats (mesures
// comparées aux références, courbes, exports VTK / CSV)
// =============================================================================
#include "gui/App.hpp"

namespace gui {

namespace {

// Courbe d'un historique (au plus ~600 points affichés)
void plot(const char* label, const std::vector<float>& v, const char* fmt, float lo = 0, float hi = 0) {
  if (v.size() < 2) return;
  const int stride = std::max<int>(1, int(v.size()) / 600);
  std::vector<float> w;
  for (size_t k = 0; k < v.size(); k += stride) w.push_back(v[k]);
  if (lo == hi) {
    lo = *std::min_element(w.begin(), w.end());
    hi = *std::max_element(w.begin(), w.end());
    if (hi <= lo) hi = lo + 1e-30f;
  }
  char ov[64];
  std::snprintf(ov, sizeof ov, fmt, v.back());
  ImGui::PlotLines(label, w.data(), int(w.size()), 0, ov, lo, hi, ImVec2(260, 60));
}

void wrapped(const ImVec4& col, const std::string& text) {
  ImGui::PushTextWrapPos(0);
  ImGui::TextColored(col, "%s", text.c_str());
  ImGui::PopTextWrapPos();
}

} // namespace

// "1 h 05 min", "3 min 20 s", "12 s"
std::string duration(double sec) {
  char b[64];
  if (!(sec < 1e9)) return "?";
  if (sec >= 3600) std::snprintf(b, sizeof b, "%d h %02d min", int(sec / 3600), int(sec / 60) % 60);
  else if (sec >= 60) std::snprintf(b, sizeof b, "%d min %02d s", int(sec / 60), int(sec) % 60);
  else std::snprintf(b, sizeof b, "%.0f s", sec);
  return b;
}

// Boutons Lancer / Pause / Reprendre / Un pas / Annuler / Réinitialiser
void runButtons() {
  const bool busy = SIM.busy();
  const bool running = SIM.state() == SimThread::RUNNING;
  if (S.generating) {
    ImGui::TextColored(ImVec4(0.4f, 0.8f, 1, 1), "Generation en cours : %s...", SIM.stage().c_str());
    ImGui::SameLine();
    if (ImGui::Button("Annuler")) SIM.cancel();
    helpMarker("La generation s'arrete a la fin de l'etape en cours (la factorisation du lissage\n"
               "ne peut pas etre interrompue en son milieu).");
    return;
  }
  if (!SIM.ready()) {
    ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Pas de particules (generation annulee ou cas vide).");
    if (ImGui::Button("Generer")) generate();
    return;
  }
  const std::string bad = unstableCombination();
  const bool refused = !bad.empty() && !S.expert && SNAP.step == 0;
  if (refused) wrapped(ImVec4(1, 0.3f, 0.3f, 1), "Methode refusee : " + bad + " (onglet Methode : changer, ou mode expert)");

  if (running) {
    if (ImGui::Button("Pause")) SIM.pause();
    helpMarker("Le calcul s'arrete apres le pas en cours ; Reprendre le continue exactement.\n"
               "En pause, les onglets de reglage sont de nouveau modifiables.");
    ImGui::SameLine();
    if (ImGui::Button("Annuler (revenir a t = 0)")) generate();
    return;
  }
  const bool finished = SNAP.done;
  if (refused || finished) ImGui::BeginDisabled();
  if (ImGui::Button(SNAP.step > 0 ? "Reprendre" : "Lancer")) startRun();
  ImGui::SameLine();
  if (ImGui::Button("Un pas")) startRun(1);
  if (refused || finished) ImGui::EndDisabled();
  ImGui::SameLine();
  if (busy) ImGui::BeginDisabled();
  if (ImGui::Button("Reinitialiser")) generate();
  if (busy) ImGui::EndDisabled();
}

// -----------------------------------------------------------------------------
void tabSimulation() {
  const bool busy = SIM.busy();
  ImGui::Text("Cas : %s", S.cas.title.c_str());
  if (busy) ImGui::BeginDisabled();
  {
    const char* kinds[6] = {"dynamique explicite", "fonctions de forme (etape 1)", "lissage (etape 2)",
                            "patch test (etape 3)", "poutre de Timoshenko (etape 3, 2D)", "spectre (etape 3)"};
    int a = static_cast<int>(S.cas.run.analysis);
    if (ImGui::Combo("Type de calcul", &a, kinds, 6)) {
      S.cas.run.analysis = static_cast<Analysis>(a);
      generate();
    }
    helpMarker("Dynamique : le calcul en temps. Les autres sont les controles des etapes 1 a 3 :\n"
               "fonctions de forme et lissage sur le nuage du cas ; patch test, poutre et spectre sur une\n"
               "grille de noeuds de la boite du cas (elasticite statique). Un seul 'pas' fait l'analyse.");
  }
  if (busy) ImGui::EndDisabled();
  if (S.cas.run.analysis != Analysis::Dynamics) {
    if (S.generating) {
      runButtons();
      return;
    }
    if (busy) ImGui::TextColored(ImVec4(0.4f, 0.8f, 1, 1), "Analyse en cours...");
    else {
      if (SNAP.done) ImGui::BeginDisabled();
      if (ImGui::Button(SNAP.done ? "Analyse faite (Reinitialiser pour refaire)" : "Lancer l'analyse")) {
        startRun(1);
        S.selectTab = 6, S.selectFrames = 2; // onglet Résultats
      }
      if (SNAP.done) ImGui::EndDisabled();
      ImGui::SameLine();
      if (ImGui::Button("Reinitialiser")) generate();
    }
    ImGui::TextWrapped("Les mesures et leurs references sont dans l'onglet Resultats.");
    return;
  }
  const bool plasticOn = S.cas.mat.plastic && S.cas.method.kin == Kinematics::LARGE;
  ImGui::TextWrapped(S.cas.run.thermalOnly ? "Conduction de la chaleur seule (mecanique figee)."
                     : plasticOn ? "Dynamique explicite, grandes transformations, plasticite J2 + Johnson-Cook."
                                 : "Dynamique explicite, elasticite (hypoelastique en grandes transformations).");
  if (S.cas.geom.shape == Shape::TaylorBar && S.cas.bc.wall && !plasticOn) {
    ImGui::PushStyleColor(ImGuiCol_ChildBg, ImVec4(0.45f, 0.05f, 0.05f, 1));
    ImGui::BeginChild("alerteTaylor", ImVec2(0, ImGui::GetTextLineHeightWithSpacing() * 4.2f), true);
    ImGui::TextColored(ImVec4(1, 0.85f, 0.3f, 1), "BARRE DE TAYLOR : RESULTAT NON VALABLE");
    ImGui::TextWrapped("Il faut la plasticite (onglet Materiau) ET les grandes transformations (onglet Methode).");
    ImGui::EndChild();
    ImGui::PopStyleColor();
  }
  if (busy) ImGui::BeginDisabled();
  ImGui::InputDouble("t final [s]", &S.cas.run.tFinal, 0, 0, "%.3e");
  if (ImGui::SliderInt("fils de calcul", &S.ompThreads, 1, std::max(1, int(std::thread::hardware_concurrency()))))
    SimThread::ompThreads = S.ompThreads;
  helpMarker("Fils OpenMP du calcul. Par defaut : nombre de coeurs - 1, pour laisser un coeur a l'interface.");
  if (busy) ImGui::EndDisabled();

  // Nombre de pas prévu : prévient avant de lancer un calcul de plusieurs heures
  if (SNAP.dt > 0 && S.cas.run.tFinal > SNAP.time) {
    const double left = (S.cas.run.tFinal - SNAP.time) / SNAP.dt;
    if (left > 2e5 && SNAP.step == 0)
      wrapped(ImVec4(1, 0.6f, 0.1f, 1),
              "Attention : environ " + std::to_string(long(left)) + " pas (dt = " + std::to_string(SNAP.dt) +
                  " s). Un impact dure quelques millisecondes : t final est-il bien en secondes ?");
  }

  runButtons();

  ImGui::Text("t = %.4e s   (pas n. %ld, dt = %.2e s)", SNAP.time, SNAP.step, SNAP.dt);
  if (S.cas.run.tFinal > 0) {
    char ov[160];
    const double frac = std::min(1.0, SNAP.time / S.cas.run.tFinal);
    if (SNAP.stepsPerSec > 0 && SNAP.dt > 0 && !SNAP.done) {
      const double left = std::max(0.0, S.cas.run.tFinal - SNAP.time) / SNAP.dt / SNAP.stepsPerSec;
      std::snprintf(ov, sizeof ov, "%.1f %%   %.0f pas/s   reste ~%s", 100 * frac, SNAP.stepsPerSec,
                    duration(left).c_str());
    } else std::snprintf(ov, sizeof ov, "%.1f %%", 100 * frac);
    ImGui::ProgressBar(float(frac), ImVec2(-1, 0), ov);
  }

  if (SNAP.diverged) wrapped(ImVec4(1, 0.3f, 0.3f, 1), SNAP.divergenceMessage);
  for (const std::string& w : SNAP.warnings) wrapped(ImVec4(1, 0.6f, 0.1f, 1), w); // Solver::checkDomain

  if (SNAP.step == 0) return;
  ImGui::SeparatorText("Bilans");
  const SimStats& d = SNAP.stats;
  if (d.negativeMasses > 0)
    ImGui::TextColored(ImVec4(1, 0.3f, 0.3f, 1), "ATTENTION : %d masse(s) lissee(s) <= 0 !", d.negativeMasses);
  ImGui::Text("Masse totale %.4e kg   |qdm| %.3e kg m/s", d.totalMass, d.momentum);
  ImGui::Text("Ec %.3e  Eint %.3e  Etot %.4e J", d.Ekin, d.Estrain, d.Etot);
  ImGui::Text("Travail exterieur %.3e J   frottement %.3e J", d.extWork, d.friction);
  ImGui::Text("Bilan d'energie : %.2e", d.balance);
  helpMarker("(E - E0 - W_ext + pertes) / max : 0 = energie conservee.\n"
             "E = E_cin + travail interieur (elastique + plastique) ; W_ext = vitesses imposees,\n"
             "pesanteur, outil ; pertes = frottement + recalculs du noyau. Fiche 08 §8.");
  const double emax = d.maxStrain;
  if (d.large) ImGui::Text("Deformation max (log) %.2f %%", 100 * emax);
  else if (emax > 0.01)
    ImGui::TextColored(ImVec4(1, 0.3f, 0.3f, 1), "Deformation max %.2f %% > 1 %% : HORS petites deformations", 100 * emax);
  else ImGui::Text("Deformation max %.3f %% (petites deformations OK)", 100 * emax);
  if (d.large) {
    ImGui::Text("Recalculs du noyau : %d   (RK degenere : %d)", d.resets, d.rkDegenerate);
    ImGui::Text("det F min : %.3f (depuis X0)   %.3f (depuis X^r)", d.minDetFtot, d.minDetF);
  }
  if (d.wall) ImGui::Text("Particules retenues par le mur : %d", d.wallContacts);
  if (d.bonds) ImGui::Text("Rupture : %ld liens rompus, %d particule(s) isolee(s)", d.bondsBroken, d.isolated);
  if (d.conduction) ImGui::Text("Conduction : %ld pas thermiques (dt_theta stable %.2e s)", d.thermalSteps, d.thermalDt);
  if (d.plastic)
    ImGui::Text("Plasticite : %d points plastiques, eps_p max %.3f, T max %.0f K", d.plasticPoints, d.epspMax, d.Tmax);
}

// -----------------------------------------------------------------------------
// Mesures du cas en cours, comparées aux références du fichier (Run.hpp)
void showMeasures() {
  if (!SNAP.started || SNAP.measures.empty()) return;
  const std::vector<Check> checks = checkReferences(S.cas, SNAP.measures);
  if (ImGui::BeginTable("mesures", 4, ImGuiTableFlags_Borders | ImGuiTableFlags_SizingFixedFit)) {
    ImGui::TableSetupColumn("mesure");
    ImGui::TableSetupColumn("valeur");
    ImGui::TableSetupColumn("reference");
    ImGui::TableSetupColumn("statut");
    ImGui::TableHeadersRow();
    for (const Check& k : checks) {
      if (k.m.name == "t" || k.m.name == "pas") continue;
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(k.m.name.c_str());
      ImGui::TableNextColumn();
      if (!k.m.notApplicable.empty()) {
        ImGui::TextDisabled("-");
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", k.m.notApplicable.c_str());
      } else {
        ImGui::Text("%.5g %s", k.m.value, k.m.unit.c_str());
      }
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(k.refText.c_str());
      if (k.hasRef && ImGui::IsItemHovered()) ImGui::SetTooltip("%s", k.ref.source.c_str());
      ImGui::TableNextColumn();
      if (!k.m.notApplicable.empty()) {
        ImGui::TextDisabled("non applicable");
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", k.m.notApplicable.c_str());
      } else if (k.hasRef) {
        const bool final = SNAP.done;
        ImGui::TextColored(k.ok ? ImVec4(0.3f, 0.9f, 0.3f, 1) : final ? ImVec4(1, 0.3f, 0.3f, 1) : ImVec4(0.8f, 0.8f, 0.8f, 1),
                           "%s", k.ok ? "OK" : final ? "ECHEC" : "(en cours)");
      }
    }
    ImGui::EndTable();
  }
}


void tabResults() {
  ImGui::SeparatorText("Mesures du cas (comparees aux references)");
  if (!SNAP.started) ImGui::TextDisabled("(lancer le calcul : onglet Simulation)");
  else if (SIM.busy()) ImGui::TextDisabled("(calcul en cours : mesures mises a jour toutes les 0,5 s)");
  showMeasures();
  if (!S.cas.expect.empty()) {
    ImGui::PushTextWrapPos(0);
    ImGui::TextDisabled("Attendu : %s", S.cas.expect.c_str());
    ImGui::PopTextWrapPos();
  }
  ImGui::TextDisabled("Les champs (|u|, von Mises, epsp, T, damage...) : fenetre 'particules' a gauche.");

  if (SNAP.histEkin.size() > 1) {
    ImGui::SeparatorText("Courbes");
    plot("E cinetique", SNAP.histEkin, "%.3e");
    plot("E interieure", SNAP.histEstrain, "%.3e");
    plot("E totale", SNAP.histEtot, "%.4e");
  }
  // onde : déplacement du bout (colonnes u_bout, u_exact des courbes du cas)
  const auto col = [](const char* name) {
    std::vector<float> v;
    const auto it = std::find(SNAP.curveHeader.begin(), SNAP.curveHeader.end(), name);
    if (it == SNAP.curveHeader.end()) return v;
    const size_t k = it - SNAP.curveHeader.begin();
    for (const auto& row : SNAP.curves)
      if (k < row.size()) v.push_back(float(row[k]));
    return v;
  };
  const std::vector<float> tip = col("u_bout"), tipEx = col("u_bout_exact");
  if (tip.size() > 1 && tipEx.size() == tip.size()) {
    const float amp = 1.2f * std::max(1e-12f, float(std::abs(S.cas.bc.v0[0]) * S.cas.geom.Lx / S.cas.mat.waveSpeed()));
    plot("u bout (calcul)", tip, "%.4f", -amp, amp);
    plot("u bout (exact)", tipEx, "%.4f", -amp, amp);
  }

  plotToolCurves(); // outils rigides (fiche 10)

  ImGui::SeparatorText("Sorties");
  const bool busy = SIM.busy();
  if (busy) ImGui::TextDisabled("(exports possibles en Pause ou a la fin du calcul)");
  if (busy) ImGui::BeginDisabled();
  ImGui::Checkbox("Export VTK automatique", &S.cas.out.autoExport);
  ImGui::InputDouble("Intervalle [s]", &S.cas.out.interval, 0, 0, "%.3e");
  if (ImGui::Button("Exporter VTK maintenant")) exportNow();
  ImGui::SameLine();
  if (ImGui::Button("Exporter CSV (mesures, courbes, cas)")) exportResultsCsv();
  if (ImGui::Button("Capture d'ecran")) {
    polyscope::ScreenshotOptions opt;
    opt.transparentBackground = false;
    opt.includeUI = true;
    const std::string png = series.dir + "/capture.png";
    polyscope::screenshot(png, opt);
    S.message = "Capture : " + png;
  }
  if (busy) ImGui::EndDisabled();
  ImGui::TextDisabled("Dossier : %s", series.dir.c_str());
  if (!busy) ImGui::Text("%d fichier(s) VTK -> %s", series.count(), series.pvdPath().c_str());
}

} // namespace gui
