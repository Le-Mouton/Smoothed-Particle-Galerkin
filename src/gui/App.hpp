// =============================================================================
// gui/App.hpp — état partagé de l'interface graphique (spg2d / spg3d)
//
// L'interface est découpée en onglets (un fichier par groupe d'onglets) :
//   App.cpp          état, construction du solveur (generate), avance, affichage
//   TabCase.cpp      onglet Cas (fichiers de solver/cases)
//   TabSetup.cpp     onglets Géométrie, Matériau, Conditions & contact, Méthode
//   TabRun.cpp       onglets Simulation et Résultats
//   TabValidation.cpp  onglet Validation (cas de référence, comme spg validate)
//   TabExplore.cpp   onglet Explorer la méthode (outils des étapes 1 à 3)
//   Capture.cpp      modes sans interaction (--batch, --capture)
// Le CAS (tous les réglages du calcul) est dans S.cas : les onglets le
// modifient, buildSolver() construit le solveur à partir de lui. Rien d'autre
// ne règle le solveur.
// =============================================================================
#pragma once
#include "CaseIO.hpp"
#include "CaseParams.hpp"
#include "Cases.hpp"
#include "Config.hpp"
#include "Dynamics.hpp"
#include "Elasticity.hpp"
#include "Geometry.hpp"
#include "Material.hpp"
#include "Neighbors.hpp"
#include "RKShape.hpp"
#include "Run.hpp"
#include "SimThread.hpp"
#include "Solver.hpp"
#include "VtkWriter.hpp"

#include "imgui.h"
#include "polyscope/pick.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace gui {

// Tout l'état de l'interface. Le CAS (tous les réglages du calcul) est dans
// S.cas : les panneaux le modifient, buildSolver() construit le solveur à
// partir de lui (CaseParams.hpp). Rien d'autre ne règle le solveur.
struct AppState {
  CaseParams cas;                 // le cas en cours (géométrie, matériau, méthode, physique, CL…)
  std::vector<Material> presets = materialPresets();
  int matIndex = 1;               // matériau choisi dans la liste (-1 : modifié)

  bool expert = false;
  int selectTab = -1;             // onglet à ouvrir (captures, liens entre onglets), -1 : aucun
  int selectFrames = 0;           // ... pendant encore selectFrames images            // mode expert : autorise les combinaisons de méthode instables

  // Simulation (le calcul tourne dans le fil de travail SIM : SimThread.hpp)
  double nextOutput = 0.0; // prochain instant d'export [s] (lu par le fil de travail)
  bool generating = false; // une génération est en cours : finishGenerate() à sa fin
  std::string enableField; // champ à afficher quand la génération sera finie
  int ompThreads = 0;      // fils OpenMP du calcul (réglé au démarrage : cœurs - 1)

  // Visualisation
  bool showNeighbors = false;
  int picked = 0;
  int smoothField = 1; // champ test du panneau "Lissage SPG" (1 = damier)

  // Cas "onde dans une barre" (étape 4) : courbe du bout de la barre
  bool waveCase = false;

  // Fichier du cas (onglet Cas)
  std::string casePath;     // fichier d'où vient le cas ("" : cas du code)
  std::string caseSnapshot; // le cas tel qu'au chargement / dernier enregistrement (détection "modifié")
  char saveName[128] = "mon_cas";
  // "Enregistrer sous" un NOUVEAU nom : titre / attendu à réécrire, et les
  // références du cas d'origine ne sont gardées que si on le demande
  std::string saveNameSeen;  // nom vu au dernier affichage (détection d'un changement)
  char saveTitle[256] = "";
  char saveExpect[512] = "";
  bool saveKeepRefs = true;
  char openPath[512] = "";

  std::string message; // dernier message affiché en bas
};

extern AppState S;
// Le calcul (fil de travail). solver et RUN sont CEUX de SIM : ne les lire
// que si !SIM.busy() ; pendant un calcul, l'interface n'affiche que SNAP.
extern SimThread SIM;
extern Solver& solver;
extern std::unique_ptr<CaseRun>& RUN; // le calcul en cours (pas, mesures : Run.hpp)
extern SimSnapshot SNAP;               // dernier instantané reçu du fil de travail
extern VtkSeries series;
extern const char* kCloud;
extern const char* kAxisNames[3];

// --- App.cpp ---
Eigen::MatrixXd toMatrix(const std::vector<Vec>& v);
polyscope::PointCloud* registerCloud(const std::string& name, const Eigen::MatrixXd& P);
void showPsi(const std::string& name, int K);
void updateNeighborView();
void addRKQuantities();
Eigen::VectorXd smoothingTestField(int kind);
void showSmoothingTest(polyscope::PointCloud* cloud, int kind);
void updateView();
void generate();        // lance la génération (fil de travail)
void finishGenerate();  // à la fin de la génération : nuage Polyscope, champs RK
void pollWorker();      // à chaque image : messages, instantané, fin de génération
void startRun(long maxSteps = -1); // Lancer / Reprendre (maxSteps = 1 : un pas)
void waitWorker();      // attend la fin du travail (captures, sans fenêtre)
void loadCase(const CaseParams& c, const std::string& path = "");
void syncSettings();
void exportNow();
void exportResultsCsv();
void loadNamed(const CaseParams& fallback);
void taylorPreset(bool plastic = true);
void wavePreset();
bool inputVec(const char* label, Vec& v, const char* fmt = "%.4g");
void handlePicking();
void helpMarker(const char* text);

// --- onglets ---
void loadCaseFile(const std::string& path);
void scanCaseFiles();
void tabCase();
void tabGeometry();
void tabMaterial();
void tabConditions();
void tabRegions(); // TabRegions.cpp (fiche 09), appelé dans tabConditions
void highlightRegion(const std::string& name); // colore la région sur le nuage
void tabTools();         // TabTools.cpp (fiche 10) : outils rigides, appelé dans tabConditions
void updateToolMeshes(); // dessine les outils à leur position (SNAP.toolPos)
void plotToolCurves();   // courbes effort-course des outils (onglet Résultats)
void tabMethod();
std::string unstableCombination(); // "" si la méthode choisie est sûre (TabSetup.cpp)
void tabSimulation();
void tabResults();
void showMeasures();
void tabValidation();
void validationTick(); // fait avancer la validation en cours (à chaque image)
void validationRunAll(); // met en file tous les cas livrés (capture de contrôle)
bool validationBusy();
void tabExplore();

// --- Capture.cpp : modes sans interaction ; -1 si aucun ---
int runBatch();
int runCapture(int argc, char** argv);     // --capture <png> [cas] [onglet]
int runScenario();                         // --scenario : enchaînements de l'interface
extern const char* kTabNames[];
extern const int kTabCount;

} // namespace gui
