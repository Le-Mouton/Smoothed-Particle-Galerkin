#pragma once
// =============================================================================
//  SimThread.hpp — le calcul dans un FIL DE TRAVAIL (l'interface ne se fige plus)
//
//  Avant, l'interface faisait elle-même la génération (voisins, RK, lissage)
//  et les pas de temps, entre deux images : pendant ce temps la fenêtre ne
//  répondait plus (roue multicolore de macOS). Maintenant :
//
//    fil de l'interface                    fil de travail (SimThread)
//    ------------------                    --------------------------
//    generate(cas)  ───────────────────►  buildSolver + CaseRun
//    start()        ───────────────────►  pas, pas, pas... (jusqu'à t_final,
//    pause() / cancel() (drapeau) ─────►    Pause ou Annuler : vérifié à chaque pas)
//    latest(instantané) ◄──────────────  toutes les ~40 ms : COPIE des positions,
//                                          champs, bilans, courbes, mesures
//
//  Règle : PENDANT un travail, le fil de l'interface ne lit JAMAIS solver ni
//  run (le fil de travail les modifie) : il n'affiche que l'instantané. Quand
//  busy() est faux, le fil de travail est arrêté et l'interface peut lire et
//  modifier solver, run et cas librement (exports, onglet Explorer...).
//
//  Le calcul fait EXACTEMENT les mêmes opérations que « spg run » (CaseRun::step) :
//  le fil ne change pas les résultats (test_simthread le vérifie au bit près).
//
//  Variables globales du noyau (Kernel.hpp : support boîte, axe dilaté) : elles
//  sont partagées par tout le programme. Deux calculs (simulation + onglet
//  Validation) tournent donc à tour de rôle, par tranches de ~30 ms, sous le
//  verrou computeMutex(), chacun remettant ses propres valeurs au début de sa
//  tranche (applyKernelGlobals).
// =============================================================================
#include "CaseParams.hpp"
#include "Run.hpp"
#include "Solver.hpp"

#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

// Verrou des calculs : le tenir pour toute utilisation du noyau (Kernel.hpp)
// depuis un autre fil que celui d'un SimThread (ex. onglet Explorer).
std::mutex& computeMutex();

// Bilans affichés par l'onglet Simulation (copiés du solveur)
struct SimStats {
  int negativeMasses = 0;
  double totalMass = 0, momentum = 0;
  double Ekin = 0, Estrain = 0, Etot = 0, extWork = 0, friction = 0, balance = 0;
  bool large = false;
  double maxStrain = 0;
  int resets = 0, rkDegenerate = 0;
  double minDetFtot = 1, minDetF = 1;
  bool wall = false;
  int wallContacts = 0;
  bool bonds = false;
  long bondsBroken = 0;
  int isolated = 0;
  bool conduction = false;
  long thermalSteps = 0;
  double thermalDt = 0;
  bool plastic = false;
  int plasticPoints = 0;
  double epspMax = 0, Tmax = 0;
};

// Instantané : tout ce que l'interface affiche, copié par le fil de travail
struct SimSnapshot {
  long serial = 0;          // augmente à chaque nouvel instantané
  bool valid = false;       // solveur prêt (généré, non annulé)
  // particules (si SimThread::snapshotFields)
  int n = 0;
  double dx = 0;
  std::vector<Vec> x, v;
  std::vector<double> u, vonMises, epsp, T, epspRate, damage, bcType, strain;
  std::vector<double> contact, contactEver; // outils (fiche 10) : n° de l'outil, 0 : aucun
  // temps
  double time = 0, dt = 0, tFinal = 0;
  long step = 0;
  bool started = false, done = false, diverged = false;
  std::string divergenceMessage;
  std::vector<std::string> warnings;
  double stepsPerSec = 0;   // vitesse du calcul (pas par seconde)
  SimStats stats;
  // courbes : énergies (un point par pas) et courbes du cas (CaseRun::curves)
  std::vector<float> histEkin, histEstrain, histEtot;
  std::vector<std::string> curveHeader;
  std::vector<std::vector<double>> curves;
  // mesures (recalculées au plus toutes les 0,5 s, et à la fin)
  std::vector<Measure> measures;
  // outils rigides (fiche 10) : position actuelle c [m] et rotation propre [rad]
  std::vector<Vec> toolPos;
  std::vector<double> toolAngle;
};

class SimThread {
public:
  enum State { IDLE, GENERATING, RUNNING };

  // Le calcul. À ne lire / modifier que quand busy() est faux.
  CaseParams cas;   // copie du cas calculé (run lit celle-ci, pas celle de l'interface)
  Solver solver;
  std::unique_ptr<CaseRun> run;

  bool snapshotFields = true; // copier les champs des particules (faux : onglet Validation)
  static int ompThreads;       // fils OpenMP de chaque calcul (0 : défaut d'OpenMP)

  // Appelés par le fil de travail : avant chaque pas (exports automatiques)
  // et à la fin d'un travail. Ils peuvent lire solver / run.
  std::function<void(SimThread&)> beforeStep, afterJob;

  ~SimThread();

  // --- depuis le fil de l'interface (retour immédiat) ---
  void generate(const CaseParams& c); // construit le solveur (arrête le travail en cours)
  void start(long maxSteps = -1);      // calcule jusqu'à done(), Pause, ou maxSteps pas
  void pause();                        // s'arrête après le pas en cours
  void cancel();                       // pause, et abandonne une génération en cours
  void wait();                         // attend la fin du travail en cours
  State state() const { return state_.load(); }
  bool busy() const { return state_.load() != IDLE; }
  bool ready() const { return ready_.load(); }        // solveur prêt à calculer
  std::string stage() const;                          // étape de la génération en cours
  bool latest(SimSnapshot& out);                      // copie le dernier instantané s'il est nouveau
  void post(const std::string& msg);                  // message pour l'interface (n'importe quel fil)
  bool takeMessage(std::string& msg);

  // Instantané fait maintenant (fil de travail, ou interface quand !busy())
  void snapshotNow(bool withMeasures);

private:
  void join();
  void jobGenerate(CaseParams c);
  void jobRun(long maxSteps);
  std::thread th_;
  std::atomic<State> state_{IDLE};
  std::atomic<bool> stop_{false}, ready_{false};
  mutable std::mutex mtx_;  // protège snap_, stage_, msg_
  SimSnapshot snap_;
  long serial_ = 0;
  std::string stage_, msg_;
  bool hasMsg_ = false;
  double stepsPerSec_ = 0;
};
