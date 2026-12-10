#pragma once
// =============================================================================
//  Run.hpp — faire tourner un cas jusqu'au bout et le MESURER
//  (remise en ordre du logiciel, étape C ; docs/architecture_proposition.md)
//
//  CaseRun enchaîne les pas (mécaniques, ou thermiques seuls pour un cas de
//  diffusion), enregistre ce qu'il faut pendant le calcul (bout de la barre,
//  force de l'outil, énergies) et calcule à la fin les MESURES du cas :
//    toujours        : t, pas, diverge, eps_p_max, T_max
//    avec la rupture : liens_rompus, particules_isolees
//    sur demande     : [sorties] mesures = [...] du fichier de cas
//                      (liste : measureCatalog()).
//  checkReferences() compare les mesures aux valeurs [reference] du cas.
//  Même code pour « spg run », « spg validate » et l'interface.
// =============================================================================
#include "CaseParams.hpp"

#include <string>
#include <utility>
#include <vector>

class Solver;

struct Measure {
  Measure(std::string n = "", double v = 0.0, std::string u = "", std::string na = "")
      : name(std::move(n)), value(v), unit(std::move(u)), notApplicable(std::move(na)) {}
  std::string name;
  double value = 0.0;
  std::string unit;
  // non vide : la mesure n'a pas de sens pour ce cas (ex. erreur_bout sans
  // solution exacte) ; la raison est affichée au lieu d'une valeur
  std::string notApplicable;
};

// Tableau de valeurs (une ligne par particule, ou par mode...) écrit en CSV
// pour les figures (tools/figures/*.py)
struct Table {
  std::string name;                 // nom du fichier sans .csv : "particules", "spectre"
  std::vector<std::string> cols;
  std::vector<std::vector<double>> rows;
  bool write(const std::string& path) const;
};

struct Check {
  Measure m;
  bool hasRef = false;
  Reference ref;
  bool ok = true;            // (une mesure non applicable n'est ni OK ni en échec)
  std::string refText; // "17.35e-3 ± 2 %", "<= 0.05"…
};

class CaseRun {
public:
  // s doit avoir été construit par buildSolver(c, s)
  CaseRun(const CaseParams& c, Solver& s);

  double timeStep() const;  // pas de temps du prochain pas [s]
  void step();              // un pas + enregistrements
  bool done() const;        // t >= t_final ou calcul divergé (analyse : faite)
  bool started() const;     // au moins un pas fait (ou l'analyse faite)
  void runToEnd();          // step() jusqu'à done()

  std::vector<Measure> measures() const;

  // Tableaux pour les figures : « particules » (état final : X0, x, v, |u|,
  // von Mises, eps_p, T, damage...) ou ceux de l'analyse (Analyses.hpp)
  std::vector<Table> tables() const;

  // Courbes (une ligne tous les recordEvery pas) : t, E_cin, W_int, W_plast,
  // T_max, eps_p_max, liens rompus (+ u_bout, u_exact pour l'onde ; Fx, Fy de l'outil)
  std::vector<std::string> curveHeader;
  std::vector<std::vector<double>> curves;
  int recordEvery = 20;

private:
  const CaseParams& c_;
  Solver& s_;
  bool want(const char* m) const;
  void record();
  double E0_ = 0.0;
  bool tip_ = false, tool_ = false; // fixés à la construction : colonnes des courbes stables
  // onde : bout de la barre
  double tipErr2_ = 0.0, tipL_ = 0.0;
  long tipN_ = 0;
  double tipU_ = 0, tipUex_ = 0;
  // outil : force moyennée par fenêtres de 50 pas (comme l'ancien cut_2d, archive_2026-12-09/tools/cut_run.cpp)
  Vec toolI_ = Vec::Zero(), toolF_ = Vec::Zero();
  double toolT_ = 0.0, toolFxSum_ = 0.0;
  long toolN_ = 0, toolSince_ = 0;
  double thermalE0_ = 0.0;
  // analyses des étapes 1 à 3 (Analyses.hpp) : faites en un seul step()
  bool analysisDone_ = false;
  std::vector<Measure> analysis_;
  std::vector<Table> analysisTables_;
  // bloc en rotation : moment cinétique initial
  double L0_ = 0.0;
  // outils rigides (fiche 10) : impulsions au dernier enregistrement, effort max, historique
  std::vector<Vec> tImp_;
  std::vector<Eigen::Vector3d> tAng_;
  std::vector<double> tT_, tFmax_;
  std::vector<std::vector<std::vector<double>>> tHist_;
  void toolWindow(size_t k, Vec& F, double& torque);
  // arête de coupe (fiche 11) : moyennes sur la 2e moitié du calcul (régime établi)
  struct CutStats {
    double h = 0;              // épaisseur coupée [m]
    double Fc = 0, Ff = 0;     // sommes des efforts de coupe / d'avance [N/m]
    int nF = 0;
    double r = 0;              // somme des rapports de copeau
    int nR = 0;
  };
  std::vector<CutStats> cut_;
};

// Mesures disponibles pour [sorties] mesures : (nom, description)
const std::vector<std::pair<std::string, std::string>>& measureCatalog();

// "" si la mesure a un sens pour ce cas, sinon la raison (ex. erreur_bout :
// la solution exacte ne vaut que pour la barre encastrée d'un côté, lancée selon x)
std::string measureApplicability(const std::string& name, const CaseParams& c);

// Texte de statut d'un contrôle : "OK", "ECHEC", "non applicable" ou ""
std::string checkStatus(const Check& k);

// Fichiers de sortie communs à « spg run » et à l'interface :
//   courbes.csv : une ligne tous les recordEvery pas (curveHeader)
//   mesures.csv : mesure, valeur, unité, référence, statut, source
bool writeCurvesCsv(const std::string& path, const CaseRun& run);
bool writeMeasuresCsv(const std::string& path, const std::vector<Check>& checks);

// Compare les mesures aux références du cas valables dans cette dimension
std::vector<Check> checkReferences(const CaseParams& c, const std::vector<Measure>& ms);

// Taylor : longueur finale, diamètre du pied, largeur à 0.2 L0 [m]
void taylorShape(const Solver& s, const CaseParams& c, double& Lf, double& Df, double& W);

// Nombre de morceaux "réels" (composantes connexes des liens restants ayant
// plus de 5 % des particules)
int countPieces(const Solver& s);
