#pragma once
// =============================================================================
//  CaseIO.hpp — lecture / écriture d'un cas au format TOML (toml++)
//  (remise en ordre du logiciel, étape B ; docs/architecture_proposition.md)
//
//  Un fichier de cas décrit TOUT le calcul (voir solver/cases/*.toml et la
//  fiche docs/etapes/08_logiciel.md). Règles :
//    - unités SI partout ;
//    - toute clé absente prend sa valeur PAR DÉFAUT (CaseParams.hpp) ;
//    - une clé INCONNUE est une erreur (une faute de frappe ne passe pas en
//      silence) ; le message donne le fichier et la clé ;
//    - le matériau part d'une base ("cuivre_OFHC"…) puis chaque clé donnée
//      remplace la valeur de la base ;
//    - un même fichier sert en 2D et en 3D : l'axe "long" est le dernier axe
//      (z en 3D, y en 2D), les vecteurs s'écrivent [x, y, z] (z = 0 en 2D)
//      plus "<nom>_axe_long" ; "dx_2d" donne un dx propre à la 2D.
// =============================================================================
#include "CaseParams.hpp"

#include <string>
#include <vector>

// Lit un cas. Renvoie false (et un message dans err) si le fichier est
// illisible, mal formé, contient une clé inconnue, une valeur hors liste, ou
// est réservé à une autre dimension.
bool readCaseFile(const std::string& path, CaseParams& c, std::string& err);
bool readCaseString(const std::string& text, CaseParams& c, std::string& err, const std::string& name = "texte");

// Écrit le cas COMPLET (toutes les clés, avec commentaires et unités) :
// relire le fichier redonne exactement le même cas.
std::string caseToToml(const CaseParams& c);
bool writeCaseFile(const std::string& path, const CaseParams& c, std::string& err);

// Modifie un cas par des affectations "section.cle=valeur" (ex.
// "geometrie.dx=0.35e-3", "methode.schema=DNI", "physique.rupture=true") :
// c'est l'option --set de « spg run ». Une clé inconnue est refusée.
// "geometrie.dx" remplace aussi le dx propre à la 2D.
bool applyOverrides(CaseParams& c, const std::vector<std::string>& sets, std::string& err);

// Trouve un cas : chemin d'un fichier .toml, ou identifiant d'un cas livré
// (casesDir()/<id>.toml). Renvoie le chemin ("" si introuvable).
std::string findCase(const std::string& nameOrPath);

// Dossier des cas livrés avec le solveur (solver/cases), fixé à la compilation ;
// la variable d'environnement SPG_CASES_DIR le remplace si elle existe.
std::string casesDir();
