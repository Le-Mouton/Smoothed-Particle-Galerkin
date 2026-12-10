# Solveur SPG — Smoothed Particle Galerkin

Solveur C++17 de la méthode **Smoothed Particle Galerkin (SPG)**, avec une interface
graphique (Polyscope + Dear ImGui), une commande sans fenêtre (`spg`), des fichiers de cas
lisibles (TOML) et un export VTK pour ParaView.

> **État (9 décembre 2026)** : les étapes 1 à 7c de la méthode sont écrites et chacune a un
> cas de validation (`spg validate`, onglet Validation) : fonctions de forme RK, lissage,
> élasticité statique, dynamique explicite MC-SPG, grandes transformations, plasticité
> Johnson-Cook, frottement et EOS, rupture par liens, conduction. La suite concerne le
> **réalisme physique** (constantes du matériau, régularisation de la rupture, campagne de
> validation contre des essais) : voir la fiche 08 § 7-8 pour les limites actuelles.

## Prérequis (macOS)

```bash
brew install cmake eigen libomp
```

- Compilateur C++17 (Apple clang, livré avec les Command Line Tools : `xcode-select --install`)
- CMake ≥ 3.25
- Eigen 3.4 ou plus récent
- libomp (facultatif : parallélisation OpenMP ; sans elle le code compile en séquentiel)
- Polyscope v2.6.1 est **téléchargé automatiquement** par CMake (connexion Internet nécessaire à la
  première configuration).

## Compiler

Depuis le dossier `solver/`, en **Release** (optimisé : c'est la version à utiliser pour calculer) :

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release && cmake --build build/release -j
```

(Le dossier `build/` seul sert à une compilation **Debug**, lente mais pratique pour déboguer :
`cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug && cmake --build build -j`.)

Programmes produits dans `build/release/` :

| programme | rôle |
|---|---|
| `spg` | **la commande principale, sans fenêtre** : liste, calcule et valide les cas (choisit 2D/3D) |
| `spg3d`, `spg2d` | l'interface graphique (Polyscope), 3D et 2D (déformations planes) |
| `spg_3d`, `spg_2d` | ce que lance `spg` (on peut aussi les appeler directement) |
| `test_*` | les tests (`ctest`) |

Pour n'en compiler qu'une dimension : `-DSPG_DIM=2` ou `-DSPG_DIM=3`. Sans OpenMP : `-DSPG_USE_OPENMP=OFF`.

## Guide d'utilisation

### 1. Regarder un cas dans l'interface

```bash
./build/release/spg2d       # 2D : rapide, pour découvrir (spg3d pour la 3D)
```

1. Onglet **Cas** : cliquer sur un cas, par exemple « Etape 6 : Barre de Taylor cuivre ».
   Les particules apparaissent ; l'« attendu » dit ce qu'on doit observer.
2. Onglet **Simulation** : **Lancer**. La barre d'avancement, les alertes (en orange) et
   les bilans (énergie, déformation) se mettent à jour.
3. À gauche, **Structures → particules** : cliquer sur un champ (`epsp`, `von Mises`,
   `damage`, `T`…) et cocher *Enabled* pour le voir en couleur.
4. Onglet **Resultats** : les mesures (Lf, Df…) comparées aux références (OK / ECHEC),
   les courbes d'énergie, et **Exporter CSV** (`mesures.csv`, `courbes.csv`,
   `particules.csv`, `cas.toml`) ou **VTK** (pour ParaView).
5. Pour essayer une variante : changer une valeur dans Geometrie, Materiau, Conditions ou
   Methode (une étoile * apparaît après le nom du cas), **Appliquer (regenerer)** si
   demandé, puis relancer. **Enregistrer sous** (onglet Cas) en fait un nouveau fichier.

### 2. Calculer sans fenêtre

```bash
./build/release/spg list                              # les cas, par étape
./build/release/spg run taylor_cuivre                 # calcule, mesure, compare aux références
./build/release/spg run taylor_cuivre --set geometrie.dx=0.35e-3   # une valeur changée
./build/release/spg show taylor_cuivre                # le cas complet, toutes les clés commentées
./build/release/spg validate                          # tous les cas à références, 3D puis 2D
```

`spg` choisit tout seul la 2D pour un cas réservé à la 2D (`--2d` / `--3d` pour forcer).
`spg run` écrit dans `output/<cas>_<dim>d/` : `cas.toml` (le cas exact calculé, pour le
refaire), `mesures.csv`, `courbes.csv`, `particules.csv`, `journal.txt` et la série VTK
(`<cas>.pvd`, à ouvrir dans ParaView ; filtre conseillé : *Point Gaussian*).

### 3. Créer son propre cas

1. Partir d'un cas proche : `./build/release/spg show taylor_cuivre > cases/mon_cas.toml`,
   ou « Enregistrer sous » dans l'interface. Un fichier peut aussi être très court : toute
   clé absente garde sa valeur par défaut (exemple commenté : `cases/exemple_encastrement_rupture.toml`).
2. Changer `id` (le même que le nom du fichier), `titre`, `attendu`, puis les valeurs.
   Unités **SI** partout. Une clé mal écrite est refusée avec la ligne et la raison.
3. `./build/release/spg run mon_cas`, ou l'onglet Cas → « actualiser » dans l'interface.
4. Quand on sait ce qu'on attend, ajouter des `[[reference]]` : le cas entre alors dans
   `spg validate` (et dans l'onglet Validation avec « Inclure mes cas »).

Le format complet, les mesures disponibles et les garde-fous sont dans
[la fiche 08](docs/etapes/08_logiciel.md).

### 4. Vérifier que tout marche

- `./build/release/spg validate` (ou l'onglet **Validation** → Tout lancer) : un cas par
  étape de la méthode, comparé à ses références ;
- `ctest --test-dir build/release -j3` : les tests unitaires et la validation.

## Les cas livrés

| étape | cas | ce qu'il montre |
|---|---|---|
| 1 | `fonctions_forme` | fonctions RK exactes pour les champs linéaires, grille perturbée |
| 2 | `lissage` | A = P P conserve les champs linéaires, efface le damier ; masse m_RS |
| 3 | `patch_test`, `poutre_timoshenko` (2D), `spectre` | élasticité statique contre l'exact ; modes parasites DNI / SPG |
| 4 | `onde_barre` | onde élastique contre la solution exacte |
| 4-5 | `taylor_elastique` | barre de Taylor sans plasticité : elle rebondit (non physique) |
| 5 | `bloc_rotation`, `barre_tiree` | grandes transformations : rotation sans déformation, σ = E' ln λ |
| 6 | `taylor_cuivre`, `taylor_aluminium` | barre de Taylor plastique (Johnson-Cook) |
| 7a | `taylor_frottement_eos` | frottement au mur + EOS de Mie-Grüneisen |
| 7b | `eprouvette_traction`, `coupe_orthogonale` (2D), `exemple_encastrement_rupture` | rupture par liens, coupe (`coupe_orthogonale` : ancien outil plan, gardé pour la non-régression ; **remplacé** par `coupe_orthogonale_al6061`, fiche 11) |
| 7c | `diffusion_1d` | conduction contre la solution exacte |
| 9 | `deplacement_impose_demi` | régions nommées, appui glissant, déplacement imposé × table f(t), couche pré-écrouie (ce n'est pas un poinçonnement : la zone pilotée fait partie de la pièce, sans contact) |
| 10 | `poinconnage_tole` (2D), `indentation_sphere` (3D) | **outils rigides avec contact** `[[outil]]` : poinçon, matrice, serre-flan, bille ; courbes effort-course ; le flan se détache ; empreinte après décharge |
| 11 | `coupe_orthogonale_al6061`, `fraisage_dent_al6061`, `fraisage_dent_avalant_al6061` (2D), `fraisage_profil_3d_al6061` (3D) | **coupe** de l'Al 6061-T6 par une arête rigide (copeau, Fc, Ff, Kc, rapport de copeau, angle de cisaillement contre Merchant et Lee-Shaffer) ; **une dent de fraise** Ø 10 mm, 8000 tr/min, en opposition et en avalant (Fc(ψ) contre Kc h(ψ)) ; **fraisage de profil 3D** (fraise 2 dents Ø 4 mm, ae 1 mm, ap 2 mm, vitesses × 10, dx = 0,25 mm : qualitatif). Pas de `[[reference]]` : ils sont dans l'onglet Cas, pas dans Validation |

Les étapes 1 à 3 sont des **analyses** (`[simulation] analyse = ...`) : pas de calcul en
temps, un seul « pas » fait le contrôle (fiche 08 § 10).

## L'interface graphique

```bash
./build/release/spg3d      # ou spg2d
```

Un panneau à onglets, à droite de la vue :

| Onglet | Rôle |
|---|---|
| Cas | les fichiers de `cases/` par étape (un clic = charger) ; Enregistrer sous, Recharger ; une étoile * signale un cas modifié |
| Geometrie | forme (boîte / cylindre / barre de Taylor), dimensions, `dx`, symétrie → **Appliquer (regenerer)** ; contrôles RK |
| Materiau | matériau de base, élasticité, plasticité Johnson-Cook, EOS, rupture, conduction |
| Conditions | CL par tranche (encastrée / vitesse imposée, avec montée en vitesse `t_rampe`), vitesse initiale, gravité, mur, outil ; **régions nommées** (bouton *Surligner* : particules de la région en rouge), **fonctions du temps** (tracé f(t)), **CL et CI par région** (fiche 09) ; **outils rigides** `[[outil]]` (fiche 10 : forme, position, axe, mouvement, frottement), dessinés dans la vue à leur position |
| Methode | schéma DNI / MC-SPG, cinématique, `d`, pas de temps ; « Avancé » replié ; combinaisons instables refusées (sauf mode expert) |
| Simulation | Lancer / Pause / Reprendre / Un pas / Annuler, avancement (pas/s, temps restant), alertes, bilans. Le calcul tourne dans un fil à part : la fenêtre ne se fige plus, les réglages sont verrouillés pendant le calcul (Pause pour modifier) |
| Resultats | mesures comparées aux références (OK / ECHEC), courbes, courbe effort-course de chaque outil, export VTK et CSV (`mesures.csv`, `courbes.csv`, `outil_<nom>.csv`, `cas.toml`) |
| Validation | les cas de référence étape par étape |
| Explorer | outils des étapes 1 à 3 : voisins et Psi d'une particule, lissage, élasticité statique, spectre |

Les champs affichés (|u|, von Mises, epsp, T, damage, bcType, vitesse) s'activent dans la fenêtre
**Structures → particules** à gauche (cliquer sur le nom du champ puis cocher *Enabled*).
Les sorties de l'interface vont dans `output/<cas>_<dim>d_interface/`.

Unités : **SI partout** (m, kg, s, Pa). 1 mm = 0.001 m, 1 µs = 1e-6 s.

Capture de contrôle (sans interaction) :

```bash
./build/release/spg2d --capture capture.png exemple_encastrement_rupture Resultats
./build/release/spg2d --capture validation.png - Validation   # rejoue tous les cas livrés
```

charge le cas (ou aucun avec `-`), le calcule jusqu'au bout, ouvre l'onglet demandé et
enregistre l'image. `./build/release/spg2d --scenario` rejoue les enchaînements de
l'interface (Lancer, Pause, regénérer, Validation pendant le calcul, Annuler) sans
intervention.

## Les figures (scripts Python)

```bash
python3 tools/figures/toutes.py      # -> output/figures/*.png (~30 s)
```

Chaque script de `tools/figures/` lance un cas avec `spg run` et dessine à partir des CSV
(`particules.csv`, `courbes.csv`, `mesures.csv`). Détails : fiche 08 § 11.
Les calculs de la fiche 11 sont longs et ne sont pas dans `toutes.py` :
`python3 tools/figures/fiche11_coupe.py` (≈ 1 h 30, surtout h/dx = 20) et
`python3 tools/figures/fiche11_fraisage.py` (≈ 3 h par sens de rotation) et
`python3 tools/figures/fiche11_fraisage3d.py` (fraisage de profil 3D, ≈ 27 min).

## Tests

```bash
ctest --test-dir build/release --output-on-failure -j3
```

Environ 2 min 30 en Release (28 tests). `test_regions_2d`/`3d` vérifient les régions, fonctions du temps, CL et CI par région contre des solutions analytiques (fiche 09 § 7). `test_tools_2d`/`3d` vérifient les outils rigides : distances signées, mur = outil plan au bit près, Hertz, poinçon plat, frottement F_t = μ N, non-pénétration, bilan d'énergie (fiche 10 § 7), distances exactes de l'arête de coupe et de la fraise 2D et 3D, garde-fou « outil dans la matière au départ » et pré-trou (fiche 11). `test_simthread_2d`/`3d` vérifient le calcul dans un fil de travail (Pause, Annuler : résultat identique au calcul direct). `test_cases_2d`/`3d` vérifient la mécanique des cas (valeurs par
défaut, aucune option d'un cas qui reste dans le suivant, lecture/écriture des fichiers TOML,
fichiers faux refusés) ; `validation_2d`/`3d` lancent `spg validate --livres` (les cas livrés,
une par étape de 1 à 7c, comparés à leurs références).

Lance `test_rk_2d`/`3d` (fonctions de forme RK : reproduction linéaire, gradients, ordre de
convergence) et `test_smoothing_2d`/`3d` (lissage A = P P, masse, solveurs, atténuation, temps
de calcul ; environ 15 s en 3D) et `test_elasticity_2d`/`3d` (élasticité statique : damier,
patch test, spectre, poutre de Timoshenko ; 8 s en Release, environ 1 min 30 en Debug) et
`test_dynamics_2d`/`3d` (dynamique explicite : masses lissées, conservation, onde dans une barre
contre la solution exacte, modes parasites, VCI, variantes de Pan et al. 2019 ; 20 s / 8 s en
Release, 3 min 20 / 1 min 15 en Debug). Les courbes des tests de l'étape 4 se refont avec :

```bash
mkdir -p /tmp/e4 && ./build/release/test_dynamics_2d /tmp/e4 && python3 tools/plot_etape4.py /tmp/e4 docs
```

Les explications de chaque étape du modèle sont dans
[`docs/etapes/`](docs/etapes/) :

- [Étape 1 : fonctions de forme RK](docs/etapes/01_fonctions_de_forme.md)
- [Étape 2 : lissage du déplacement (matrice A) et masse](docs/etapes/02_lissage_et_masse.md)
- [Étape 3 : élasticité statique, modes parasites, DNI contre SPG](docs/etapes/03_elasticite_statique.md)
- [Étape 4 : dynamique explicite, MC-SPG, VCI](docs/etapes/04_dynamique_mcspg.md)
- [Étape 5 : grandes transformations](docs/etapes/05_grandes_deformations.md)
- [Étape 6 : plasticité Johnson-Cook, barre de Taylor](docs/etapes/06_plasticite_johnson_cook.md)
- [Étape 6 bis : précision de la barre de Taylor](docs/etapes/06b_precision_taylor.md)
- [Étape 7a : frottement au mur, EOS de Mie-Grüneisen](docs/etapes/07a_frottement_eos.md)
- [Étape 7b : rupture par liens](docs/etapes/07b_rupture_liens.md)
- [Étape 7c : conduction de la chaleur](docs/etapes/07c_conduction.md)
- [Le logiciel : fichiers de cas, commande spg, mesures et références](docs/etapes/08_logiciel.md)
- [Régions nommées, fonctions du temps, CL et CI par région](docs/etapes/09_regions_CL_CI.md)
- [Outils rigides et contact](docs/etapes/10_outils_rigides_contact.md)
- [Vers le fraisage : coupe orthogonale, une dent de fraise](docs/etapes/11_coupe_fraisage.md)

## Architecture du code

```
src/
  Config.hpp      DIM (2 ou 3, fixé à la compilation), types Vec et Mat (Eigen)
  Particles.*     ParticleSet : un tableau par champ (x, v, m, sigma, ...) + voisins CSR
                  + fonctions de forme psi / dpsi alignées sur les voisins
  Kernel.hpp      noyau B-spline cubique phi et son gradient
  RKShape.*       fonctions de forme RK (reproduction linéaire) et leurs gradients
  Smoothing.*     lissage SPG : P, A = P P, solveur (BiCGSTAB ou LU), masse m_RS
  Elasticity.*    élasticité linéaire statique (étape 3) : C, B, rigidité K (DNI), système
                  SPG, conditions aux limites, spectre, poutre de Timoshenko
  Dynamics.*      dynamique explicite (étape 4) : différences centrées, DNI ou MC-SPG
                  (masse lissée, vitesse lissée gather / mise à jour scatter), énergies
  VCI.*           correction d'intégration VCI (option) : normales de bord, gradients test
  Material.hpp    matériau élasto-plastique de Johnson-Cook + préréglages
  Plasticity.*    retour radial J2 + Johnson-Cook (étape 6)
  Eos.hpp         pression de Mie-Grüneisen (étape 7a)
  Geometry.*      création des particules sur une grille régulière (V0 = dx^DIM, m = rho0·V0)
  Neighbors.*     grille de cellules + liste des voisins dans le rayon a = d·dx
  Solver.*        init() et step(dt) : appelle ExplicitDynamics (étape 4)
  CaseParams.*    TOUS les paramètres d'un calcul (un seul struct) + buildSolver(), le
                  seul chemin « cas -> solveur prêt »
  Cases.*         les cas de référence écrits en C++ (source des fichiers de cases/)
  CaseIO.*        lecture / écriture des fichiers de cas TOML, --set
  Regions.*       régions nommées (boîte, cylindre, sphère, demi-espace, surface libre,
                  tranche, et / ou / sauf), fonctions du temps, normales et aires de la
                  surface libre (fiche 09)
  Tools.*         outils rigides [[outil]] : distance signée des formes (plan, sphère,
                  cylindre, poinçon, cône, matrice, arête de coupe, fraise), vitesse de
                  surface (fiches 10 et 11) ; le
                  contact est dans Dynamics.cpp (toolsOnVhat)
  Run.*           CaseRun : pas de temps, mesures (Lf, Df, W, ...), comparaison aux références
  SimThread.*     le calcul dans un fil de travail (interface) : Pause, Annuler, instantanés
  VtkWriter.*     export .vtu (XML ASCII) + .pvd (série temporelle)
  main.cpp        fenêtre Polyscope et barre d'onglets (programmes spg2d / spg3d)
  gui/            les onglets de l'interface (App : état partagé ; TabCase, TabSetup, TabRegions,
                  TabTools, TabRun, TabValidation, TabExplore ; Capture : --batch, --capture, --scenario)
  Analyses.*      les analyses des étapes 1 à 3 (fonctions de forme, lissage, patch
                  test, poutre, spectre) : [simulation] analyse = ...
tools/
  figures/        scripts Python des figures des fiches (lancent spg run, lisent les CSV)
  spg_cli.cpp     commande sans fenêtre spg_2d / spg_3d (list, show, run, validate)
  spg_launcher.cpp  « spg » : choisit spg_2d ou spg_3d
cases/            les fichiers de cas (livrés + les vôtres)
output/           les sorties (spg run, interface, figures) ; non suivi par git
archive_2026-12-09/  anciens programmes et fichiers remplacés (LISEZMOI.md)
```

Tout `src/` sauf `main.cpp` et `gui/` forme la bibliothèque `spg_core_2d` / `spg_core_3d` (sans
fenêtre), utilisée à l'identique par l'interface, la commande `spg` et les tests.

Déroulement :

1. `generateParticles()` remplit le `ParticleSet` (positions initiales `X0`, masses, volumes).
2. `Solver::init()` construit les voisins de chaque particule (`buildNeighbors`, la particule
   comprise), les fonctions de forme RK (`computeRK`), l'opérateur de lissage A et la masse
   `p.mRS` (`smooth.build`, `computeLumpedMass`).
3. `CaseRun::step()` (Run.cpp) fait un pas (`Solver::step(dt)`, ou un pas thermique, ou
   l'analyse des étapes 1 à 3) et enregistre les courbes ; à la fin, `measures()` donne les
   mesures, comparées aux références par `checkReferences()`. L'interface, `spg run`,
   `spg validate` et l'onglet Validation passent tous par là.
4. `VtkSeries::write()` écrit un `.vtu` et met à jour le `.pvd`.

**Voisins au format CSR** : les voisins de la particule `i` sont `nbr[off[i]]` … `nbr[off[i+1]-1]`.
Le tableau `alive` (un octet par lien) sert à rompre les liens (rupture, étape 7b).

## Anciens programmes

`taylor_2d` / `taylor_3d` et `cut_2d` (fiches 06 à 07c) sont rangés dans
`archive_2026-12-09/` : les mêmes calculs se font avec `spg run <cas> --set ...`
(équivalences : fiche 08 § 12).
