# Solveur SPG — squelette de l'environnement de simulation

Squelette C++17 d'un solveur **Smoothed Particle Galerkin (SPG)** avec interface graphique
(Polyscope + Dear ImGui) et export VTK pour ParaView.

> ⚠️ Le calcul SPG n'est **pas encore écrit**. `Solver::step()` est un *placeholder*
> (gravité, vitesse initiale, conditions limites, mur rigide) qui sert seulement à tester
> l'interface et l'export. Chercher `TODO SPG` dans `src/Solver.cpp`.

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

Depuis le dossier `solver/` :

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
```

Cela produit deux programmes : `build/spg2d` (2D, déformations planes) et `build/spg3d` (3D).
Pour n'en compiler qu'un : `-DSPG_DIM=2` ou `-DSPG_DIM=3`. Pour désactiver OpenMP : `-DSPG_USE_OPENMP=OFF`.

## Lancer

```bash
./build/spg3d
```

La fenêtre s'ouvre avec une barre de Taylor (cuivre, Ø 7,6 mm × 25,4 mm, 190 m/s contre un mur
rigide) prête à lancer : panneau **Simulation → Lancer**.

Modes de test sans interaction :

```bash
./build/spg3d --batch                    # sans fenêtre : 200 pas + export VTK
./build/spg3d --demo docs/capture.png    # avec fenêtre : 300 pas, export, capture, puis sortie
./build/spg2d --demo-psi docs/etape1_psi.png          # étape 1 : poids Psi_J
./build/spg2d --demo-lissage docs/etape2_lissage.png  # étape 2 : damier, P u, A u
./build/spg2d --demo-elasticite docs/etape3_dni_vs_spg.png  # étape 3 : modes propres et poutre, DNI vs SPG
./build/spg2d --check-elasticite          # étape 3 : exécute le panneau « Elasticite statique » (contrôle)
```

Les résultats sont écrits dans `output/` (relatif au dossier depuis lequel on lance) :
`spg3d_000000.vtu`, `spg3d_000001.vtu`, … et `spg3d.pvd`. Ouvrir le **`.pvd`** dans ParaView
donne l'animation ; filtre conseillé : *Point Gaussian* pour voir les particules en sphères.

## Tests

```bash
ctest --test-dir build --output-on-failure
```

Lance `test_rk_2d`/`3d` (fonctions de forme RK : reproduction linéaire, gradients, ordre de
convergence) et `test_smoothing_2d`/`3d` (lissage A = P P, masse, solveurs, atténuation, temps
de calcul ; environ 15 s en 3D) et `test_elasticity_2d`/`3d` (élasticité statique : damier,
patch test, spectre, poutre de Timoshenko ; 8 s en Release, environ 1 min 30 en Debug). Les explications de chaque étape du modèle sont dans
[`docs/etapes/`](docs/etapes/) :

- [Étape 1 : fonctions de forme RK](docs/etapes/01_fonctions_de_forme.md)
- [Étape 2 : lissage du déplacement (matrice A) et masse](docs/etapes/02_lissage_et_masse.md)
- [Étape 3 : élasticité statique, modes parasites, DNI contre SPG](docs/etapes/03_elasticite_statique.md)

## L'interface

| Panneau | Rôle |
|---|---|
| Géométrie | forme (boîte / cylindre / barre de Taylor), dimensions, `dx`, facteur de support `d` → **Générer** |
| Matériau | préréglage (Al 6061-T6, cuivre OFHC), paramètres élastiques et Johnson-Cook modifiables |
| Conditions limites | encastrer / imposer une vitesse sur une tranche `coord < min + tol` (ou `> max - tol`) ; vitesse initiale ; gravité ; mur rigide |
| Simulation | `dt` (avec bouton `0.3 × dt critique`), `t final`, Lancer / Pause / Un pas / Réinitialiser |
| Sortie VTK | export automatique tous les Δt, **Exporter maintenant**, capture d'écran |
| Lissage SPG (étape 2) | solveur de A, champs test u, P u, A u, A⁻¹ u |
| Élasticité statique (étape 3) | nuage séparé : patch test, poutre de Timoshenko (2D) ou carré libre ; DNI / SPG ; **Résoudre** (σ_xx, von Mises, \|u\|, erreur) ; **Spectre** puis curseur sur le n° de mode |
| Visualisation | voisins d'une particule (choisie par numéro ou par clic) |

Les champs affichés (|u|, von Mises, epsp, damage, bcType, vitesse) s'activent dans la fenêtre
**Structures → particules** à gauche (cliquer sur le nom du champ puis cocher *Enabled*).

Unités : **SI partout** (m, kg, s, Pa). 1 mm = 0.001 m, 1 µs = 1e-6 s.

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
  Material.hpp    matériau élasto-plastique de Johnson-Cook + préréglages
  Geometry.*      création des particules sur une grille régulière (V0 = dx^DIM, m = rho0·V0)
  Neighbors.*     grille de cellules + liste des voisins dans le rayon a = d·dx
  Solver.*        init() et step(dt)  ← c'est ici que le SPG sera écrit
  VtkWriter.*     export .vtu (XML ASCII) + .pvd (série temporelle)
  main.cpp        fenêtre Polyscope et panneaux ImGui
```

Déroulement :

1. `generateParticles()` remplit le `ParticleSet` (positions initiales `X0`, masses, volumes).
2. `Solver::init()` construit les voisins de chaque particule (`buildNeighbors`, la particule
   comprise), les fonctions de forme RK (`computeRK`), l'opérateur de lissage A et la masse
   `p.mRS` (`smooth.build`, `computeLumpedMass`).
3. À chaque image, l'interface appelle `Solver::step(dt)` plusieurs fois, puis met à jour l'affichage.
4. `VtkSeries::write()` écrit un `.vtu` et met à jour le `.pvd`.

**Voisins au format CSR** : les voisins de la particule `i` sont `nbr[off[i]]` … `nbr[off[i+1]-1]`.
Le tableau `alive` (un octet par lien) servira à rompre des liens pour modéliser la rupture.

## Prochaines étapes (TODO SPG)

1. ~~Fonctions de forme RK et leurs gradients~~ : fait (étape 1).
2. ~~Matrice de lissage A du déplacement et masse~~ : fait (étape 2).
3. ~~Élasticité statique, modes parasites DNI / SPG~~ : fait (étape 3, voir la conclusion de la fiche).
4. Gradient de déformation, loi de Johnson-Cook (retour radial), forces internes (dans `step()`).
5. Stabilisation (bond-based) puis critère de rupture (`damage`, `alive`).
6. Contact avec le mur rigide à la place du simple « blocage » actuel.
