"""Outils communs aux scripts de figures (tools/figures/*.py).

Les figures ne sont plus dessinées par l'interface (anciennes options --demo-*) :
chaque script lance un cas avec la commande « spg run » (sans fenêtre), puis lit
les fichiers CSV qu'elle écrit dans le dossier de sortie :
    mesures.csv     les mesures du cas et leurs références
    courbes.csv     l'évolution en temps (calcul dynamique)
    particules.csv  l'état final des particules (ou les champs d'une analyse)
    spectre.csv     (analyse « spectre ») les valeurs propres
"""
import csv
import os
import subprocess
import sys

import numpy as np

SOLVER = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SPG = os.path.join(SOLVER, "build", "release", "spg")
SORTIE = os.path.join(SOLVER, "output", "figures")

# Couleurs fixes (une par série, toujours dans le même ordre)
BLEU, ORANGE, VERT, GRIS = "#2a6fdb", "#e8833a", "#2e9e5b", "#7a7a7a"


def lancer(cas, dim=2, sets=(), nom=None):
    """Lance « spg run <cas> » et renvoie le dossier de sortie."""
    if not os.path.exists(SPG):
        sys.exit("spg introuvable : compiler d'abord (cmake --build build/release)")
    dossier = os.path.join(SORTIE, "calculs", nom or f"{cas}_{dim}d")
    cmd = [SPG, f"--{dim}d", "run", cas, "--out", dossier, "--quiet", "--vtk", "0"]
    for s in sets:
        cmd += ["--set", s]
    print(" ".join(os.path.relpath(c, SOLVER) if c.startswith(SOLVER) else c for c in cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode not in (0, 2):  # 2 : une référence en échec (on dessine quand même)
        sys.exit(r.stdout + r.stderr)
    return dossier


def lire(dossier, nom):
    """Lit <dossier>/<nom>.csv : dictionnaire colonne -> tableau numpy."""
    with open(os.path.join(dossier, nom + ".csv")) as f:
        lignes = list(csv.reader(f))
    entete, valeurs = lignes[0], np.array(lignes[1:], dtype=float)
    return {c: valeurs[:, k] for k, c in enumerate(entete)}


def mesures(dossier):
    """Mesures du cas : dictionnaire nom -> (valeur, référence, statut)."""
    out = {}
    with open(os.path.join(dossier, "mesures.csv")) as f:
        for r in csv.DictReader(f):
            out[r["mesure"]] = (float(r["valeur"]), r["reference"], r["statut"])
    return out


def enregistrer(fig, nom):
    os.makedirs(SORTIE, exist_ok=True)
    chemin = os.path.join(SORTIE, nom)
    fig.savefig(chemin, dpi=150, bbox_inches="tight")
    print("figure :", os.path.relpath(chemin, SOLVER))
    return chemin


def nuage(ax, d, champ, titre, cmap="viridis", vmin=None, vmax=None, s=None, x="X0_x", y="X0_y"):
    """Particules colorées par un champ (vue de dessus, axes égaux)."""
    n = len(d[x])
    sc = ax.scatter(d[x] * 1e3, d[y] * 1e3, c=champ, cmap=cmap, vmin=vmin, vmax=vmax,
                    s=s if s else max(2, 9000 / n), linewidths=0)
    ax.set_aspect("equal")
    ax.set_title(titre, fontsize=10)
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ax.figure.colorbar(sc, ax=ax, shrink=0.8)
    return sc
