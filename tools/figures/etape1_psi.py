"""Étape 1 : fonctions de forme RK — poids Psi_J(X_K) autour d'une particule.

Cas : fonctions_forme (grille perturbée). Remplace « spg2d --demo-psi ».
    python3 tools/figures/etape1_psi.py
"""
import matplotlib.pyplot as plt

from commun import enregistrer, lancer, lire, mesures, nuage

d = lancer("fonctions_forme", 2)
p = lire(d, "particules")
m = mesures(d)

fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6))
k = p["centre"] == 1
nuage(a, p, p["psi_centre"], "Psi_J(X_K) pour la particule K du centre (rouge)", cmap="viridis")
a.scatter(p["X0_x"][k] * 1e3, p["X0_y"][k] * 1e3, s=40, facecolors="none", edgecolors="red")
nuage(b, p, p["erreur_lineaire"], "erreur de reproduction lineaire |sum Psi X - X| / dx", cmap="viridis")
fig.suptitle("Etape 1 : fonctions RK sur grille perturbee — somme Psi - 1 max = %.1e, repro. lineaire max = %.1e dx"
             % (m["erreur_somme_psi"][0], m["erreur_lineaire"][0]), fontsize=11)
enregistrer(fig, "etape1_psi.png")
