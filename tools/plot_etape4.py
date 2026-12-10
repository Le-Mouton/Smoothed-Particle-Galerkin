#!/usr/bin/env python3
"""Courbes de l'étape 4 à partir des CSV écrits par test_dynamics_2d.

Usage :
    ./build/test_dynamics_2d /tmp/e4              # écrit les CSV dans /tmp/e4
    python3 tools/plot_etape4.py /tmp/e4 docs     # écrit les PNG dans docs/
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC, DST = sys.argv[1], sys.argv[2]
DNI, MCSPG, EXACT, GRID = "#257de0", "#f47230", "#191919", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#999999", "axes.grid": True,
                     "grid.color": GRID, "axes.spines.top": False, "axes.spines.right": False})


def read(name):
    with open(os.path.join(SRC, name)) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


# 1) onde dans la barre : bout et sigma(L/2), dx = 0.2 / 0.1 / 0.05
fig, ax = plt.subplots(2, 3, figsize=(13, 6.2), sharex=True)
for j, dx in enumerate(["200", "100", "050"]):
    a, b = read(f"bar_dni_dx{dx}.csv"), read(f"bar_mcspg_dx{dx}.csv")
    ax[0, j].plot(a["t"], a["u_tip_ex"], color=EXACT, lw=1.2, ls="--", label="exact")
    ax[0, j].plot(a["t"], a["u_tip"], color=DNI, lw=2, label="DNI")
    ax[0, j].plot(b["t"], b["u_tip"], color=MCSPG, lw=2, label="MC-SPG")
    ax[1, j].plot(a["t"], a["s_mid_ex"], color=EXACT, lw=1.2, ls="--", label="exact")
    ax[1, j].plot(a["t"], a["s_mid"], color=DNI, lw=2, label="DNI")
    ax[1, j].plot(b["t"], b["s_mid"], color=MCSPG, lw=2, label="MC-SPG")
    ax[0, j].set_title(f"dx = {int(dx) / 1000:g} m")
    ax[1, j].set_xlabel("t [s]")
ax[0, 0].set_ylabel("u_x du bout [m]")
ax[1, 0].set_ylabel("σ_xx à L/2 [Pa]")
ax[0, 2].legend(loc="lower right", frameon=False)
fig.suptitle("Étape 4 : onde élastique dans une barre (E = 100, ν = 0, ρ = 100, c = 1 m/s, u̇0 = −0.01 m/s)")
fig.tight_layout()
fig.savefig(os.path.join(DST, "etape4_onde_barre.png"), dpi=150)

# 2) énergies sur 10 périodes (dx = 0.1)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for k, (name, col, lab) in enumerate([("energy_dni.csv", DNI, "DNI"), ("energy_mcspg.csv", MCSPG, "MC-SPG")]):
    e = read(name)
    tot = [a + b for a, b in zip(e["Ekin"], e["Estrain"])]
    ax[0].plot(e["t"], [(x - tot[0]) / tot[0] * 100 for x in tot], color=col, lw=2, label=lab)
    if k == 1:
        ax[1].plot(e["t"], e["Ekin"], color="#00b894", lw=1.5, label="cinétique")
        ax[1].plot(e["t"], e["Estrain"], color="#6a4ce2", lw=1.5, label="déformation")
        ax[1].plot(e["t"], tot, color=EXACT, lw=1.2, label="totale")
ax[0].set_title("Écart d'énergie totale (E(t) − E(0)) / E(0) [%], t en s")
ax[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
ax[1].set_title("MC-SPG : échanges d'énergie [J/m], t en s")
ax[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3)
fig.tight_layout()
fig.savefig(os.path.join(DST, "etape4_energie.png"), dpi=150)

# 3) damier : amplitude au cours du temps
c = list(csv.DictReader(open(os.path.join(SRC, "checker_growth.csv"))))
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for j, d in enumerate(["1.5", "2.0", "2.5"]):
    for sch, col in [("DNI", DNI), ("MC-SPG", MCSPG)]:
        rows = [r for r in c if r["d"] == d and r["scheme"] == sch]
        ax[j].plot([float(r["t"]) for r in rows], [float(r["A"]) * 1e3 for r in rows], color=col, lw=2, label=sch)
    ax[j].plot([0, 20], [0, 20], color=EXACT, lw=1.2, ls="--", label="dérive libre 1e-3 t")
    ax[j].set_title(f"d = {d}")
    ax[j].set_xlabel("t [s]")
ax[0].set_ylabel("amplitude du damier [mm]")
ax[2].legend(frameon=False, loc="upper left")
fig.suptitle("Étape 4 : vitesse initiale en damier (mode parasite), carré 4×4 m encastré")
fig.tight_layout()
fig.savefig(os.path.join(DST, "etape4_damier_amplitude.png"), dpi=150)
print("PNG écrits dans", DST)
