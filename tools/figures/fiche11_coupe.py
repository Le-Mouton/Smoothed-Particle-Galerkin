"""Fiche 11, étape A : coupe orthogonale de l'Al 6061-T6 (cas coupe_orthogonale_al6061).

Lance (si leurs résultats n'existent pas déjà) quatre calculs :
    h/dx = 5, 10, 20 (dx = 20, 10, 5 um ; FS = 0.4) et h/dx = 10 avec FS = 0.2,
puis dessine :
    copeau_epsp_T.png    le copeau en fin de calcul, coloré par eps_p et par T
    efforts_coupe.png    Fc(t) et Ff(t) pour les trois dx
    resultats.csv        Fc, Ff, Kc, r, hc, phi, beta, bilan pour chaque calcul,
                         et les angles de Merchant et de Lee-Shaffer
Sorties : output/figures/coupe_al6061/
Usage   : python3 tools/figures/fiche11_coupe.py [--refaire | --existants]
(le calcul à dx = 5 um dure environ 40 min)
"""
import csv
import math
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import commun  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DOSSIER = os.path.join(commun.SORTIE, "coupe_al6061")
CALCULS = os.path.join(commun.SORTIE, "calculs")
CAS = "coupe_orthogonale_al6061"
RUNS = [  # nom, dx [m], FS, étiquette
    ("coupe_al6061_dx20um", 2e-5, 0.4, "h/dx = 5"),
    ("coupe_al6061_dx10um", 1e-5, 0.4, "h/dx = 10"),
    ("coupe_al6061_dx5um", 5e-6, 0.4, "h/dx = 20"),
    ("coupe_al6061_dx10um_FS02", 1e-5, 0.2, "h/dx = 10, FS = 0.2"),
]
COULEURS = [commun.ORANGE, commun.BLEU, commun.VERT, commun.GRIS]
GAMMA, ALPHA, MU = 10.0, 7.0, 0.5  # hypothèses du cas (degrés, -)


def lancer(nom, dx, fs, refaire, existants):
    out = os.path.join(CALCULS, nom)
    if existants or (not refaire and os.path.exists(os.path.join(out, "mesures.csv"))):
        return out
    cmd = [commun.SPG, "--2d", "run", CAS, "--out", out, "--quiet", "--vtk", "1",
           "--set", "sorties.vtk_intervalle=3e-5", "--set", f"geometrie.dx={dx}", "--set", f"physique.FS={fs}"]
    print(" ".join(cmd))
    subprocess.run(cmd, check=False)
    return out


def mesures(out):
    m = {}
    for row in csv.reader(open(os.path.join(out, "mesures.csv"))):
        try:
            m[row[0]] = float(row[1])
        except (ValueError, IndexError):
            pass
    return m


def particules(out):
    r = list(csv.DictReader(open(os.path.join(out, "particules.csv"))))
    return {k: np.array([float(a[k]) for a in r]) for k in r[0].keys()}


# arête : copie de edgeSdf (src/Tools.cpp), dans le repère (s, u) de l'outil
def polygone(v, px, py):
    d = (px - v[0][0]) ** 2 + (py - v[0][1]) ** 2
    s = np.ones_like(px)
    N = len(v)
    for i in range(N):
        j = (i - 1) % N
        ex, ey = v[j][0] - v[i][0], v[j][1] - v[i][1]
        wx, wy = px - v[i][0], py - v[i][1]
        t = np.clip((wx * ex + wy * ey) / (ex * ex + ey * ey), 0, 1)
        d = np.minimum(d, (wx - ex * t) ** 2 + (wy - ey * t) ** 2)
        c1, c2, c3 = py >= v[i][1], py < v[j][1], ex * wy > ey * wx
        s = np.where((c1 & c2 & c3) | (~c1 & ~c2 & ~c3), -s, s)
    return s * np.sqrt(d)


def arete_sdf(s, u, gam, alp, Lr, Lc, rb):
    dr = (-math.sin(gam), math.cos(gam))
    dc = (-math.cos(alp), math.sin(alp))
    v = [(0, 0), (Lr * dr[0], Lr * dr[1]), (Lr * dr[0] + Lc * dc[0], Lr * dr[1] + Lc * dc[1]), (Lc * dc[0], Lc * dc[1])]
    n = []
    for k in range(4):
        ex, ey = v[(k + 1) % 4][0] - v[k][0], v[(k + 1) % 4][1] - v[k][1]
        L = math.hypot(ex, ey)
        nx, ny = -ey / L, ex / L
        n.append((nx, ny, nx * v[k][0] + ny * v[k][1] + rb))
    w = []
    for k in range(4):
        a, b = n[(k + 3) % 4], n[k]
        det = a[0] * b[1] - a[1] * b[0]
        w.append(((a[2] * b[1] - a[1] * b[2]) / det, (a[0] * b[2] - a[2] * b[0]) / det))
    return polygone(w, s, u) - rb


def contour_outil(ax, tip_x, tip_y):
    """L'arête du cas : axe -x, côté copeau +y (en mm)."""
    X, Y = np.meshgrid(np.linspace(tip_x - 0.6, tip_x + 1.0, 600), np.linspace(0.0, 1.4, 500))
    s = -(X - tip_x)  # s le long de e = -x
    u = Y - tip_y
    phi = arete_sdf(s, u, math.radians(GAMMA), math.radians(ALPHA), 0.6, 0.4, 0.01)
    ax.contourf(X, Y, phi, levels=[-10, 0], colors=["#00000022"])
    ax.contour(X, Y, phi, levels=[0], colors="k", linewidths=1)


def main():
    refaire = "--refaire" in sys.argv
    existants = "--existants" in sys.argv  # ne lance rien : dessine ce qui est déjà calculé
    os.makedirs(DOSSIER, exist_ok=True)
    outs = [lancer(n, dx, fs, refaire, existants) for n, dx, fs, _ in RUNS]

    # --- copeau final (calcul le plus fin disponible avec FS = 0.4) ---
    def ok(o):  # calcul fini sans arrêt
        return os.path.exists(os.path.join(o, "mesures.csv")) and mesures(o).get("diverge", 0) == 0

    fin = next(o for o in [outs[2], outs[1], outs[0]] if ok(o))
    P = particules(fin)
    m = mesures(fin)
    tip_x = (1.53 - m["arete_course"] * 1e3)
    fig, axs = plt.subplots(1, 2, figsize=(14, 5.2), constrained_layout=True)
    for ax, champ, lab, vmax in [(axs[0], "eps_p", "eps_p [-]", 2.0), (axs[1], "T", "T [K]", None)]:
        sc = ax.scatter(P["x"] * 1e3, P["y"] * 1e3, c=P[champ], s=4, cmap="viridis", vmax=vmax, lw=0)
        fig.colorbar(sc, ax=ax, label=lab, shrink=0.8)
        contour_outil(ax, tip_x, 0.4)
        ax.set_aspect("equal")
        ax.set_xlim(tip_x - 0.45, tip_x + 0.65)
        ax.set_ylim(0.15, 1.05)
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
    lab_fin = RUNS[outs.index(fin)][3]
    # le copeau traverse-t-il la pièce ? (pas de contact matière-matière dans le solveur)
    # copeau = particules nées dans la couche coupée (X0_y > 0.4 mm) ; « dans la pièce » =
    # sous la surface non coupée (y < 0.5 mm − 3 dx) et à plus de 0.1 mm derrière la pointe
    dx = abs(P["X0_x"][1] - P["X0_x"][0]) * 1e3 if len(P["X0_x"]) > 1 else 0.01
    cop = (P["X0_y"] * 1e3 > 0.4) & (P["eps_p"] > 0.2)
    dedans = cop & (P["y"] * 1e3 < 0.5 - 3 * dx) & (P["x"] * 1e3 < tip_x - 0.1)
    print(f"copeau : {cop.sum()} particules ; {dedans.sum()} sous la surface non coupee (traversee)")
    fig.suptitle(f"Coupe orthogonale Al 6061-T6, {lab_fin} : copeau apres {m['arete_course'] * 1e3:.2f} mm de course "
                 f"(gamma {GAMMA:.0f} deg, alpha {ALPHA:.0f} deg, mu {MU})")
    fig.savefig(os.path.join(DOSSIER, "copeau_epsp_T.png"), dpi=140)

    # --- efforts ---
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for (n, dx, fs, lab), out, col in zip(RUNS, outs, COULEURS):
        f = os.path.join(out, "outil_arete.csv")
        if not os.path.exists(f):
            continue
        r = list(csv.DictReader(open(f)))
        c = np.array([float(a["course"]) for a in r]) * 1e3
        Fc = -np.array([float(a["F_x"]) for a in r]) / 1e3  # F·e, e = -x  [kN/m]
        Ff = -np.array([float(a["F_y"]) for a in r]) / 1e3  # -F·t, t = +y
        if not ok(out):
            lab += " (arrete)"
        axs[0].plot(c, Fc, color=col, lw=1, label=lab)
        axs[1].plot(c, Ff, color=col, lw=1, label=lab)
    for ax, t in [(axs[0], "effort de coupe Fc [kN/m]"), (axs[1], "effort d'avance Ff [kN/m]")]:
        ax.set_xlabel("course de l'outil [mm]")
        ax.set_ylabel(t)
        ax.grid(alpha=0.3)
        ax.legend()
        ax.axvspan(0.5, 1.0, color="#00000010")
    axs[0].set_title("zone grisee : moyennes (2e moitie du calcul)")
    fig.savefig(os.path.join(DOSSIER, "efforts_coupe.png"), dpi=140)

    # --- tableau ---
    beta = math.degrees(math.atan(MU))
    merchant = 45 + GAMMA / 2 - beta / 2
    lee = 45 + GAMMA - beta
    with open(os.path.join(DOSSIER, "resultats.csv"), "w") as f:
        f.write("calcul,arrete,dx_um,FS,Fc_N_par_m,Ff_N_par_m,Kc_N_par_mm2,r,hc_mm,phi_deg,beta_apparent_deg,bilan_energie,"
                "eps_p_max,T_max_K,liens_rompus\n")
        for (n, dx, fs, lab), out in zip(RUNS, outs):
            if not os.path.exists(os.path.join(out, "mesures.csv")):
                continue
            m = mesures(out)
            f.write(f"{lab},{int(m.get('diverge', 0))},{dx * 1e6:g},{fs},{m.get('arete_Fc_moyen', 0):.0f},{m.get('arete_Ff_moyen', 0):.0f},"
                    f"{m.get('arete_Kc', 0):.0f},{m.get('arete_r_copeau', 0):.3f},{m.get('arete_hc', 0) * 1e3:.3f},"
                    f"{m.get('arete_phi', 0):.1f},{m.get('arete_beta', 0):.1f},{m.get('bilan_energie', 0):.4f},"
                    f"{m.get('eps_p_max', 0):.2f},{m.get('T_max', 0):.0f},{m.get('liens_rompus', 0):.0f}\n")
        f.write(f"Merchant phi = 45 + gamma/2 - beta/2 (beta = atan mu = {beta:.1f} deg),,,,,,,,,{merchant:.1f}\n")
        f.write(f"Lee-Shaffer phi = 45 + gamma - beta,,,,,,,,,{lee:.1f}\n")
    print(open(os.path.join(DOSSIER, "resultats.csv")).read())


if __name__ == "__main__":
    main()
