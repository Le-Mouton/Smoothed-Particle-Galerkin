"""Fiche 11, étape B : une dent de fraise dans l'Al 6061-T6 (2D).

Lance (si leurs résultats n'existent pas déjà) :
    fraisage_dent_al6061          en opposition (la dent entre en bas, h croît)
    fraisage_dent_avalant_al6061  en avalant    (la dent entre en haut, h décroît)
puis dessine, dans output/figures/fraisage_dent/ :
    efforts_dent.png    Fc(psi) et Fr(psi) dans le repère de la dent, comparés à
                        Fc = Kc h(psi), h = fz sin(psi), Kc mesuré à l'étape A
    copeau_dent.png     la forme du copeau en fin de passe (couleur : eps_p)
    resultats.csv       moyennes, maxima, temps de calcul
Usage : python3 tools/figures/fiche11_fraisage.py [--refaire | --existants]
(environ 1 h par calcul)
"""
import csv
import math
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import commun  # noqa: E402
from fiche11_coupe import arete_sdf, mesures  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DOSSIER = os.path.join(commun.SORTIE, "fraisage_dent")
CALCULS = os.path.join(commun.SORTIE, "calculs")
RUNS = [  # cas, dossier, étiquette, couleur
    ("fraisage_dent_al6061", "fraisage_dent", "opposition", commun.BLEU),
    ("fraisage_dent_avalant_al6061", "fraisage_dent_avalant", "avalant", commun.ORANGE),
]
COUPE_A = os.path.join(CALCULS, "coupe_al6061_dx10um")  # Kc de l'étape A, même dx (10 um)
R, NDENTS, GAMMA, ALPHA, RB = 5e-3, 2, 10.0, 7.0, 1e-5  # fraise du cas [m, -, deg, deg, m]
N_TR_MIN, AVANCE = 8000.0, 0.05  # [tr/min], [m/s]
FZ = AVANCE / (NDENTS * N_TR_MIN / 60.0)  # avance par dent [m] = 0.1875 mm
PSI_SORTIE = math.degrees(math.acos((R - 1e-3) / R))  # 36.9 deg (ae = 1 mm)
PSI_MIN = 6.0  # en dessous, matière retirée (h < 2 dx), voir les cas


def lire_outil(out):
    r = list(csv.DictReader(open(os.path.join(out, "outil_fraise.csv"))))
    return {k: np.array([float(a[k]) for a in r]) for k in r[0].keys()}


def lire_cas(out):
    """angle initial [deg], omega [rad/s], position du centre [m] dans le cas recopié."""
    s = open(os.path.join(out, "cas.toml")).read()
    bloc = s[s.index("[[outil]]"):]

    def num(cle):
        return float(re.search(rf"^{cle}\s*=\s*([-0-9.eE+]+)", bloc, re.M).group(1))

    pos = re.search(r"^position\s*=\s*\[([^\]]*)\]", bloc, re.M).group(1).split(",")
    return num("angle_initial"), num("vitesse_rotation"), float(pos[0]), float(pos[1])


def temps_calcul(out):
    j = open(os.path.join(out, "journal.txt")).read()
    m = re.search(r"Mesures \(([0-9.]+) s de calcul\)", j)
    return float(m.group(1)) if m else float("nan")


def fraise_sdf(X, Y, cx, cy, ang, sg):
    """Copie de Tool::sdf, forme « fraise » (src/Tools.cpp), en 2D."""
    a, b = X - cx, Y - cy
    Lr, Lc = 0.2 * R, 0.06 * R
    phi = np.hypot(a, b) - (R - 0.7 * Lr)
    for k in range(NDENTS):
        th = ang + 2 * math.pi * k / NDENTS
        c, s = math.cos(th), math.sin(th)
        ex, ey, tx, ty = -sg * s, sg * c, -c, -s
        qa, qb = a - R * c, b - R * s
        phi = np.minimum(phi, arete_sdf(qa * ex + qb * ey, qa * tx + qb * ty, math.radians(GAMMA),
                                        math.radians(ALPHA), Lr, Lc, RB))
    return phi


def main():
    refaire, existants = "--refaire" in sys.argv, "--existants" in sys.argv
    os.makedirs(DOSSIER, exist_ok=True)
    kc = mesures(COUPE_A).get("arete_Kc", float("nan")) if os.path.exists(COUPE_A) else float("nan")
    print(f"Kc (etape A, dx = 10 um) = {kc:.0f} N/mm2 ; fz = {FZ * 1e3:.4f} mm")

    res = []
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
    psi_th = np.linspace(PSI_MIN, PSI_SORTIE, 100)
    axs[0].plot(psi_th, kc * FZ * 1e3 * np.sin(np.radians(psi_th)), "k--", lw=1.2,
                label=f"Kc h(psi), Kc = {kc:.0f} N/mm2 (etape A)")
    for cas, nom, lab, col in RUNS:
        out = os.path.join(CALCULS, nom)
        if not existants and (refaire or not os.path.exists(os.path.join(out, "mesures.csv"))):
            cmd = [commun.SPG, "--2d", "run", cas, "--out", out, "--quiet", "--vtk", "1",
                   "--set", "sorties.vtk_intervalle=5e-5"]
            print(" ".join(cmd))
            subprocess.run(cmd, check=False)
        if not os.path.exists(os.path.join(out, "outil_fraise.csv")):
            continue
        ang0, om, cx, cy = lire_cas(out)
        sg = -1.0 if om < 0 else 1.0
        O = lire_outil(out)
        th = math.radians(ang0) + om * O["t"]  # angle de la dent 1 [rad]
        psi = np.degrees(th) + 90.0  # angle depuis le bas [deg]
        # repère de la dent : e = vitesse de coupe de la pointe, r = radial vers l'extérieur
        ex, ey = -sg * np.sin(th), sg * np.cos(th)
        Fc = O["F_x"] * ex + O["F_y"] * ey  # effort de coupe (donné à la matière) [N/m]
        Fr = O["F_x"] * np.cos(th) + O["F_y"] * np.sin(th)  # radial, pousse la matière vers l'extérieur
        Fc_couple = sg * O["couple"] / R  # contrôle : couple / R
        # lissage glissant sur 1 degré (les efforts d'un calcul à particules sont bruités)
        w = max(1, int(len(psi) * 1.0 / max(abs(psi[-1] - psi[0]), 1e-9)))
        lis = lambda f: np.convolve(f, np.ones(w) / w, mode="same")  # noqa: E731
        axs[0].plot(psi, Fc / 1e3, color=col, lw=0.4, alpha=0.35)
        axs[0].plot(psi, lis(Fc) / 1e3, color=col, lw=1.6, label=f"Fc, {lab}")
        axs[1].plot(psi, Fr / 1e3, color=col, lw=0.4, alpha=0.35)
        axs[1].plot(psi, lis(Fr) / 1e3, color=col, lw=1.6, label=f"Fr, {lab}")
        engage = (psi > PSI_MIN + 2) & (psi < PSI_SORTIE - 2)
        h = FZ * np.sin(np.radians(psi[engage]))
        kc_dent = np.sum(Fc[engage] * h) / np.sum(h * h) / 1e6  # moindres carrés Fc = Kc h [N/mm2]
        m = mesures(out)
        res.append((lab, kc_dent, Fc[engage].max(), Fr[engage].mean(), np.mean(Fc_couple[engage] - Fc[engage]),
                    m.get("bilan_energie", float("nan")), m.get("eps_p_max", float("nan")),
                    m.get("T_max", float("nan")), m.get("diverge", 0), temps_calcul(out), m.get("pas", 0)))

        # forme du copeau en fin de passe
        P = list(csv.DictReader(open(os.path.join(out, "particules.csv"))))
        x = np.array([float(a["x"]) for a in P]) * 1e3
        y = np.array([float(a["y"]) for a in P]) * 1e3
        ep = np.array([float(a["eps_p"]) for a in P])
        f2, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
        sc = ax.scatter(x, y, c=ep, s=2, cmap="viridis", vmax=2.0, lw=0)
        f2.colorbar(sc, ax=ax, label="eps_p [-]", shrink=0.8)
        ccx = (cx + AVANCE * O["t"][-1]) * 1e3
        Xg, Yg = np.meshgrid(np.linspace(-0.5, 3.2, 700), np.linspace(-0.1, 2.2, 450))
        ph = fraise_sdf(Xg, Yg, ccx, cy * 1e3, th[-1], sg)
        ax.contourf(Xg, Yg, ph, levels=[-1e9, 0], colors=["#00000022"])
        ax.contour(Xg, Yg, ph, levels=[0], colors="k", linewidths=1)
        ax.set_aspect("equal")
        ax.set_xlim(-0.5, 3.2)
        ax.set_ylim(-0.1, 2.2)
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
        ax.set_title(f"Une dent de fraise, {lab} : fin de passe (psi = {psi[-1]:.0f} deg), "
                     f"fz = {FZ * 1e3:.4f} mm, D = 10 mm, 8000 tr/min")
        f2.savefig(os.path.join(DOSSIER, f"copeau_dent_{lab}.png"), dpi=140)
        plt.close(f2)

    for ax, t in [(axs[0], "effort de coupe Fc [kN/m]"), (axs[1], "effort radial Fr [kN/m]")]:
        ax.set_xlabel("angle de la dent depuis le bas psi [deg]")
        ax.set_ylabel(t)
        ax.axvspan(0, PSI_MIN, color="#00000012")
        ax.axvline(PSI_SORTIE, color="k", lw=0.6, ls=":")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[0].set_title("gris : matiere retiree (h < 2 dx) ; pointilles : sortie de la piece")
    fig.savefig(os.path.join(DOSSIER, "efforts_dent.png"), dpi=140)

    with open(os.path.join(DOSSIER, "resultats.csv"), "w") as f:
        f.write("sens,Kc_dent_N_par_mm2,Fc_max_N_par_m,Fr_moyen_N_par_m,ecart_couple_sur_R_N_par_m,bilan_energie,"
                "eps_p_max,T_max_K,diverge,temps_calcul_s,pas\n")
        for r in res:
            f.write(",".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r) + "\n")
        f.write(f"Kc etape A (dx = 10 um),{kc:.4g}\n")
    print(open(os.path.join(DOSSIER, "resultats.csv")).read())


if __name__ == "__main__":
    main()
