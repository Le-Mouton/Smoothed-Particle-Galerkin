"""Fiche 11 § 9 : fraisage de profil en 3D (cas fraisage_profil_3d_al6061).

Lance le cas (si son résultat n'existe pas déjà), puis dessine, dans
output/figures/fraisage_3d/ :
    vue_dessus.png   la pièce en fin de calcul, vue de dessus (couleur : eps_p),
                     avec la fraise à sa position finale et la bande attendue
    efforts_3d.png   F_x, F_y, F_z et le couple en fonction de la course, comparés
                     au couple moyen attendu Kc ap h_moy R (Kc de l'étape A)
    resultats.csv    moyennes, matière enlevée, temps de calcul
Résultat QUALITATIF : dx = 0.25 mm > épaisseur du copeau (0.1 mm), vitesses x 10.
Usage : python3 tools/figures/fiche11_fraisage3d.py [--refaire | --existants]
(environ 27 min en Release)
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

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CAS = "fraisage_profil_3d_al6061"
DOSSIER = os.path.join(commun.SORTIE, "fraisage_3d")
OUT = os.path.join(commun.SORTIE, "calculs", "fraisage_profil_3d")
KC_A = 645e6  # Kc de l'étape A (h/dx = 10, FS 0.2..0.4 : 631..645 N/mm²) [Pa] ; ordre de grandeur


def lire_csv(nom):
    r = list(csv.DictReader(open(os.path.join(OUT, nom))))
    return {k: np.array([float(a[k]) for a in r]) for k in r[0].keys()}


def lire_cas():
    s = open(os.path.join(OUT, "cas.toml")).read()
    g = lambda cle, txt: float(re.search(rf"^{cle}\s*=\s*([-0-9.eE+]+)", txt, re.M).group(1))  # noqa: E731
    bloc = s[s.index("[[outil]]"):]
    pos = [float(a) for a in re.search(r"^position\s*=\s*\[([^\]]*)\]", bloc, re.M).group(1).split(",")]
    m = re.search(r"^position_axe_long\s*=\s*([-0-9.eE+]+)", bloc, re.M)
    if m:  # (le cas recopié écrit la composante z à part)
        pos[2] += float(m.group(1))
    vit = [float(a) for a in re.search(r"^vitesse\s*=\s*\[([^\]]*)\]", bloc, re.M).group(1).split(",")]
    m = re.search(r"^vitesse_axe_long\s*=\s*([-0-9.eE+]+)", bloc, re.M)
    if m:
        vit[2] += float(m.group(1))
    return dict(Lx=g("Lx", s), Ly=g("Ly", s), Lz=g("Lz", s), dx=g("dx", s), R=g("rayon", bloc),
                n=int(g("dents", bloc)), omega=g("vitesse_rotation", bloc), pos=pos, V=vit[0])


def temps_calcul():
    j = open(os.path.join(OUT, "journal.txt")).read()
    m = re.search(r"Mesures \(([0-9.]+) s de calcul\)", j)
    return float(m.group(1)) if m else float("nan")


def main():
    os.makedirs(DOSSIER, exist_ok=True)
    refaire = "--refaire" in sys.argv
    if refaire or (not os.path.exists(os.path.join(OUT, "mesures.csv")) and "--existants" not in sys.argv):
        subprocess.run([commun.SPG, "run", CAS, "--3d", "--out", OUT, "--quiet"], check=False)
    c = lire_cas()
    R, dx = c["R"], c["dx"]
    yc, zf = c["pos"][1], c["pos"][2]
    ae, ap = c["Ly"] - (yc - R), c["Lz"] - zf
    fz = 2 * math.pi * c["V"] / (c["n"] * abs(c["omega"]))
    psi_e = math.acos((R - ae) / R)
    h_moy = fz * (1 - math.cos(psi_e)) / psi_e  # épaisseur moyenne sur l'arc engagé
    # couple moyen attendu : n dents, chacune engagée psi_e / 2 pi du tour, Fc = Kc ap h
    C_att = KC_A * ap * h_moy * R * c["n"] * psi_e / (2 * math.pi)

    o = lire_csv(f"outil_fraise.csv")
    course = o["course"] * 1e3
    xc = c["pos"][0] + o["course"]  # centre (avance selon +x)
    plein = xc >= 0.0  # le centre a passé l'entrée du bloc : engagement complet
    moy = lambda a: float(np.mean(a[plein])) if plein.any() else float("nan")  # noqa: E731

    P = list(csv.DictReader(open(os.path.join(OUT, "particules.csv"))))
    X0 = np.array([[float(p["X0_x"]), float(p["X0_y"]), float(p["X0_z"])] for p in P])
    X = np.array([[float(p["x"]), float(p["y"]), float(p["z"])] for p in P])
    ep = np.array([float(p["eps_p"]) for p in P])
    # matière balayée par la fraise (cylindre de rayon R, de sa position de départ à
    # sa position finale) au-dessus de la face de bout : elle doit être partie
    xf = c["pos"][0] + o["course"][-1]
    dy = X0[:, 1] - yc
    halfw = np.sqrt(np.maximum(R * R - dy * dy, 0.0))
    balaye = (np.abs(dy) < R) & (X0[:, 2] > zf + 0.5 * dx) & (X0[:, 0] < xf + halfw - dx)
    parti = np.linalg.norm(X - X0, axis=1) > dx
    # matière qui reste DANS la fraise à sa position finale (doit être ~0)
    dedans = (np.hypot(X[:, 0] - xf, X[:, 1] - yc) < R - 0.7 * 0.2 * R - dx) & (X[:, 2] > zf + dx)
    t_calc = temps_calcul()
    mes = {r[0]: r[1] for r in csv.reader(open(os.path.join(OUT, "mesures.csv")))}

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    haut = X0[:, 2] > zf  # la couche coupée (au-dessus de la face de bout)
    sc = ax[0].scatter(X[haut, 0] * 1e3, X[haut, 1] * 1e3, c=np.minimum(ep[haut], 3), s=4, cmap="viridis")
    fig.colorbar(sc, ax=ax[0], label="ε̄p (borné à 3)")
    th = np.linspace(0, 2 * math.pi, 200)
    ax[0].plot((xf + R * np.cos(th)) * 1e3, (yc + R * np.sin(th)) * 1e3, color=commun.GRIS, lw=1)
    ax[0].plot([0, c["Lx"] * 1e3, c["Lx"] * 1e3, 0, 0], [0, 0, c["Ly"] * 1e3, c["Ly"] * 1e3, 0], color=commun.GRIS,
               lw=0.8, ls="--")
    ax[0].axhline((c["Ly"] - ae) * 1e3, color=commun.ORANGE, lw=0.8, ls=":")
    ax[0].set_xlim((c["pos"][0] - 0.3e-3) * 1e3, c["Lx"] * 1e3 + 0.3)
    ax[0].set_ylim(-0.3, (yc + R + 0.3e-3) * 1e3)
    ejecte = haut & ((X[:, 0] < c["pos"][0] - 0.3e-3) | (X[:, 1] > yc + R + 0.3e-3) | (X[:, 0] > c["Lx"] + 0.3e-3))
    ax[0].text(0.02, 0.02, f"{int(ejecte.sum())} particules éjectées hors du cadre", transform=ax[0].transAxes, fontsize=8)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x [mm]")
    ax[0].set_ylabel("y [mm]")
    ax[0].set_title(f"Vue de dessus, couche z > {zf * 1e3:.0f} mm, t = {o['t'][-1] * 1e3:.2f} ms")
    for k, col, lab in [("F_x", commun.BLEU, "F_x (avance)"), ("F_y", commun.ORANGE, "F_y (radial)"),
                        ("F_z", commun.VERT, "F_z (axial)")]:
        ax[1].plot(course, o[k], color=col, lw=0.6, label=lab)
    ax[1].set_xlabel("course [mm]")
    ax[1].set_ylabel("effort sur la pièce [N]")
    ax2 = ax[1].twinx()
    ax2.plot(course, np.abs(o["couple"]), color=commun.GRIS, lw=0.6)
    ax2.axhline(C_att, color="k", ls="--", lw=1)
    ax2.set_ylabel("|couple| [N m] (gris) ; - - attendu")
    ax[1].legend(fontsize=8, loc="upper left")
    ax[1].set_title("Efforts (3D, vitesses x 10, qualitatif)")
    fig.tight_layout()
    fig.savefig(os.path.join(DOSSIER, "vue_dessus_efforts.png"), dpi=150)
    plt.close(fig)

    lignes = [
        ("fz [mm]", fz * 1e3), ("ae [mm]", ae * 1e3), ("ap [mm]", ap * 1e3), ("h_moy [mm]", h_moy * 1e3),
        ("course finale [mm]", o["course"][-1] * 1e3),
        ("F_x moyen, engagement complet [N]", moy(o["F_x"])), ("F_y moyen [N]", moy(o["F_y"])),
        ("F_z moyen [N]", moy(o["F_z"])), ("|couple| moyen [N m]", moy(np.abs(o["couple"]))),
        ("couple attendu Kc ap h_moy R n psi_e/2pi [N m]", C_att),
        ("particules balayees", int(balaye.sum())), ("dont parties (deplacement > dx)", int((balaye & parti).sum())),
        ("particules restees dans la fraise", int(dedans.sum())),
        ("particules ejectees loin (copeaux)", int(((np.abs(X[:, 0] - 3e-3) > 6e-3) | (np.abs(X[:, 1] - 3e-3) > 6e-3)).sum())),
        ("diverge", mes.get("diverge", "?")), ("bilan_energie", mes.get("bilan_energie", "?")),
        ("eps_p_max", mes.get("eps_p_max", "?")), ("T_max [K]", mes.get("T_max", "?")),
        ("temps de calcul [s]", t_calc),
    ]
    with open(os.path.join(DOSSIER, "resultats.csv"), "w", newline="") as f:
        w = csv.writer(f)
        for k, v in lignes:
            w.writerow([k, v])
    for k, v in lignes:
        print(f"  {k:52s} {v}")


if __name__ == "__main__":
    main()
