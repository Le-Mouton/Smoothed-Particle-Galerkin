"""Fiche 10 : preuve visuelle du contact poinçon / tôle (cas poinconnage_tole, 2D).

Question : le poinçon agit-il toujours sur les mêmes particules (comme l'ancienne
« zone pilotée » de la fiche 09), ou est-ce un outil séparé qui pousse la matière,
la comprime et la force à s'écarter ?

Le script lance le cas avec des exports VTK réguliers, puis dessine :
  - 6 instants (avant contact, début de l'enfoncement, bande de cisaillement,
    flan détaché) avec le contour des trois outils et les particules en 4 groupes :
      rouge  : en contact avec le POINÇON à cet instant (champ « contact » = 1)
      orange : en contact avec la matrice ou le serre-flan à cet instant
      bleu   : déjà touchées par un outil, mais plus en contact maintenant
      gris   : jamais touchées
  - en fonction de la course : le nombre de particules en contact avec le poinçon
    et le nombre cumulé de particules DIFFÉRENTES qu'il a touchées.

Sorties : output/figures/poinconnage_contact/
Usage   : python3 tools/figures/fiche10_contact_poinconnage.py
"""
import csv
import glob
import os
import re
import subprocess
import sys
import tomllib

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import commun  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DOSSIER = os.path.join(commun.SORTIE, "poinconnage_contact")
ROUGE, ORANGE, BLEU, GRIS = "#d62728", "#e8833a", "#2a6fdb", "#c8c8c8"


def lire_vtu(chemin):
    """Positions et champs scalaires d'un .vtu ASCII écrit par VtkWriter."""
    texte = open(chemin).read()
    champs = {}
    for nom, bloc in re.findall(r'<DataArray type="[^"]+" Name="([^"]+)" format="ascii">(.*?)</DataArray>', texte, re.S):
        champs[nom] = np.array(bloc.split(), dtype=float)
    pts = re.search(r'<Points>\s*<DataArray[^>]*>(.*?)</DataArray>', texte, re.S).group(1)
    champs["x"] = np.array(pts.split(), dtype=float).reshape(-1, 3)[:, :2]
    return champs


# --- distance signée des outils (copie de src/Tools.cpp, en 2D) ---------------
def round_box(r, z, cr, cz, hr, hz, rb):
    rb = min(max(rb, 0.0), min(hr, hz))
    qx = np.abs(r - cr) - hr + rb
    qz = np.abs(z - cz) - hz + rb
    return np.hypot(np.maximum(qx, 0), np.maximum(qz, 0)) + np.minimum(np.maximum(qx, qz), 0) - rb


def sdf(outil, c, X, Y):
    e = np.array(outil["axe"])
    d0, d1 = X - c[0], Y - c[1]
    z = d0 * e[0] + d1 * e[1]
    r = np.abs(-d0 * e[1] + d1 * e[0])
    L = outil.get("longueur", 0.0)
    rb = outil.get("rayon_bord", 0.0)
    if outil["forme"] == "poincon":
        R = outil["rayon"]
        L = L or 4 * R
        return round_box(r, z, 0.0, -0.5 * L, R, 0.5 * L, rb)
    if outil["forme"] == "matrice":
        Ri = outil["rayon_interieur"]
        L = L or 2 * Ri
        Re = outil.get("rayon_exterieur", 0.0)
        Re = Re if Re > Ri else Ri + max(1.0, 100 * Ri)
        return round_box(r, z, 0.5 * (Ri + Re), -0.5 * L, 0.5 * (Re - Ri), 0.5 * L, rb)
    raise SystemExit("forme non dessinee : " + outil["forme"])


def axe(outil):
    a = outil["axe"]
    if isinstance(a, str):
        s = -1.0 if a.startswith("-") else 1.0
        return [0.0, s] if a.lstrip("+-") in ("long", "y") else [s, 0.0]
    return a[:2]


def main():
    os.makedirs(DOSSIER, exist_ok=True)
    # comme commun.lancer, mais AVEC les exports VTK (un tous les 10 us)
    calc = os.path.join(commun.SORTIE, "calculs", "poinconnage_contact")
    r = subprocess.run([commun.SPG, "--2d", "run", "poinconnage_tole", "--out", calc, "--quiet", "--vtk", "1",
                        "--set", "sorties.vtk_intervalle=1e-05"], capture_output=True, text=True)
    if r.returncode not in (0, 2):
        sys.exit(r.stdout + r.stderr)
    cas = tomllib.load(open(os.path.join(calc, "cas.toml"), "rb"))
    outils = cas["outil"]
    for o in outils:
        o["axe"] = axe(o)
        p = o.get("position", [0.0, 0.0])[:2]
        o["c0"] = np.array([p[0], p[1] + o.get("position_axe_long", 0.0)])

    # courbe effort-course : course, contacts, particules touchées (poinçon)
    lignes = list(csv.DictReader(open(os.path.join(calc, "outil_poincon.csv"))))
    t = np.array([float(l["t"]) for l in lignes])
    course = np.array([float(l["course"]) for l in lignes])
    contacts = np.array([float(l["contacts"]) for l in lignes])
    touchees = np.array([float(l["touchees"]) for l in lignes])

    vtus = sorted(glob.glob(os.path.join(calc, "*.vtu")), key=lambda f: int(re.findall(r"(\d+)\.vtu$", f)[0]))
    pvd = open(glob.glob(os.path.join(calc, "*.pvd"))[0]).read()
    temps = {os.path.basename(f): float(tt) for tt, f in re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', pvd)}
    poincon = next(o for o in outils if o["nom"] == "poincon")
    vit = poincon.get("vitesse_axe_long", 0.0)

    def course_a(tt):
        return np.interp(tt, t, course)

    # 6 instants choisis par la course du poinçon [mm]
    cibles = [0.0, 0.03, 0.3, 0.9, 1.5, 1.9]
    tv = np.array([temps.get(os.path.basename(f), np.nan) for f in vtus])
    choix = []
    for cb in cibles:
        k = int(np.nanargmin(np.abs(course_a(tv) * 1e3 - cb)))
        if k not in choix:
            choix.append(k)

    fig, axs = plt.subplots(2, 3, figsize=(15, 8.2), constrained_layout=True)
    resume = []
    for ax, k in zip(axs.flat, choix):
        ch = lire_vtu(vtus[k])
        x = ch["x"]
        cnow, cever = ch["contact"].astype(int), ch["contact_deja"].astype(int)
        grp = np.where(cnow == 1, 0, np.where(cnow > 1, 1, np.where(cever > 0, 2, 3)))
        for g, coul, lab in [(3, GRIS, "jamais touchees"), (2, BLEU, "deja touchees"),
                             (1, ORANGE, "contact matrice / serre-flan"), (0, ROUGE, "contact poincon")]:
            m = grp == g
            ax.scatter(x[m, 0] * 1e3, x[m, 1] * 1e3, s=3, c=coul, label=f"{lab} ({m.sum()})", lw=0)
        cs = course_a(tv[k])
        X, Y = np.meshgrid(np.linspace(-0.2e-3, 3.0e-3, 500), np.linspace(-2.2e-3, 2.4e-3, 700))
        for o in outils:
            c = o["c0"] + (np.array(o["axe"]) * cs if o["nom"] == "poincon" else 0.0)
            ax.contour(X * 1e3, Y * 1e3, sdf(o, c, X, Y), levels=[0.0], colors="k", linewidths=1.2)
            ax.contourf(X * 1e3, Y * 1e3, sdf(o, c, X, Y), levels=[-1, 0.0], colors=["#00000018"])
        ax.set_xlim(-0.2, 3.0)
        ax.set_ylim(-2.2, 2.4)
        ax.set_aspect("equal")
        ax.set_title(f"t = {tv[k] * 1e6:.0f} us, course = {cs * 1e3:.2f} mm\n"
                     f"contact poincon : {np.sum(cnow == 1)} ; deja touchees : {np.sum(cever > 0)}", fontsize=10)
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
        ax.legend(fontsize=7, loc="lower right", markerscale=3)
        resume.append((tv[k], cs, int(np.sum(cnow == 1)), int(np.sum(cever > 0))))
    fig.suptitle("Poinconnage : particules en contact avec les outils (fiche 10). Outils = surfaces rigides "
                 "(gris) ; les particules ne sont pas les memes au cours du temps", fontsize=12)
    out1 = os.path.join(DOSSIER, "instants_contact.png")
    fig.savefig(out1, dpi=130)

    fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    ax.plot(course * 1e3, contacts, color=ROUGE, lw=1.2, label="en contact avec le poincon (a cet instant)")
    ax.plot(course * 1e3, touchees, color=BLEU, lw=2, label="particules differentes touchees (cumul)")
    ax.set_xlabel("course du poincon [mm]")
    ax.set_ylabel("nombre de particules")
    ax.legend()
    ax.grid(alpha=0.3)
    ax.set_title("Si le poincon agissait toujours sur les memes particules, la courbe bleue serait plate")
    out2 = os.path.join(DOSSIER, "contacts_course.png")
    fig.savefig(out2, dpi=130)

    with open(os.path.join(DOSSIER, "resume.csv"), "w") as f:
        f.write("t,course,contact_poincon,deja_touchees\n")
        for r in resume:
            f.write(",".join(f"{v:.6g}" for v in r) + "\n")
    print("contacts max", contacts.max(), "touchees fin", touchees[-1])
    for r in resume:
        print("t = %.1f us, course %.3f mm : contact %d, deja %d" % (r[0] * 1e6, r[1] * 1e3, r[2], r[3]))
    print(out1)
    print(out2)


if __name__ == "__main__":
    main()
