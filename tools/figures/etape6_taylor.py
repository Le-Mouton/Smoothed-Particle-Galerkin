"""Étape 6 : barre de Taylor cuivre — forme finale (eps_p) et énergies.

Cas : taylor_cuivre (2D par défaut : quelques secondes ; --3d : ~1 min).
Remplace « spg3d --demo-taylor ».
    python3 tools/figures/etape6_taylor.py [--3d]
"""
import sys

import matplotlib.pyplot as plt

from commun import BLEU, GRIS, ORANGE, VERT, enregistrer, lancer, lire, mesures, nuage

dim = 3 if "--3d" in sys.argv else 2
d = lancer("taylor_cuivre", dim)
p, c, m = lire(d, "particules"), lire(d, "courbes"), mesures(d)

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.5), gridspec_kw={"width_ratios": [1, 1.4]})
if dim == 3:  # coupe dans le plan y ~ 0
    k = abs(p["X0_y"]) < 0.6 * (p["X0_x"][1] - p["X0_x"][0] if len(p["X0_x"]) > 1 else 1)
    p = {n: v[k] for n, v in p.items()}
    nuage(a, p, p["eps_p"], "eps_p (coupe y = 0)", x="x", y="z")
    a.set_ylabel("z [mm]")
else:
    nuage(a, p, p["eps_p"], "eps_p a la fin", x="x", y="y")
b.plot(c["t"] * 1e6, c["E_cin"], color=BLEU, label="energie cinetique")
b.plot(c["t"] * 1e6, c["W_int"], color=ORANGE, label="travail interieur")
b.plot(c["t"] * 1e6, c["W_plast"], color=VERT, label="dont plastique")
b.plot(c["t"] * 1e6, c["E_cin"] + c["W_int"], color=GRIS, lw=1, label="total")
b.set_xlabel("t [us]")
b.set_ylabel("energie [J]" + (" par m d'epaisseur" if dim == 2 else ""))
b.legend(fontsize=8)
fig.suptitle("Etape 6 : Taylor cuivre %dD, Lf = %.2f mm, Df = %.2f mm" % (dim, 1e3 * m["Lf"][0], 1e3 * m["Df"][0]),
             fontsize=11)
fig.tight_layout()
enregistrer(fig, f"etape6_taylor_{dim}d.png")
