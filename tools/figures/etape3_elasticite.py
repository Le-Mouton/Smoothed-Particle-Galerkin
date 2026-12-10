"""Étape 3 : élasticité statique — poutre de Timoshenko et spectre DNI / SPG.

Cas : poutre_timoshenko et spectre (2D). Remplace « spg2d --demo-elasticite ».
    python3 tools/figures/etape3_elasticite.py
"""
import matplotlib.pyplot as plt
import numpy as np

from commun import BLEU, ORANGE, enregistrer, lancer, lire, mesures, nuage  # noqa: F401

dp = lancer("poutre_timoshenko", 2)
p, mp = lire(dp, "particules"), mesures(dp)
ds = lancer("spectre", 2)
sp, ms = lire(ds, "spectre"), mesures(ds)

fig = plt.figure(figsize=(14, 9))
# 1) poutre : forme déformée (amplifiée) colorée par sigma_xx, et erreur
a = fig.add_subplot(2, 2, 1)
k = 0.1 * (p["X0_x"].max() - p["X0_x"].min()) / np.abs(p["u_y"]).max()
d = {"x": p["X0_x"] + k * p["u_x"], "y": p["X0_y"] + k * p["u_y"]}
nuage(a, d, p["sigma_xx"] / 1e6, "poutre : deformee (x %.0f), sigma_xx [MPa]" % k, cmap="coolwarm", x="x", y="y")
b = fig.add_subplot(2, 2, 2)
nuage(b, p, (p["sigma_xx"] - p["sigma_xx_exact"]) / 1e6, "sigma_xx - exact [MPa]", cmap="coolwarm")
# 2) spectre : w2 / w2max des modes non rigides, DNI et SPG
r = sp["mode"] >= 3
c = fig.add_subplot(2, 2, 3)
c.semilogy(sp["mode"][r], sp["w2_dni"][r], ".", ms=3, color=BLEU, label="DNI (u^ = P U~)")
c.semilogy(sp["mode"][r], sp["w2_spg"][r], ".", ms=3, color=ORANGE, label="SPG (u = A U~)")
c.set_xlabel("n. du mode (sans les 3 modes rigides)")
c.set_ylabel("w2 / w2max")
c.set_title("spectre du carre libre", fontsize=10)
c.legend()
# 3) oscillation de chaque mode contre sa « raideur » : un mode tres oscillant
#    (damier) qui ne coute presque rien est un mode parasite
e = fig.add_subplot(2, 2, 4)
e.semilogx(sp["w2_dni"][r], sp["osc_dni"][r], ".", ms=4, color=BLEU, label="DNI")
e.semilogx(sp["w2_spg"][r], sp["osc_spg"][r], ".", ms=4, color=ORANGE, label="SPG")
e.set_xlabel("w2 / w2max (cout du mode)")
e.set_ylabel("oscillation ||phi - P phi|| / ||phi||")
e.set_title("oscillation de chaque mode contre son cout", fontsize=10)
e.legend()
fig.suptitle("Etape 3 : poutre erreur u %.1f %%, sigma_xx %.1f %% ; damier %.1f fois plus raide en SPG qu'en DNI"
             % (100 * mp["erreur_u_L2"][0], 100 * mp["erreur_sigma_xx"][0], ms["rapport_damier_spg_dni"][0]),
             fontsize=11)
fig.tight_layout()
enregistrer(fig, "etape3_elasticite.png")
