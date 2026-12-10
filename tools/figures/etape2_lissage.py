"""Étape 2 : lissage SPG — un champ lisse passe, le damier est effacé ; masse m_RS.

Cas : lissage. Remplace « spg2d --demo-lissage ».
    python3 tools/figures/etape2_lissage.py
"""
import matplotlib.pyplot as plt

from commun import enregistrer, lancer, lire, mesures, nuage

d = lancer("lissage", 2)
p = lire(d, "particules")
m = mesures(d)

fig, ax = plt.subplots(2, 3, figsize=(14, 8.4))
opt = dict(cmap="coolwarm", vmin=-1, vmax=1)
nuage(ax[0, 0], p, p["u_damier"], "damier u", **opt)
nuage(ax[0, 1], p, p["Pu_damier"], "P u (une moyenne)", **opt)
nuage(ax[0, 2], p, p["Au_damier"], "A u = P P u (lissage SPG)", **opt)
nuage(ax[1, 0], p, p["u_sinus"], "sinus u", **opt)
nuage(ax[1, 1], p, p["Au_sinus"], "A u (sinus) : presque inchange", **opt)
nuage(ax[1, 2], p, p["mRS_sur_rhoV0"], "masse SPG m_RS / (rho0 V0)", cmap="viridis")
fig.suptitle("Etape 2 : ||A u|| / ||u|| = %.3f pour le sinus, %.3f pour le damier (particules interieures)"
             % (m["attenuation_lisse"][0], m["attenuation_damier"][0]), fontsize=11)
fig.tight_layout()
enregistrer(fig, "etape2_lissage.png")
