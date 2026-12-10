"""Étape 4 : onde élastique dans une barre encastrée — DNI et MC-SPG contre l'exact.

Cas : onde_barre (le même, schéma changé avec --set). Remplace « spg2d --check-dynamique ».
    python3 tools/figures/etape4_onde.py
"""
import matplotlib.pyplot as plt

from commun import BLEU, GRIS, ORANGE, enregistrer, lancer, lire, mesures

fig, ax = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
# DNI en petites deformations (en grandes transformations elle est instable,
# fiche 05 § 6 : l'interface la refuse) ; MC-SPG : le cas tel quel
for a, schema, coul in ((ax[0], "DNI", BLEU), (ax[1], "MC-SPG", ORANGE)):
    sets = [f'methode.schema="{schema}"'] + (['methode.cinematique="petites"'] if schema == "DNI" else [])
    d = lancer("onde_barre", 2, sets, nom=f"onde_{schema}")
    c, m = lire(d, "courbes"), mesures(d)
    a.plot(c["t"], c["u_bout_exact"], color=GRIS, lw=1, label="exact (serie de Fourier)")
    a.plot(c["t"], c["u_bout"], color=coul, lw=1.5, label=schema)
    a.set_title("%s : erreur RMS / amplitude = %.3f" % (schema, m["erreur_bout"][0]), fontsize=10)
    a.set_xlabel("t [s]")
    a.legend(loc="lower left", fontsize=8)
ax[0].set_ylabel("deplacement du bout [m]")
fig.suptitle("Etape 4 : onde dans une barre encastree (2D)", fontsize=11)
enregistrer(fig, "etape4_onde.png")
