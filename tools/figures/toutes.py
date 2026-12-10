"""Refait toutes les figures (dans solver/output/figures/).
    python3 tools/figures/toutes.py
"""
import os
import runpy

ici = os.path.dirname(os.path.abspath(__file__))
for s in ("etape1_psi", "etape2_lissage", "etape3_elasticite", "etape4_onde", "etape6_taylor",
          "fiche10_contact_poinconnage"):
    print("==", s)
    runpy.run_path(os.path.join(ici, s + ".py"), run_name="__main__")
