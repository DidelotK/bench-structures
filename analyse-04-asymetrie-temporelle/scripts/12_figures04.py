"""Une figure : ce que chaque temoin controle, et ce qu'il laisse passer."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import RESULTS  # noqa: E402

tp = json.loads((RESULTS / "temporel.json").read_text())
ctr = json.loads((RESULTS / "contrainte.json").read_text())
fen = json.loads((RESULTS / "fenetre.json").read_text())

pat = [tp["pathogene"]["reclassement"]["rapport_mh"], ctr["H6_rapport_mh"]]
pat_ic = [tp["pathogene"]["reclassement"]["ic95"], ctr["H6_ic95"]]
ben = [tp["benin"]["reclassement"]["rapport_mh"],
       ctr["benin_post_hoc"]["rapport_mh"]]
ben_ic = [tp["benin"]["reclassement"]["ic95"], ctr["benin_post_hoc"]["ic95"]]
libelles = ["Temoin large\n(derive globale seule)",
            "Apparie sur la contrainte\n(+ contrainte)"]

fig, ax = plt.subplots(figsize=(9.2, 5.6))
x = [0, 1]
lg = 0.34
for dec, vals, ics, coul, nom in ((-lg / 2, pat, pat_ic, "#b5342c", "pathogene"),
                                  (lg / 2, ben, ben_ic, "#2c5fb5", "benin")):
    pos = [xi + dec for xi in x]
    ax.bar(pos, vals, lg, color=coul, label=nom, zorder=3)
    for p, v, ic in zip(pos, vals, ics):
        ax.plot([p, p], ic, color="black", lw=1.4, zorder=4)
        ax.text(p, ic[1] * 1.12, f"{v:.2f}".replace(".", ","), ha="center",
                fontsize=10, fontweight="bold")

ax.axhline(1.0, color="#555", ls="--", lw=1.1, zorder=2)
ax.text(1.62, 1.08, "aucun effet", color="#555", fontsize=9)
ax.set_yscale("log")
ax.set_ylim(0.8, 60)
ax.set_xlim(-0.55, 2.3)
ax.set_xticks(x + [2])
ax.set_xticklabels(libelles + ["Fenetre appariee\n(+ duree)"])
ax.set_ylabel("rapport de risques de Mantel-Haenszel (echelle log)")
ax.set_title("Chaque temoin ajoute un controle — et le troisieme est impossible",
             fontsize=12.5, pad=14)
ax.bar([2], [0], lg)
ax.text(2, 1.9, "structurellement\ndegenere\n\n0 evenement temoin",
        ha="center", va="center", fontsize=9.5, color="#333",
        bbox=dict(boxstyle="round,pad=0.5", fc="#eee", ec="#999"))
ax.annotate("", xy=(2.28, 1.0), xytext=(-0.5, 1.0), arrowprops=dict(arrowstyle="-", lw=0))
ax.legend(loc="upper right", frameon=True)
ax.grid(axis="y", alpha=0.25, zorder=0)
ax.set_axisbelow(True)
fig.text(0.5, 0.012,
         "A contrainte appariee, le benin depasse le pathogene : la propagation "
         "d'etiquettes n'est pas une signature de PM5.",
         ha="center", fontsize=9.5, style="italic", color="#444")
fig.tight_layout(rect=(0, 0.045, 1, 1))
fig.savefig(RESULTS / "fig1_trois_temoins.png", dpi=150)
print("results/fig1_trois_temoins.png")
