"""Figures du rapport 03. Aucune valeur en dur : tout vient de results/*.json."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import RESULTS  # noqa: E402

pv = json.loads((RESULTS / "pvaleurs.json").read_text())
h7 = json.loads((RESULTS / "h7_appariement.json").read_text())
sym = json.loads((RESULTS / "symetrie.json").read_text())
T1, NB, NC = "tier1_au_moins_1_etoile", "nul_B_gene_entier", "nul_C_fenetre_25"
CL = ["P", "B", "VUS_incertain", "VUS_conflit"]
LIB = {"P": "pathogene", "B": "benin", "VUS_incertain": "VUS incertain",
       "VUS_conflit": "VUS conflit"}

# ---- figure 1 : observe contre attendu, par classe ----
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.4, 4.8),
                             gridspec_kw={"width_ratios": [1.25, 1]})
x = np.arange(len(CL))
obs = [pv["tiers"][T1][NB][c]["part_observee"] for c in CL]
ab = [pv["tiers"][T1][NB][c]["part_attendue"] for c in CL]
ac = [pv["tiers"][T1][NC][c]["part_attendue"] for c in CL]
for dx, v, col, lab in [(-0.27, obs, "#C44E52", "observe"),
                        (0.0, ab, "#999999", "attendu, permutation sur le gene"),
                        (0.27, ac, "#555555", "attendu, permutation dans 25 residus")]:
    b = a1.bar(x + dx, v, 0.26, color=col, label=lab)
    for r, y in zip(b, v):
        a1.text(r.get_x() + r.get_width() / 2, y, f"{y:.1%}".replace(".", ","),
                ha="center", va="bottom", fontsize=7.5)
a1.set_xticks(x); a1.set_xticklabels([LIB[c] for c in CL], fontsize=9)
a1.set_ylabel("part parmi les « autres » substitutions")
a1.set_ylim(0, max(max(obs), max(ab)) * 1.2)
a1.yaxis.set_major_formatter(
    matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
a1.legend(frameon=False, fontsize=8.5)
a1.grid(axis="y", alpha=0.25)
a1.set_title("Aux positions portant un pathogene,\nles autres substitutions sont ce "
             "qu'elles sont — et pas ce qu'on attendrait", fontsize=10.5)

rb = [pv["tiers"][T1][NB][c]["ratio"] for c in CL]
rc = [pv["tiers"][T1][NC][c]["ratio"] for c in CL]
a2.axhline(1.0, color="black", lw=1, ls="--")
a2.plot(x, rb, "o-", color="#999999", lw=2, ms=8, label="contre le gene entier")
a2.plot(x, rc, "s-", color="#555555", lw=2, ms=7, label="contre 25 residus")
for i, (u, v) in enumerate(zip(rb, rc)):
    a2.text(i, max(u, v) * 1.07, f"{u:.3f}".replace(".", ","), ha="center", fontsize=8)
a2.set_yscale("log"); a2.set_xticks(x)
a2.set_xticklabels([LIB[c] for c in CL], fontsize=9)
a2.set_ylabel("observe / attendu (echelle log)")
a2.legend(frameon=False, fontsize=8.5); a2.grid(alpha=0.25, which="both")
a2.set_title("Les deux explications predisent le meme sens\npour le pathogene : "
             "la mesure ne departage pas", fontsize=10.5)
fig.tight_layout()
fig.savefig(RESULTS / "fig1_observe_vs_attendu03.png", dpi=150)
plt.close(fig)

# ---- figure 2 : H7 et symetrie ----
fig, (b1, b2) = plt.subplots(1, 2, figsize=(11.6, 4.4))
v = [h7["avec_autre_P"]["part_P"], h7["sans_autre_P"]["part_P"]]
bb = b1.bar(["un autre pathogene\nau meme residu", "aucun pathogene\nau meme residu"],
            v, color=["#C44E52", "#999999"], width=0.55)
for r, y, nn in zip(bb, v, [h7["avec_autre_P"]["n"], h7["sans_autre_P"]["n"]]):
    b1.text(r.get_x() + r.get_width() / 2, y, f"{y:.2%}".replace(".", ",")
            + f"\n(n = {nn:,})".replace(",", " "), ha="center", va="bottom", fontsize=9)
b1.set_ylabel("part classee pathogene")
b1.set_ylim(0, max(v) * 1.35)
b1.grid(axis="y", alpha=0.25)
b1.set_title(f"Variants a preuve minimale (1 soumetteur, 1 etoile)\nrapport "
             f"{h7['H7_ratio']:.1f}".replace(".", ",")
             + f" — l'effet survit a l'appariement", fontsize=10.5)

noms = ["voisin pathogene\n-> pathogene", "voisin benin\n-> benin"]
rr = [sym["contrastes"]["P_voisin_P"]["ratio"], sym["contrastes"]["B_voisin_B"]["ratio"]]
ic = [sym["contrastes"]["P_voisin_P"]["ic95"], sym["contrastes"]["B_voisin_B"]["ic95"]]
err = np.array([[r - i[0] for r, i in zip(rr, ic)], [i[1] - r for r, i in zip(rr, ic)]])
bb = b2.bar(noms, rr, yerr=err, capsize=5, color=["#C44E52", "#4C72B0"], width=0.5)
for r, y in zip(bb, rr):
    b2.text(r.get_x() + r.get_width() / 2, y * 1.12, f"{y:.2f}".replace(".", ","),
            ha="center", fontsize=10)
b2.axhline(1.0, color="black", lw=1, ls="--")
b2.set_yscale("log"); b2.set_ylabel("rapport avec voisin / sans voisin (log)")
b2.grid(axis="y", alpha=0.25, which="both")
b2.set_title(f"Le regroupement est asymetrique d'un facteur "
             f"{sym['asymetrie_P_sur_B']:.1f}".replace(".", ",")
             + "\nmais les deux explications le predisent", fontsize=10.5)
fig.tight_layout()
fig.savefig(RESULTS / "fig2_h7_et_symetrie.png", dpi=150)
plt.close(fig)
print("fig1_observe_vs_attendu03.png, fig2_h7_et_symetrie.png")
