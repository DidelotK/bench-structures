"""Figures de l'analyse 02. Aucune valeur en dur : tout vient de results/*.json."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import RESULTS  # noqa: E402

nulls = json.loads((RESULTS / "nulls.json").read_text())
loc = json.loads((RESULTS / "null_local.json").read_text())
TIERS = [("tier1_au_moins_1_etoile", ">= 1 etoile", "#4C72B0"),
         ("tier2_au_moins_2_etoiles", ">= 2 etoiles (primaire)", "#C44E52"),
         ("tier3_au_moins_3_etoiles", ">= 3 etoiles", "#55A868")]

# ---- figure 1 : courbe du nul C, rapport observe/attendu selon l'echelle W ----
fig, ax = plt.subplots(figsize=(8.6, 5.4))
X_GENE = 2000.0
for tier, label, col in TIERS:
    d = loc["tiers"][tier]["par_fenetre"]
    Ws = sorted(int(w) for w in d if d[w]["ratio_observe_sur_attendu"] is not None)
    ys = [d[str(w)]["ratio_observe_sur_attendu"] for w in Ws]
    r_gene = loc["tiers"][tier]["gene_entier_nul_B"]["ratio_observe_sur_attendu"]
    ax.plot(Ws + [X_GENE], ys + [r_gene], "o-", color=col, label=label, lw=2, ms=6)
    ax.plot([X_GENE], [r_gene], "s", color=col, ms=11, mfc="white", mew=2)

ax.axhline(1.0, color="black", lw=1, ls="--")
ax.text(4.4, 1.03, "observe = attendu", fontsize=8.5, va="bottom")
ax.axhline(0.80, color="gray", lw=0.9, ls=":")
ax.text(4.4, 0.815, "seuil H2 (0,80)", fontsize=8, color="gray", va="bottom")
ax.axhline(0.50, color="gray", lw=0.9, ls=":")
ax.text(4.4, 0.515, "seuil de lecture du nul C (0,50)", fontsize=8, color="gray",
        va="bottom")
ax.set_xscale("log")
ax.set_xticks([5, 10, 25, 50, 100, 200, 500, X_GENE])
ax.set_xticklabels(["5", "10", "25", "50", "100", "200", "500", "gene\nentier\n(nul B)"])
ax.set_xlabel("Echelle de permutation W : les etiquettes ne circulent qu'a "
              "l'interieur d'une fenetre de W residus")
ax.set_ylabel("positions mixtes observees / attendues")
ax.set_ylim(0, 1.15)
ax.set_xlim(4.0, 3200.0)
ax.set_title("A quelle echelle spatiale le deficit de positions mixtes disparait-il ?\n"
             "Il ne disparait pas : meme a 5 residus, l'observe reste sous l'attendu",
             fontsize=11)
ax.legend(title="niveau de preuve", frameon=False, loc="upper right",
          bbox_to_anchor=(0.995, 0.93))
ax.grid(alpha=0.25, which="both")
fig.tight_layout()
fig.savefig(RESULTS / "fig1_nul_local_echelle.png", dpi=150)
plt.close(fig)

# ---- figure 2 : observe contre attendu, les trois nuls, niveau primaire ----
fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
for ax, (tier, label, col) in zip(axes, TIERS):
    obs = nulls["tiers"][tier]["observe_positions_mixtes"]
    a = nulls["tiers"][tier]["nul_A"]["attendu_mixtes_forme_close"]
    b = nulls["tiers"][tier]["nul_B"]["attendu_mixtes"]
    c5 = loc["tiers"][tier]["par_fenetre"]["5"]["attendu_mixtes"]
    noms = ["observe", "nul A\n(placement\naleatoire)", "nul B\n(permutation\ngene entier)",
            "nul C\n(permutation\n5 residus)"]
    vals = [obs, a, b, c5]
    barres = ax.bar(noms, vals, color=[col, "#999999", "#999999", "#666666"])
    for r, v in zip(barres, vals):
        ax.text(r.get_x() + r.get_width() / 2, v, f"{v:,.0f}".replace(",", " "),
                ha="center", va="bottom", fontsize=9)
    ax.set_title(label, fontsize=10)
    ax.set_ylim(0, max(vals) * 1.22)
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="y", alpha=0.25)
axes[0].set_ylabel("nombre de positions mixtes")
fig.suptitle("Positions portant a la fois un faux-sens pathogene et un faux-sens benin : "
             "observe contre attendu sous trois nuls", fontsize=11.5)
fig.tight_layout()
fig.savefig(RESULTS / "fig2_observe_vs_attendu.png", dpi=150)
plt.close(fig)

# ---- figure 3 : distribution de permutation, niveau primaire ----
tier = nulls["tier_primaire"]
sim_b = np.load(RESULTS / f"nulB_{tier}.npy")
sim_c5 = np.load(RESULTS / f"nulC_{tier}_W5.npy")
obs = nulls["tiers"][tier]["observe_positions_mixtes"]
fig, ax = plt.subplots(figsize=(8.5, 4.6))
nb = f"{len(sim_b):,}".replace(",", " ")
ax.hist(sim_b, bins=40, color="#999999", alpha=0.85,
        label=f"nul B — permutation sur le gene entier ({nb} tirages)")
ax.hist(sim_c5, bins=40, color="#4C72B0", alpha=0.85,
        label=f"nul C — permutation dans 5 residus ({nb} tirages)")
ax.axvline(obs, color="#C44E52", lw=2.5, label=f"observe = {obs}")
ax.set_xlabel("nombre de positions mixtes sous permutation")
ax.set_ylabel("nombre de permutations")
libelle = {"tier1_au_moins_1_etoile": ">= 1 etoile",
           "tier2_au_moins_2_etoiles": ">= 2 etoiles (niveau primaire)",
           "tier3_au_moins_3_etoiles": ">= 3 etoiles"}[tier]
ax.set_title(f"Niveau {libelle} : l'observe est hors de toute permutation, "
             f"aux deux echelles", fontsize=11)
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(RESULTS / "fig3_distribution_permutation.png", dpi=150)
plt.close(fig)
print("fig1_nul_local_echelle.png, fig2_observe_vs_attendu.png, "
      "fig3_distribution_permutation.png")
