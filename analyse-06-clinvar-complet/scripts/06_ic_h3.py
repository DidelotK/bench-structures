"""Intervalle de confiance pour H3, et test de l'« inversion » entre tailles de modele.

POURQUOI, ET CE QUE CE SCRIPT N'EST PAS. H3 rend son verdict en comparant une estimation
PONCTUELLE a un seuil : `abs(mediane_tous - mediane_panel) <= MARGE`. Aucun intervalle.
La relecture adverse l'avait signale et c'etait reste un manque declare, non corrigible
sans toucher au pre-enregistrement.

Il est devenu bloquant au moment de qualifier un resultat : le 650M rend un ecart de
+0,0147 (sous le seuil, « se generalise ») et le 3B +0,0461 (au-dessus, « le panel
n'etait pas representatif »). Avant d'ecrire qu'un verdict s'inverse avec la taille du
modele, il faut savoir si les deux ecarts sont seulement distinguables - et le seuil de
0,0180 tombe JUSTE ENTRE les deux, ce qui est le motif meme d'un artefact de
franchissement.

CE SCRIPT NE CHANGE AUCUN VERDICT PRE-ENREGISTRE. Il ajoute une mesure d'incertitude,
calculee APRES avoir vu les estimations ponctuelles, et c'est declare comme tel. Le
verdict publie de H3 reste celui de la regle pre-enregistree. L'IC sert uniquement a dire
si la difference entre les deux modeles est etablie ou non.

Les genes sont rechantillonnes UNE SEULE FOIS par tirage et les deux modeles sont
recalcules sur le MEME rechantillon : les deux ecarts sont apparies par gene, donc les
traiter independamment surestimerait la variance de leur difference.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-06-clinvar-complet/scripts/06_ic_h3.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths06 import RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
PROFONDEUR = "20"
MODELES = {"650M": "esm2_t33_650M_UR50D", "3B": "esm2_t36_3B_UR50D"}


def charge(court):
    f = RESULTS / f"evaluation06_{court}.json"
    if not f.exists():
        sys.exit(f"ARRET : {f.name} absent. Lancer 03_evaluate06.py pour ce modele.")
    return json.loads(f.read_text(encoding="utf-8"))


ev = {k: charge(v) for k, v in MODELES.items()}
MARGE = ev["650M"]["H3"]["marge"]
panel = ev["650M"]["H3"]["genes_panel_retrouves"]
if panel != ev["3B"]["H3"]["genes_panel_retrouves"]:
    sys.exit("ARRET : les deux modeles ne retrouvent pas les memes genes du panel ; "
             "la comparaison appariee n'aurait pas de sens.")

tables = {k: v["H2"][PROFONDEUR]["par_gene"] for k, v in ev.items()}
genes = sorted(set(tables["650M"]) & set(tables["3B"]))
if set(tables["650M"]) != set(tables["3B"]):
    print(f"ATTENTION : tables par gene differentes, "
          f"{len(set(tables['650M']) ^ set(tables['3B']))} gene(s) non communs, ignores")
est_panel = np.array([g in panel for g in genes])
print(f"{len(genes)} genes evaluables communs, dont {int(est_panel.sum())} du panel : "
      f"{', '.join(panel)}")
print(f"marge pre-enregistree : {MARGE}")

A = {k: np.array([tables[k][g] for g in genes]) for k in MODELES}


def mediane_ponderee(v, w):
    """Mediane ponderee qui se reduit EXACTEMENT a np.median quand tous les poids valent 1.

    La premiere version prenait la premiere valeur dont le cumul depasse la moitie. Pour
    un groupe de taille PAIRE cette convention differe de np.median, qui moyenne les deux
    valeurs centrales. Le panel compte 6 genes : l'ecart du 650M ressortait a +0,0265 au
    lieu du +0,0147 publie, soit 0,0118 sur une quantite comparee a un seuil de 0,0180.
    Une divergence de convention aurait suffi a inverser le verdict a elle seule.

    Position de chaque valeur triee : (cumul - w/2) / total, puis interpolation lineaire
    en 0,5. Pour n pair et poids unitaires, 0,5 tombe pile entre les deux positions
    centrales et l'interpolation rend leur moyenne ; pour n impair, elle tombe sur la
    position centrale.
    """
    if w.sum() <= 0:
        return np.nan
    o = np.argsort(v, kind="stable")
    vs, ws = v[o], w[o]
    garde = ws > 0
    vs, ws = vs[garde], ws[garde]
    if ws.size == 0:
        return np.nan
    c = np.cumsum(ws)
    pos = (c - 0.5 * ws) / c[-1]
    return float(np.interp(0.5, pos, vs))


def ecart(a, poids):
    """mediane(tous) - mediane(panel), ponderee par les poids de rechantillonnage."""
    return (mediane_ponderee(a, poids)
            - mediane_ponderee(a[est_panel], poids[est_panel]))


un = np.ones(len(genes))
point = {k: ecart(A[k], un) for k in MODELES}
print()
for k in MODELES:
    v = ev[k]["H3"]
    print(f"{k:5s} ecart publie {v['ecart']:+.4f} | recalcule ici {point[k]:+.4f} "
          f"| verdict pre-enregistre : {v['verdict']}")

rng = np.random.default_rng(SEED)
n = len(genes)
t = {k: np.empty(N_BOOT) for k in MODELES}
diff = np.empty(N_BOOT)
for i in range(N_BOOT):
    # UN SEUL rechantillon de genes, applique aux deux modeles : ecarts apparies
    poids = np.bincount(rng.integers(0, n, n), minlength=n).astype(np.float64)
    for k in MODELES:
        t[k][i] = ecart(A[k], poids)
    diff[i] = t["3B"][i] - t["650M"][i]


def ic(x):
    f = np.isfinite(x)
    return (float(np.percentile(x[f], 2.5)), float(np.percentile(x[f], 97.5)),
            float(f.mean()))


sortie = {
    "avertissement": ("IC calcule APRES avoir vu les estimations ponctuelles. Ne change "
                      "aucun verdict pre-enregistre ; sert a dire si la difference entre "
                      "tailles de modele est etablie."),
    "n_bootstrap": N_BOOT, "seed": SEED, "profondeur": int(PROFONDEUR),
    "n_genes_evaluables": n, "n_genes_panel": int(est_panel.sum()),
    "genes_panel": panel, "marge": MARGE, "appariement": "un seul rechantillon de genes "
    "par tirage, applique aux deux modeles",
}
print()
for k in MODELES:
    lo, hi, part = ic(t[k])
    chevauche = lo <= MARGE <= hi
    sortie[k] = {"ecart": point[k], "ic95": [lo, hi], "part_tirages_finis": part,
                 "ic_contient_la_marge": bool(chevauche)}
    print(f"{k:5s} ecart {point[k]:+.4f}  IC95 [{lo:+.4f} ; {hi:+.4f}]  "
          f"-> l'IC {'CONTIENT' if chevauche else 'exclut'} le seuil {MARGE}")

lo, hi, part = ic(diff)
contient_zero = lo <= 0.0 <= hi
sortie["difference_3B_moins_650M"] = {
    "point": float(point["3B"] - point["650M"]), "ic95": [lo, hi],
    "part_tirages_finis": part, "ic_contient_zero": bool(contient_zero),
    "conclusion": ("difference NON etablie : l'IC de la difference contient zero"
                   if contient_zero else
                   "difference etablie : l'IC de la difference exclut zero"),
}
print()
print(f"difference 3B - 650M : {point['3B'] - point['650M']:+.4f}  "
      f"IC95 [{lo:+.4f} ; {hi:+.4f}]")
print(f"  -> {sortie['difference_3B_moins_650M']['conclusion']}")

# --- multiplicite : combien d'hypotheses, et quelle chance qu'une bascule ---
sortie["multiplicite"] = {
    "n_hypotheses_analyse06": 5, "n_hypotheses_analyse07": 5,
    "n_tailles": 2,
    "note": ("Aucune correction pour multiplicite n'est appliquee : elle n'etait pas "
             "pre-enregistree et l'ajouter apres coup serait un choix post hoc. Le fait "
             "est rapporte pour que le lecteur en tienne compte : sur dix comparaisons "
             "rendues a deux tailles, observer au moins un franchissement de seuil n'est "
             "pas un evenement rare."),
}

(RESULTS / "ic_h3.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                                    encoding="utf-8")
print(f"\n{RESULTS / 'ic_h3.json'}")
