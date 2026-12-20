"""Derive la marge d'equivalence AVANT tout calcul, depuis une consequence.

La question de l'analyse 05 est de type equivalence : « ESM-2 n'apporte rien au-dela de la
conservation evolutive » ne se demontre pas par une difference non significative. Il faut
une marge, et cette marge doit venir d'une consequence, pas d'un multiple arbitraire.

La consequence retenue : **le nombre de variants benins qu'un curateur doit relire** pour
capturer 90 % des pathogenes. C'est la quantite que ces scores servent a reduire. Si
passer de la conservation a ESM-2 ne change pas ce fardeau de facon perceptible, ESM-2
n'apporte rien d'utile, quelle que soit la significativite d'un ecart d'AUROC.

Modele : ROC binormale a variances egales, benins ~ N(0,1), pathogenes ~ N(a,1), donc
AUROC = Phi(a/sqrt(2)). A sensibilite fixee, le taux de faux positifs se lit directement.
Ce modele ne sert QU'A convertir « 5 points de faux positifs » en « points d'AUROC » ; il
n'est ajuste sur aucune donnee de cette analyse.

Point d'ancrage : AUROC 0,890, la valeur **deja publiee** de l'ablation d'entropie de
position du rapport 01. C'est de l'information anterieure issue de mon propre depot, pas
de la comparaison a venir. Declare comme tel.

Aucune dependance a scipy : Phi vient de math.erf, son inverse d'une bissection.
"""
import json
import math
from pathlib import Path

SENSIBILITE = 0.90          # on capture 90 % des pathogenes
DELTA_FP = 0.05             # 5 points de faux positifs : le changement juge perceptible
ANCRAGE_AUROC = 0.890       # rapport 01, ablation d'entropie de position, deja publie


def Phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def Phi_inv(p, lo=-10.0, hi=10.0):
    for _ in range(200):
        m = (lo + hi) / 2.0
        if Phi(m) < p:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2.0


def a_depuis_auroc(auroc):
    return math.sqrt(2.0) * Phi_inv(auroc)


def auroc_depuis_a(a):
    return Phi(a / math.sqrt(2.0))


def fpr_a_sensibilite(a, sens=SENSIBILITE):
    """Taux de faux positifs au seuil qui capture `sens` des pathogenes."""
    t = a + Phi_inv(1.0 - sens)
    return 1.0 - Phi(t)


a0 = a_depuis_auroc(ANCRAGE_AUROC)
fpr0 = fpr_a_sensibilite(a0)
fpr_cible = fpr0 - DELTA_FP
if fpr_cible <= 0:
    raise SystemExit("marge inatteignable : le fardeau est deja sous le delta")
a1 = Phi_inv(1.0 - fpr_cible) - Phi_inv(1.0 - SENSIBILITE)
auroc1 = auroc_depuis_a(a1)
marge = auroc1 - ANCRAGE_AUROC

res = {
    "consequence": ("nombre de benins a relire pour capturer 90 % des pathogenes ; "
                    "un changement de 5 points de taux de faux positifs est juge "
                    "perceptible"),
    "sensibilite_fixee": SENSIBILITE,
    "delta_faux_positifs_juge_perceptible": DELTA_FP,
    "ancrage_auroc": ANCRAGE_AUROC,
    "ancrage_source": ("rapport 01, ablation d'entropie de position, valeur deja publiee ; "
                       "information anterieure, pas issue de la comparaison a venir"),
    "modele": "ROC binormale a variances egales, non ajustee sur les donnees",
    "fpr_a_l_ancrage": fpr0,
    "fpr_cible": fpr_cible,
    "auroc_correspondante": auroc1,
    "MARGE_EQUIVALENCE_AUROC": marge,
}
out = Path(__file__).resolve().parent.parent / "results" / "marge_equivalence.json"
out.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"ancrage AUROC                      {ANCRAGE_AUROC:.4f}")
print(f"faux positifs a 90 % de sensibilite {fpr0:.4f}")
print(f"cible apres -{DELTA_FP:.2f}                  {fpr_cible:.4f}")
print(f"AUROC correspondante               {auroc1:.4f}")
print(f"\n>>> MARGE D'EQUIVALENCE = {marge:.4f} d'AUROC")
print(f"\n{out.relative_to(out.parent.parent.parent)}")
