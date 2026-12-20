"""Evalue ESM-2 sur tout ClinVar >= 2 etoiles. H1 a H5 de QUESTION-06.md.

IC par bootstrap GROUPE PAR GENE, 10 000 tirages, seed 0. A 7 068 grappes les
intervalles sont serres, contrairement aux 14 du rapport 01 : c'est ce qui donne a cette
analyse la resolution qui manquait.

Tout seuil portant sur une statistique sans loi connue (H2, H5) vient avec son nul.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "scripts"))
from metrics import auroc_gpu  # noqa: E402
from paths06 import AA, MIN_PAR_CLASSE, PROCESSED, RESULTS, SCORES  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--model", default="facebook/esm2_t33_650M_UR50D")
a = ap.parse_args()
court = a.model.split("/")[-1]

SEED, N_BOOT, N_SIM = 0, 10_000, 10_000
# Tirages du bootstrap PAR GENE. Ils alimentent les poids 1/var du Q de Cochran : a 200
# l'erreur relative sur la variance est d'environ 10 %, donc les poids etaient pilotes par
# le bruit Monte-Carlo du bootstrap et non par l'incertitude reelle.
N_BOOT_GENE = 10_000
MARGE = 0.0180          # QUESTION-06.md paragraphe 4, reprise de l'analyse 05
SEUIL_P_Q = 0.01        # H2
H5_SUIT, H5_NON = 0.50, 0.20


def rangs(x):
    o = np.argsort(x, kind="stable")
    sv = x[o]
    gid = np.cumsum(np.r_[True, sv[1:] != sv[:-1]]) - 1
    cnt = np.bincount(gid)
    moy = np.cumsum(np.r_[0, cnt[:-1]]) + (cnt - 1) / 2.0 + 1.0
    r = np.empty(x.size, dtype=np.float64)
    r[o] = moy[gid]
    return r


def auroc(s, y):
    n1 = float(y.sum()); n0 = float(y.size - n1)
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rangs(s)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def spearman(x, yv):
    rx, ry = rangs(x), rangs(yv)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


class AurocPondere:
    def __init__(self, s, y):
        o = np.argsort(s, kind="stable")
        self.o = o
        sv = s[o]
        self.gid = np.cumsum(np.r_[True, sv[1:] != sv[:-1]]) - 1
        self.ng = int(self.gid[-1]) + 1
        self.pos = (y[o] == 1)

    def __call__(self, w):
        wo = w[self.o]
        wp, wn = wo * self.pos, wo * ~self.pos
        Wp, Wn = wp.sum(), wn.sum()
        if Wp <= 0 or Wn <= 0:
            return np.nan
        egal = np.bincount(self.gid, weights=wn, minlength=self.ng)
        dessous = np.cumsum(egal) - egal
        return float(wp @ (dessous[self.gid] + 0.5 * egal[self.gid]) / (Wp * Wn))


# --- jeu et scores ---
d = np.load(PROCESSED / "dataset06.npz", allow_pickle=True)
gene, pos, wt, mut, label = d["gene"], d["pos"], d["wt"], d["mut"], d["label"]
lp = {}
# Ne lire QUE les lots que le manifeste declare. Un glob relirait les lots perimes que
# 02_score06.py vient d'ecarter, et un score obsolete (autre fenetre, autre modele)
# entrerait dans l'evaluation sans rien signaler.
_dossier_lots = SCORES / court
_manifeste = _dossier_lots / "manifeste.json"
if not _manifeste.exists():
    raise SystemExit(
        f"{_manifeste} absent : relancer 02_score06.py. Sans manifeste on ne peut pas "
        f"distinguer un lot a jour d'un lot perime.")
_m = json.loads(_manifeste.read_text(encoding="utf-8"))
_attendus = [_dossier_lots / n for n in _m["lots"]]
_absents = [f.name for f in _attendus if not f.exists()]
if _absents:
    raise SystemExit(
        f"{len(_absents)} lot(s) annonce(s) par le manifeste sont absents "
        f"({', '.join(_absents[:4])}) : le scoring est incomplet.")
_ignores = [f.name for f in _dossier_lots.glob("lot_*.json.gz")
            if f.name not in set(_m["lots"])]
if _ignores:
    print(f"  {len(_ignores)} fichier(s) de lot hors manifeste, ignore(s) : "
          f"{', '.join(_ignores[:4])}")
for f in _attendus:
    lp.update(json.loads(gzip.open(f, "rt", encoding="utf-8").read()))
print(f"{len(lp)} positions chargees depuis le cache")

n = gene.size
score_esm = np.full(n, np.nan)
score_pos_entropy = np.full(n, np.nan)
for i in range(n):
    e = lp.get(f"{gene[i]}:{int(pos[i])}")
    if e is None:
        continue
    v = np.asarray(e["lp"], dtype=np.float64)
    # ORIENTATION : « eleve = pathogene », comme scripts/04_baselines.py:167.
    # Le log-odds brut log p(mut) - log p(wt) est NEGATIF pour un variant deleterie,
    # donc l'utiliser tel quel inverse le predicteur : l'essai a echelle reduite de la
    # phase B a sorti une AUROC de 0,1046 au lieu de 0,8954. Sans cette ligne, le
    # rapport aurait titre qu'ESM-2 fait pire que le hasard.
    score_esm[i] = -(v[mut[i]] - v[wt[i]])
    p = np.exp(v - v.max()); p /= p.sum()
    nz = p > 0
    score_pos_entropy[i] = -float(-(p[nz] * np.log2(p[nz])).sum())
ok = ~np.isnan(score_esm)
print(f"{int(ok.sum())} variants scores sur {n}")
# Un variant non score disparait du perimetre, du denominateur, du null et de H1, sans
# erreur. C'est precisement ce qu'un cache perime produisait. On exige la couverture.
if int(ok.sum()) != n:
    manquants = sorted({f"{gene[i]}:{int(pos[i])}"
                        for i in np.flatnonzero(~ok)})[:10]
    raise AssertionError(
        f"{n - int(ok.sum())} variant(s) sans score sur {n}. Le cache de scoring est "
        f"incomplet ou perime pour ces positions : {', '.join(manquants)}. "
        f"Refus de publier un perimetre ampute en silence.")
gene, label = gene[ok], label[ok]
score_esm, score_pos_entropy = score_esm[ok], score_pos_entropy[ok]

# --- null d'identite de gene (amendement du 20 decembre 2026) ---
# La prevalence EN ECHANTILLON inclut l'etiquette du variant qu'elle pretend predire :
# c'est une fuite. Et 73,8 % des genes ne portent qu'une seule classe, pour lesquels
# « la prevalence du gene » EST l'etiquette. Le null en echantillon sur tous les genes
# atteint 0,9509 et BATTRAIT ESM-2 : ce serait un artefact, pas un resultat.
# Le null defendable est donc : laisser-un-dehors, sur les genes a deux classes.
noms = sorted(set(gene.tolist()))
gi = np.searchsorted(noms, gene)
K = len(noms)
somme = np.bincount(gi, weights=label.astype(float), minlength=K)
total = np.bincount(gi, minlength=K)
prev_gene = somme / np.maximum(total, 1)

null_en_echantillon = prev_gene[gi]
# laisser-un-dehors : la prevalence du gene SANS le variant courant
null_loo = (somme[gi] - label) / np.maximum(total[gi] - 1, 1)

# LISSAGE (correction du 20 decembre au soir). Le laisser-un-dehors BRUT est
# l'estimateur de prevalence le plus degrade qui existe, et il l'est surtout sur les
# petits genes : sur un gene a 2 variants il n'estime rien. L'ecart entre lui et tout
# lissage vaut 45 a 105 % de la marge, donc le verdict de H1 dependait d'un choix
# d'estimateur non declare, favorable au resultat espere. On lisse vers la prevalence
# globale, correctif standard de ce probleme precis.
ALPHA = 5.0
p_global = float(label.mean())
null_lisse = ((somme[gi] - label + ALPHA * p_global)
              / (total[gi] - 1 + ALPHA))

# Pour un gene SINGLETON, total-1 = 0 : le laisser-un-dehors brut donnait
# (somme - label)/1 = 0 quelle que soit l'etiquette, une valeur FABRIQUEE par le
# np.maximum(..., 1) cense proteger la division. Le lisse rend p_global, qui est
# l'estimation honnete en l'absence de toute information propre au gene.
n_singletons = int((total[gi] == 1).sum())
mono = (prev_gene == 0.0) | (prev_gene == 1.0)
deux_classes = ~mono[gi]

score_gene_null = null_lisse        # le null retenu (lisse, alpha = 5)
print(f"\nnull d'identite de gene : {int(mono.sum())} gene(s) mono-classe sur {K} "
      f"({100 * mono.mean():.1f} %), ecartes de H1 ; "
      f"{int(deux_classes.sum())} variants retenus sur {label.size}")

champs = {"score_esm": score_esm, "score_pos_entropy": score_pos_entropy,
          "score_gene_null": score_gene_null}
calc = {c: AurocPondere(v, label) for c, v in champs.items()}
un = np.ones(label.size)
point = {c: calc[c](un) for c in champs}
print("\nAUROC poolee : " + "  ".join(f"{c}={point[c]:.4f}" for c in champs))

rng = np.random.default_rng(SEED)
tir = {c: np.empty(N_BOOT) for c in champs}
for b in range(N_BOOT):
    w = np.bincount(rng.integers(0, K, K), minlength=K).astype(np.float64)[gi]
    for c in champs:
        tir[c][b] = calc[c](w)

def ic(x):
    """IC a 95 % par percentiles, qui REFUSE de mentir sur le nombre de tirages.

    La version precedente jetait les NaN en silence : un IC calcule sur 60 % des
    repliques aurait ete publie comme un IC a 10 000 tirages, et 100 % de NaN levait un
    IndexError opaque.
    """
    n0 = x.size
    x = x[np.isfinite(x)]
    if x.size == 0:
        raise AssertionError(
            f"IC impossible : les {n0} tirages du bootstrap sont tous non finis.")
    if x.size < 0.9 * n0:
        raise AssertionError(
            f"IC refuse : seuls {x.size} tirages sur {n0} sont finis ({100 * x.size / n0:.1f} %). "
            f"Un intervalle bati sur une fraction des repliques n'est pas un IC a 95 %.")
    if x.size != n0:
        print(f"      IC : {n0 - x.size} tirage(s) non fini(s) sur {n0}, ecarte(s)")
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]

def lecture_eq(lo, hi):
    if lo > MARGE:
        return "atteinte"
    if lo >= -MARGE and hi <= MARGE:
        return "equivalence : ESM-2 ne fait que reconnaitre le gene"
    return "indetermine"

res = {"modele": a.model, "seed": SEED, "n_bootstrap": N_BOOT,
       "n_bootstrap_par_gene": N_BOOT_GENE, "marge": MARGE,
       "n_variants": int(label.size), "n_pathogene": int(label.sum()),
       "n_benin": int(label.size - label.sum()), "n_genes": K,
       "auroc_poolee": point, "ic95_grappe_gene": {c: ic(tir[c]) for c in champs}}

# --- H1 : ESM-2 contre le null d'identite, sur les genes a DEUX classes ---
# Les quatre variantes du null sont rapportees pour que le lecteur juge lui-meme le
# choix ; la conclusion ne porte que sur celle qui est defendable.
res["null_variantes"] = {
    "en_echantillon_tous_genes": auroc(null_en_echantillon, label),
    "en_echantillon_deux_classes": auroc(null_en_echantillon[deux_classes],
                                         label[deux_classes]),
    "loo_tous_genes": auroc(null_loo, label),
    "loo_deux_classes": auroc(null_loo[deux_classes], label[deux_classes]),
    "loo_lisse_alpha5_deux_classes": auroc(null_lisse[deux_classes],
                                           label[deux_classes]),
    "loo_lisse_alpha1_deux_classes": auroc(
        ((somme[gi] - label + 1.0 * p_global) / (total[gi] - 1 + 1.0))[deux_classes],
        label[deux_classes]),
    "loo_lisse_alpha10_deux_classes": auroc(
        ((somme[gi] - label + 10.0 * p_global) / (total[gi] - 1 + 10.0))[deux_classes],
        label[deux_classes]),
    "n_genes_singletons": n_singletons,
    "alpha": ALPHA,
    "prevalence_globale": p_global,
    "retenu": "loo_lisse_alpha5_deux_classes",
    "n_genes_mono_classe": int(mono.sum()),
    "n_variants_deux_classes": int(deux_classes.sum()),
}
print("\nnull, variantes : " + "  ".join(
    f"{k}={v:.4f}" for k, v in res["null_variantes"].items()
    if isinstance(v, float)))

g2 = gene[deux_classes]
y2 = label[deux_classes]
noms2 = sorted(set(g2.tolist()))
gi2 = np.searchsorted(noms2, g2)
K2 = len(noms2)
ch2 = {"score_esm": score_esm[deux_classes],
       "score_gene_null": null_lisse[deux_classes]}
calc2 = {c: AurocPondere(v, y2) for c, v in ch2.items()}
pt2 = {c: calc2[c](np.ones(y2.size)) for c in ch2}
rng2 = np.random.default_rng(SEED)
t2 = {c: np.empty(N_BOOT) for c in ch2}
for b in range(N_BOOT):
    w = np.bincount(rng2.integers(0, K2, K2), minlength=K2).astype(np.float64)[gi2]
    for c in ch2:
        t2[c][b] = calc2[c](w)
dd = t2["score_esm"] - t2["score_gene_null"]
lo, hi = ic(dd)
res["H1"] = {"perimetre": "genes portant les deux classes, null laisser-un-dehors "
                          "lisse vers la prevalence globale (alpha = 5)",
             "n_genes": K2, "n_variants": int(y2.size),
             "auroc_esm": pt2["score_esm"], "auroc_null": pt2["score_gene_null"],
             "delta": pt2["score_esm"] - pt2["score_gene_null"],
             "ic95_grappe_gene": [lo, hi], "marge": MARGE,
             "verdict": lecture_eq(lo, hi)}
print(f"\nH1  sur {K2} genes a deux classes ({y2.size} variants)")
print(f"    ESM-2 {pt2['score_esm']:.4f} - null lisse a={ALPHA:g} "
      f"{pt2['score_gene_null']:.4f} "
      f"= {res['H1']['delta']:+.4f}  IC [{lo:+.4f} ; {hi:+.4f}]  "
      f"-> {res['H1']['verdict'].upper()}")

# H4 : ablation emboitee, declaree comme telle
dd = tir["score_pos_entropy"] - tir["score_esm"]
lo4, hi4 = ic(dd)
res["H4"] = {"delta": point["score_pos_entropy"] - point["score_esm"],
             "ic95_grappe_gene": [lo4, hi4],
             "nature": "ablation emboitee : ne peut pas trancher seule ; "
                       "version non emboitee dans l'analyse 05"}
print(f"H4  entropie - log-odds     = {res['H4']['delta']:+.4f}  "
      f"IC [{lo4:+.4f} ; {hi4:+.4f}]  (emboitee)")

# H2 : heterogeneite intra-gene sur les genes evaluables
# --- variance bootstrap par gene, vectorisee ---
# Elle alimente les poids 1/var du Q de Cochran. A 200 tirages l'erreur relative sur la
# variance est d'environ 10 %, donc les poids etaient pilotes par le bruit Monte-Carlo du
# bootstrap et non par l'incertitude reelle. Le chemin vectorise rend 10 000 tirages moins
# couteux que ne l'etaient 200 en boucle Python.
_DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
_GEN = torch.Generator(device=_DEVICE).manual_seed(SEED)


def variance_bootstrap(s_g, y_g, n_boot=N_BOOT_GENE):
    """Variance de l'AUROC d'un gene, par bootstrap stratifie sur ses propres classes.

    Un seul tirage d'indices par replique : la version precedente en faisait deux (un pour
    le score, un pour l'etiquette), ce qui n'etait pas faux - tirer dans ip rend toujours
    l'etiquette 1 - mais consommait quatre tirages par iteration et couplait le flux rng de
    H2 a celui de H5.
    """
    ip = np.flatnonzero(y_g == 1)
    ineg = np.flatnonzero(y_g == 0)
    if ip.size == 0 or ineg.size == 0:
        return 0.0
    sc = torch.as_tensor(s_g, dtype=torch.float64, device=_DEVICE)
    tip = torch.as_tensor(ip, device=_DEVICE)
    tin = torch.as_tensor(ineg, device=_DEVICE)
    n = ip.size + ineg.size
    # par morceaux, pour ne pas depasser la memoire sur un gene tres fourni
    morceau = max(1, min(n_boot, 4_000_000 // max(1, n)))
    bl = None
    tirages = []
    for debut in range(0, n_boot, morceau):
        b = min(morceau, n_boot - debut)
        pi = tip[torch.randint(ip.size, (b, ip.size), generator=_GEN, device=_DEVICE)]
        ni = tin[torch.randint(ineg.size, (b, ineg.size), generator=_GEN,
                               device=_DEVICE)]
        idx = torch.cat([pi, ni], dim=1)
        if bl is None or bl.shape[0] != b:
            bl = torch.cat([torch.ones(b, ip.size, device=_DEVICE, dtype=torch.float64),
                            torch.zeros(b, ineg.size, device=_DEVICE,
                                        dtype=torch.float64)], dim=1)
        tirages.append(auroc_gpu(sc[idx], bl).cpu())
    d = torch.cat(tirages).numpy()
    d = d[np.isfinite(d)]
    if d.size < 2:
        return 0.0
    return float(np.var(d, ddof=1))



res["H2"] = {}
for mini in MIN_PAR_CLASSE:
    ev = [g for g in noms
          if (label[gene == g] == 1).sum() >= mini
          and (label[gene == g] == 0).sum() >= mini]
    th, var = [], []
    for g in ev:
        m = gene == g
        s_g, y_g = score_esm[m], label[m]
        th.append(auroc(s_g, y_g))
        var.append(variance_bootstrap(s_g, y_g, N_BOOT_GENE))
    th, var = np.array(th), np.array(var)
    # Meme defaut que 08_heterogeneite.py : un gene parfaitement separe a une variance
    # bootstrap exactement nulle, donc un poids infini, donc theta_bar et Q a NaN - et
    # « if Q > 0 » etant faux pour NaN, I2 et les p-valeurs ressortent FABRIQUES a 0.
    # Ici on ecarte ces genes en les comptant, puis on exige la finitude.
    degeneres = [g for g, v in zip(ev, var) if not v > 0]
    garde = var > 0
    th, var = th[garde], var[garde]
    ev = [g for g, k in zip(ev, garde) if k]
    if degeneres:
        print(f"      {len(degeneres)} gene(s) a variance nulle ecarte(s)")
    if th.size < 2:
        # Condition de petit echantillon, pas un defaut : on la consigne et on continue,
        # au lieu d'arreter toute la chaine avant les tables.
        print(f"      n>={mini} : moins de 2 genes a variance non nulle, non evaluable")
        res["H2"][str(mini)] = {
            "n_genes_a_variance_non_nulle": int(th.size),
            "n_genes_variance_nulle_ecartes": len(degeneres),
            "evaluable": False,
            "motif": "moins de 2 genes a variance bootstrap non nulle",
        }
        continue
    # Ecarter les variances EXACTEMENT nulles ne suffit pas : un gene presque
    # parfaitement separe garde une variance minuscule (1e-8), survit au garde-fou, et
    # son poids 1/var ecrase tous les autres - theta_bar s'effondre sur son AUROC et le
    # verdict de H2 bascule. Le garde-fou precedent DEPLACAIT le defaut au lieu de le
    # fermer. On borne la variance par un plancher relatif a la mediane observee.
    plancher = float(np.median(var)) * 1e-3
    n_bornes = int((var < plancher).sum())
    if n_bornes:
        print(f"      {n_bornes} gene(s) a variance sous le plancher, bornee(s)")
    var = np.maximum(var, plancher)
    w = 1.0 / var
    commun = float((w * th).sum() / w.sum())
    Q = float((w * (th - commun) ** 2).sum())
    k = th.size
    I2 = float(max(0.0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0
    sim = rng.normal(commun, np.sqrt(var)[None, :], size=(N_SIM, k))
    Qn = (w[None, :] * (sim - (w[None, :] * sim).sum(axis=1, keepdims=True)
                        / w.sum()) ** 2).sum(axis=1)
    nul = sim.max(axis=1) - sim.min(axis=1)
    etendue = float(th.max() - th.min())
    if not (np.isfinite(commun) and np.isfinite(Q) and np.all(np.isfinite(nul))
            and np.all(np.isfinite(Qn))):
        raise AssertionError(
            f"n>={mini} : valeur non finie dans le test d'heterogeneite "
            f"(commun={commun}, Q={Q}). Refus de publier un I2 ou une p-valeur fabriques.")
    p_q = float((Qn >= Q).mean())
    res["H2"][str(mini)] = {
        "n_genes_evaluables": k,
        "n_genes_variance_nulle_ecartes": len(degeneres),
        "genes_variance_nulle_ecartes": degeneres, "mediane": float(np.median(th)),
        "min": float(th.min()), "max": float(th.max()), "etendue": etendue,
        "etendue_nulle_mediane": float(np.median(nul)),
        "p_etendue": float((nul >= etendue).mean()),
        "Q_cochran": Q, "ddl": k - 1, "I2": I2, "p_Q_monte_carlo": p_q,
        "auroc_commune_ponderee": commun,
        "verdict": "heterogeneite etablie" if p_q < SEUIL_P_Q else "non concluant",
        "par_gene": {g: float(t) for g, t in zip(ev, th)},
    }
    print(f"H2  n>={mini:2d} : {k:3d} genes  mediane {np.median(th):.4f}  "
          f"etendue {etendue:.4f} (nul {np.median(nul):.4f})  I2={I2:.3f}  "
          f"p_Q={p_q:.4f}  -> {res['H2'][str(mini)]['verdict']}")

# H3 et H5 n'ont de sens que si la profondeur principale est evaluable. Sans cette
# garde, une profondeur non evaluable levait KeyError AVANT l'ecriture des resultats :
# tout le scoring etait perdu pour rien.
if not res["H2"].get("20", {}).get("evaluable", True):
    motif = res["H2"]["20"].get("motif", "profondeur principale non evaluable")
    print(f"H3 et H5 : non evaluables ({motif})")
    res["H3"] = {"evaluable": False, "motif": motif}
    res["H5"] = {"evaluable": False, "motif": motif}
else:
    # H3 : le panel du rapport 01 se generalise-t-il ?
    PANEL = ["ATM", "BRCA1", "BRCA2", "MLH1", "MSH2", "TP53"]
    h2p = res["H2"]["20"]["par_gene"]
    retrouves = [g for g in PANEL if g in h2p]
    # np.median([]) rend NaN, et « abs(NaN) <= MARGE » etant FAUX on tombait dans le
    # else, qui AFFIRME que le panel n'etait pas representatif. C'est le defaut
    # historique a l'identique : une comparaison fausse pour NaN qui atterrit dans une
    # branche affirmative, et du mauvais cote.
    if len(retrouves) < 3:
        print(f"H3 : seulement {len(retrouves)} gene(s) du panel retrouve(s), "
              f"aucun verdict rendu")
        res["H3"] = {"evaluable": False, "genes_panel_retrouves": retrouves,
                     "motif": "moins de 3 genes du panel parmi les evaluables"}
        res["H5"] = {"evaluable": False,
                     "motif": "non calculee : H3 non evaluable"}
    else:
        med_panel = float(np.median([h2p[g] for g in retrouves]))
        med_tous = res["H2"]["20"]["mediane"]
        # A10 : h2p exclut les genes a variance nulle, c'est-a-dire les PARFAITEMENT
        # SEPARES (AUROC 1,0). H3 et H5 portent donc sur une distribution tronquee par le
        # haut. Le compteur n'existait que dans H2 ; il est desormais porte ici aussi.
        res["H3"] = {"genes_panel_retrouves": [g for g in PANEL if g in h2p],
                     "n_genes_variance_nulle_ecartes_de_la_table":
                         res["H2"]["20"].get("n_genes_variance_nulle_ecartes", 0),
                     "_troncature": "les genes parfaitement separes (AUROC 1,0) sont "
                                    "absents de la table par gene",
                     "mediane_panel": med_panel, "mediane_tous_evaluables": med_tous,
                     "ecart": med_tous - med_panel, "marge": MARGE,
                     "verdict": ("se generalise" if abs(med_tous - med_panel) <= MARGE
                                 else "le panel n'etait pas representatif")}
        print(f"H3  mediane panel {med_panel:.4f} vs tous {med_tous:.4f}  "
              f"ecart {med_tous - med_panel:+.4f}  -> {res['H3']['verdict'].upper()}")

        # H5 : la prevalence explique-t-elle l'AUROC intra-gene ?
        ev20 = list(h2p)
        prev = np.array([float((label[gene == g] == 1).mean()) for g in ev20])
        aur = np.array([h2p[g] for g in ev20])
        rho = spearman(prev, aur)
        # spearman rend NaN si un denominateur est nul ; toutes les comparaisons a NaN
        # etant fausses, la p-valeur sortait a 0,0000 - maximalement significative, et
        # fabriquee. On refuse de publier ca.
        if not np.isfinite(rho):
            raise AssertionError(
                "H5 : Spearman non fini (variance nulle d'une des deux series). "
                "Refus de publier une p-valeur fabriquee.")
        nul_rho = np.array([spearman(prev, rng.permutation(aur)) for _ in range(N_SIM)])
        res["H5"] = {"n_genes": len(ev20), "spearman": rho,
                     "n_genes_variance_nulle_ecartes_de_la_table":
                         res["H2"]["20"].get("n_genes_variance_nulle_ecartes", 0),
                     "_troncature": "les genes parfaitement separes (AUROC 1,0) sont "
                                    "absents de la table par gene",
                     "p_permutation": float((np.abs(nul_rho) >= abs(rho)).mean()),
                     "seuils": {"suit_la_composition": H5_SUIT, "n_explique_pas": H5_NON},
                     "verdict": ("l'AUROC suit surtout la composition" if rho >= H5_SUIT
                                 else "la prevalence n'explique pas" if rho <= H5_NON
                                 else "partiel")}
        print(f"H5  Spearman prevalence/AUROC = {rho:+.4f}  "
              f"p = {res['H5']['p_permutation']:.4f}  -> {res['H5']['verdict'].upper()}")

(RESULTS / f"evaluation06_{court}.json").write_text(
    json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\nresults/evaluation06_{court}.json")
