"""Valide la voie en masse contre la methode publiee, sur les 13 genes du panel.

QUESTION-07.md section 4. Le critere d'echec a ete fixe et commite AVANT ce calcul
(026f5b5) : les trois AUROC de conservation recalculees depuis le MSA en masse sont
comparees aux valeurs publiees de l'analyse 05, sur exactement les memes variants. Si
les trois ecarts tiennent dans la marge pre-enregistree, la voie en masse est retenue ;
si un seul la depasse, l'extension repart sur REST.

Les trois scores sont calcules par les MEMES formules que l'analyse 05 : JSD de Capra &
Singh sans terme de fenetre contre le fond BLOSUM62 de Robinson & Robinson, entropie de
Shannon en log2, frequence du residu mutant. Seule la SOURCE de l'alignement change,
c'est tout l'objet de la validation.

Difference de methode, declaree en section 3 du pre-enregistrement : l'analyse 05 empile
des alignements par paires ancres sur la proteine humaine ; ici une colonne est lue
directement dans le MSA de l'arbre, restreint aux membres que le TSV declare orthologues
de la proteine humaine. Les paralogues de l'arbre sont ECARTES : sans ce filtrage on ne
mesurerait pas la meme chose du tout.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/02_valide_panel.py
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "scripts"))
from paths07 import DUMPS, PROCESSED, RELEASE, RESULTS  # noqa: E402

A05 = Path(__file__).resolve().parent.parent.parent / "analyse-05-conservation-orthologues"

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}
FOND = np.array([0.0780, 0.0190, 0.0536, 0.0629, 0.0386, 0.0738, 0.0227, 0.0534,
                 0.0586, 0.0936, 0.0234, 0.0416, 0.0492, 0.0391, 0.0512, 0.0722,
                 0.0573, 0.0640, 0.0130, 0.0318])
FOND = FOND / FOND.sum()
SEUIL_PUBLIE = "10"          # la profondeur de colonne des valeurs publiees comparees


def jsd(p, q=FOND):
    m = 0.5 * (p + q)
    def kl(a, b):
        nz = a > 0
        return float((a[nz] * np.log2(a[nz] / b[nz])).sum())
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def entropie(p):
    nz = p > 0
    return float(-(p[nz] * np.log2(p[nz])).sum())


def auroc(scores, labels):
    """AUROC par rangs, egalites traitees par rang moyen. Identique a l'analyse 05."""
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=np.int64)
    n1, n0 = int((y == 1).sum()), int((y == 0).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(s, kind="mergesort")
    sv = s[o]
    rangs = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        rangs[o[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return float((rangs[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


# ---------------------------------------------------------------- 1. cibles du panel
prov = json.loads((A05 / "results" / "provenance05.json").read_text(encoding="utf-8"))
panel = prov["genes"]
prot_de_gene, gene_de_prot = {}, {}
for g, v in panel.items():
    for p in v["proteines_source"]:
        prot_de_gene.setdefault(g, set()).add(p)
        gene_de_prot[p] = g
print(f"panel : {len(panel)} genes, {len(gene_de_prot)} proteines source")

# ------------------------------------------------- 2. relation d'orthologie, par le TSV
cache_ortho = PROCESSED / "orthologues_panel.json.gz"
if cache_ortho.exists():
    ortho = {g: set(v) for g, v in json.loads(
        gzip.open(cache_ortho, "rt", encoding="utf-8").read()).items()}
    print(f"orthologues du panel : relus du cache ({cache_ortho.name})")
else:
    tsv = DUMPS / f"Compara.{RELEASE}.protein_default.homologies.tsv.gz"
    marque = DUMPS / f"{tsv.name}.valide"
    if not marque.exists():
        sys.exit(f"ARRET : {tsv.name} sans marque de validation. Lancer d'abord "
                 f"01_telecharge_dumps.py. On ne lit pas un dump non verifie.")
    print(f"lecture de {tsv.name} ({tsv.stat().st_size / 2**30:.2f} Gio) ...", flush=True)
    ortho = {g: set() for g in panel}
    n = 0
    with gzip.open(tsv, "rt", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(head)}
        ia, ib = ix["protein_stable_id"], ix["homology_protein_stable_id"]
        it = ix["homology_type"]
        for ligne in fh:
            n += 1
            if n % 20_000_000 == 0:
                print(f"    {n / 1e6:.0f} M lignes", flush=True)
            f = ligne.split("\t")
            if len(f) <= it or "ortholog" not in f[it]:
                continue
            a, b = f[ia], f[ib]
            if a in gene_de_prot:
                ortho[gene_de_prot[a]].add(b)
            elif b in gene_de_prot:
                ortho[gene_de_prot[b]].add(a)
    print(f"  {n} lignes lues")
    with gzip.open(cache_ortho, "wt", encoding="utf-8") as fh:
        json.dump({g: sorted(v) for g, v in ortho.items()}, fh)
for g in sorted(ortho):
    print(f"  {g:8s} {len(ortho[g]):4d} orthologues")

# --------------------------------------------------------- 3. MSA, lu dans le dump EMF
emf = DUMPS / f"Compara.{RELEASE}.protein_default.aln.emf.gz"
if not (DUMPS / f"{emf.name}.valide").exists():
    sys.exit(f"ARRET : {emf.name} sans marque de validation. Lancer d'abord "
             f"01_telecharge_dumps.py.")

cibles = set(gene_de_prot)
colonnes = {}
print(f"\nlecture de {emf.name} ({emf.stat().st_size / 2**30:.2f} Gio) ...", flush=True)


def traite_bloc(seqs, data):
    """seqs : lignes SEQ decoupees. data : lignes de la section DATA.

    LE FORMAT EMF EST ECRIT COLONNE PAR COLONNE, pas sequence par sequence. Chaque ligne
    de DATA est UNE colonne d'alignement, avec un caractere par ligne SEQ, dans l'ordre
    des SEQ. Ma premiere version lisait ces lignes comme des sequences alignees : elle
    n'a trouve aucun bloc exploitable et le garde-fou a arrete la chaine. Verifie sur
    TP53 : sa colonne (indice 517 sur 663) reconstruit bien 393 aa commencant par
    MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLML, soit exactement la sequence et la
    longueur publiees par l'analyse 05.
    """
    prots = [s[2] for s in seqs]
    touche = [q for q in prots if q in cibles]
    if not touche:
        return
    n = len(seqs)
    cols = [l for l in data if len(l) == n]
    # Une ligne de DATA qui n'a pas exactement un caractere par SEQ signifie que ma
    # lecture du format est fausse, pas qu'il faut la sauter. Seul le terminateur « // »
    # est tolere. Le garde-fou echoue quand il ne peut pas verifier.
    anormales = [len(l) for l in data if len(l) != n and l != "//"]
    if anormales:
        sys.exit(f"ARRET : {len(anormales)} ligne(s) de DATA n'ont pas {n} caracteres "
                 f"(une par SEQ), par exemple {sorted(set(anormales))[:5]}. La lecture "
                 f"du format EMF est fausse ; refus de construire des colonnes dessus.")

    for q in touche:
        g = gene_de_prot[q]
        j = prots.index(q)
        garde = ortho[g]
        idx = [i for i, r in enumerate(prots) if r in garde]
        if not idx:
            sys.exit(f"ARRET sur {g} : aucun membre de l'arbre n'est declare orthologue "
                     f"par le TSV, alors qu'il en compte {len(garde)}. Appariement des "
                     f"identifiants a verifier.")
        # une position humaine = une colonne ou la ligne humaine n'est pas un gap
        humaines = [c for c in cols if c[j] != "-"]
        L = len(humaines)
        comptes = np.zeros((L, 20), dtype=np.int32)
        prof = np.zeros(L, dtype=np.int32)
        for i, c in enumerate(humaines):
            for k in idx:
                t = IDX.get(c[k])
                if t is not None:
                    comptes[i, t] += 1
                    prof[i] += 1
            # le residu humain lui-meme, compte une fois, comme en analyse 05
            t = IDX.get(c[j])
            if t is not None:
                comptes[i, t] += 1
                prof[i] += 1
        colonnes[g] = {"comptes": comptes, "profondeur": prof,
                       "sequence": "".join(c[j] for c in humaines),
                       "n_membres_arbre": len(prots),
                       "n_orthologues_retenus": len(idx),
                       "n_colonnes_msa": len(cols)}
        print(f"  {g:8s} arbre de {len(prots):5d} membres, {len(idx):4d} orthologues "
              f"retenus, {len(cols):5d} colonnes MSA -> {L:5d} positions humaines, "
              f"profondeur mediane {int(np.median(prof)):4d}", flush=True)


seqs, data, dans_data = [], [], False
with gzip.open(emf, "rt", encoding="utf-8") as fh:
    for ligne in fh:
        ligne = ligne.rstrip("\n")
        if ligne.startswith("SEQ "):
            if dans_data:                       # un nouveau bloc commence
                traite_bloc(seqs, data)
                seqs, data, dans_data = [], [], False
            seqs.append(ligne.split())
        elif ligne == "DATA":
            dans_data = True
        elif dans_data and ligne:
            data.append(ligne)
if dans_data:
    traite_bloc(seqs, data)

print(f"\ngenes avec colonnes : {len(colonnes)} sur {len(panel)}")
absents = sorted(set(panel) - set(colonnes))
if absents:
    print(f"  sans arbre trouve dans le dump : {', '.join(absents)}")

# ------------------------------------------- 4. memes variants que les valeurs publiees
cons05 = json.loads(gzip.open(
    A05.parent / "data" / "analyse05" / "processed" / "conservation.json.gz",
    "rt", encoding="utf-8").read())[SEUIL_PUBLIE]
print(f"\nvariants publies au seuil {SEUIL_PUBLIE} : {len(cons05)}")

lignes, manquants = [], {}
for x in cons05:
    g, pos = x["gene"], int(x["pos"])
    col = colonnes.get(g)
    if col is None:
        manquants[g] = manquants.get(g, 0) + 1
        continue
    i = pos - 1
    if i >= len(col["profondeur"]) or col["sequence"][i] != x["wt"]:
        manquants[f"{g}:residu"] = manquants.get(f"{g}:residu", 0) + 1
        continue
    if col["profondeur"][i] < int(SEUIL_PUBLIE):
        manquants[f"{g}:profondeur"] = manquants.get(f"{g}:profondeur", 0) + 1
        continue
    c = col["comptes"][i].astype(np.float64)
    p = c / c.sum()
    fm = c[IDX[x["mut"]]] / c.sum() if x["mut"] in IDX else 0.0
    lignes.append({"gene": g, "pos": pos, "wt": x["wt"], "mut": x["mut"],
                   "label": x["label"], "profondeur_colonne": int(col["profondeur"][i]),
                   "cons_jsd": jsd(p),
                   "cons_entropie": -entropie(p), "cons_freq_mutant": -float(fm)})

print(f"variants recalcules : {len(lignes)}")
if manquants:
    print("non recalcules :")
    for k, v in sorted(manquants.items()):
        print(f"  {k} : {v}")

if not lignes:
    sys.exit("ARRET : aucun variant recalcule. La comparaison serait vide, et un "
             "garde-fou qui ne peut pas verifier doit echouer, pas passer.")

# Le critere d'echec de la section 4 compare l'AUROC recalculee ici a l'AUROC PUBLIEE sur
# les variants de l'analyse 05. Cette comparaison n'a de sens que si les deux portent sur
# le MEME ensemble. Les trois `continue` ci-dessus ecartent des variants sans que rien
# n'echoue : la seule sortie etait « aucun variant recalcule », c'est-a-dire zero. Une
# execution qui n'en aurait retenu que les trois quarts aurait donc compare deux
# populations differentes et rendu le verdict `voie_en_masse_retenue` sans alerte, le
# comptage des manquants etant imprime et persiste mais jamais confronte.
#
# QUESTION-07.md l. 143-144 l'interdit en toutes lettres : « Tout garde-fou doit echouer
# quand il ne peut pas verifier, jamais passer. Un `if` qui saute une comparaison est une
# erreur, pas un succes. » Le reste du depot tient cette regle (03_conservation_genome.py,
# 10_accord_voies07.py, 14_convergence_voies07.py arretent tous sur l'egalite exacte) ;
# ce script etait le seul a ne pas la tenir, et c'est celui dont depend le choix entre la
# voie en masse et le repli REST.
if len(lignes) != len(cons05):
    sys.exit(
        f"ARRET : {len(cons05) - len(lignes)} variant(s) sur {len(cons05)} n'ont pas pu "
        f"etre recalcules, detail ci-dessus. L'AUROC recalculee porterait sur "
        f"{len(lignes)} variants et l'AUROC publiee sur {len(cons05)} : comparer les deux "
        f"reviendrait a mesurer un ecart entre deux populations et a l'attribuer a la "
        f"voie de calcul. Un garde-fou qui ne peut pas verifier doit echouer, pas passer.")

# Les scores de la voie en masse, VARIANT PAR VARIANT, ecrits sur disque. Sans eux, seule
# l'AUROC agregee des deux voies etait comparable, et le tableau 2 du rapport declarait
# lui-meme cette limite : « deux instruments peuvent classer les variants differemment et
# rendre la meme AUROC ». Les scores de la voie REST sont deja sur disque
# (data/analyse05/processed/conservation.json.gz) ; ceux-ci manquaient pour que l'accord
# variant par variant soit calculable. Aucun nombre publie ne depend de cette ecriture.
with gzip.open(PROCESSED / "conservation_panel_en_masse.json.gz",
               "wt", encoding="utf-8") as fh:
    json.dump({SEUIL_PUBLIE: lignes}, fh)
print(f"scores par variant de la voie en masse : "
      f"{PROCESSED / 'conservation_panel_en_masse.json.gz'} ({len(lignes)} variants)")

# ------------------------------------------------------------- 5. le critere d'echec
c05 = json.loads((A05 / "results" / "comparaison05.json").read_text(encoding="utf-8"))
publie = c05["seuils"][SEUIL_PUBLIE]["auroc"]
MARGE = c05["marge_equivalence"]
y = [x["label"] for x in lignes]

res, depasse = {}, []
print(f"\n{'score':20s} {'publie':>12s} {'en masse':>12s} {'ecart':>11s}  verdict")
for nom in ("cons_entropie", "cons_jsd", "cons_freq_mutant"):
    a = auroc([x[nom] for x in lignes], y)
    e = abs(a - publie[nom])
    ok = e <= MARGE
    if not ok:
        depasse.append(nom)
    res[nom] = {"auroc_publiee": publie[nom], "auroc_en_masse": a, "ecart_absolu": e,
                "dans_la_marge": bool(ok)}
    print(f"{nom:20s} {publie[nom]:12.6f} {a:12.6f} {e:11.6f}  "
          f"{'dans la marge' if ok else 'DEPASSE'}")

verdict = "voie_en_masse_retenue" if not depasse else "repli_sur_rest"
sortie = {
    "critere": "les trois ecarts absolus <= marge pre-enregistree",
    "marge": MARGE, "seuil_profondeur_colonne": int(SEUIL_PUBLIE),
    "n_variants_publies": len(cons05), "n_variants_recalcules": len(lignes),
    "non_recalcules": manquants,
    "n_genes_panel": len(panel), "n_genes_avec_colonnes": len(colonnes),
    "arbres": {g: {k: v for k, v in c.items() if k.startswith("n_")}
               for g, c in colonnes.items()},
    "scores": res, "scores_hors_marge": depasse, "verdict": verdict,
}
(RESULTS / "validation_panel07.json").write_text(
    json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"\nverdict : {verdict}")
if depasse:
    print(f"  {len(depasse)} score(s) hors marge : {', '.join(depasse)}")
    print("  La voie en masse n'est pas equivalente a la methode publiee. "
          "L'extension repart sur REST, conformement au pre-enregistrement.")
else:
    print("  Les trois ecarts tiennent dans la marge. L'extension utilise la voie "
          "en masse, et publie ces ecarts comme preuve de recoupement.")
print(f"\n{RESULTS / 'validation_panel07.json'}")
