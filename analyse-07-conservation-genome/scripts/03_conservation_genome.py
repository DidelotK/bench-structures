"""Etend les trois scores de conservation aux 6 877 genes du perimetre de l'analyse 06.

La voie en masse a passe la validation sur le panel (validation_panel07.json, verdict
voie_en_masse_retenue, trois ecarts de 0,00066 a 0,0016 contre une marge de 0,017962).
Ce script l'applique au perimetre complet.

Memes formules que l'analyse 05 : JSD de Capra & Singh sans terme de fenetre contre le
fond BLOSUM62 de Robinson & Robinson, entropie de Shannon en log2, frequence du residu
mutant. Memes regles d'exclusion, et chaque exclusion est COMPTEE :
  - gene sans arbre proteique dans le dump ;
  - gene dont la sequence reconstruite differe de celle du proteome qui a servi au
    scoring ESM-2 (c'est la panne silencieuse attrapee sur KRAS en analyse 05 : des
    colonnes qui ne correspondent pas aux positions ClinVar) ;
  - gene a moins de MIN_ORTHOLOGUES orthologues ;
  - position dont la profondeur de colonne est sous le seuil.

Trois passes, pour tenir en memoire : garder les colonnes des 6 877 genes couterait une
dizaine de Gio.
  A. EMF, pour associer symbole de gene -> proteine humaine de l'arbre ;
  B. TSV, pour la relation d'orthologie de ces proteines ;
  C. EMF, pour construire les colonnes gene par gene et scorer aussitot, sans les garder.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/03_conservation_genome.py
"""
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import DUMPS, PROCESSED, RELEASE, RESULTS  # noqa: E402

DEPOT = Path(__file__).resolve().parent.parent.parent
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}
FOND = np.array([0.0780, 0.0190, 0.0536, 0.0629, 0.0386, 0.0738, 0.0227, 0.0534,
                 0.0586, 0.0936, 0.0234, 0.0416, 0.0492, 0.0391, 0.0512, 0.0722,
                 0.0573, 0.0640, 0.0130, 0.0318])
FOND = FOND / FOND.sum()
MIN_ORTHOLOGUES = 50          # identique a l'analyse 05
SEUILS_COLONNE = (10, 20, 40)  # identiques a l'analyse 05


def jsd(p, q=FOND):
    m = 0.5 * (p + q)
    def kl(a, b):
        nz = a > 0
        return float((a[nz] * np.log2(a[nz] / b[nz])).sum())
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def entropie(p):
    nz = p > 0
    return float(-(p[nz] * np.log2(p[nz])).sum())


def exige_valide(nom):
    if not (DUMPS / f"{nom}.valide").exists():
        sys.exit(f"ARRET : {nom} sans marque de validation. Lancer d'abord "
                 f"01_telecharge_dumps.py ; on ne lit pas un dump non verifie.")
    return DUMPS / nom


EMF = exige_valide(f"Compara.{RELEASE}.protein_default.aln.emf.gz")
TSV = exige_valide(f"Compara.{RELEASE}.protein_default.homologies.tsv.gz")

# --------------------------------------------------------------- le perimetre a couvrir
d = np.load(DEPOT / "data" / "analyse06" / "processed" / "dataset06.npz", allow_pickle=True)
v_gene, v_pos = d["gene"], d["pos"]
v_wt, v_mut, v_label = d["wt"], d["mut"], d["label"]
genes_cibles = set(d["genes"].tolist())
print(f"perimetre analyse 06 : {len(genes_cibles)} genes, {len(v_gene)} variants")

seqs_prot = json.load(gzip.open(
    DEPOT / "data" / "analyse02" / "proteome" / "sequences.json.gz", "rt", encoding="utf-8"))
def sequence_proteome(g):
    x = seqs_prot.get(g)
    return x["sequence"] if isinstance(x, dict) else x

par_gene = defaultdict(list)
for i in range(len(v_gene)):
    par_gene[str(v_gene[i])].append(i)

# ------------------------------------------- A. symbole de gene -> proteine humaine
cache_a = PROCESSED / "proteine_humaine_par_gene.json.gz"
if cache_a.exists():
    prot_de_gene = json.loads(gzip.open(cache_a, "rt", encoding="utf-8").read())
    print(f"passe A : relue du cache ({len(prot_de_gene)} genes)")
else:
    print(f"passe A : lecture de {EMF.name} pour les proteines humaines ...", flush=True)
    prot_de_gene = {}
    doublons = defaultdict(set)
    with gzip.open(EMF, "rt", encoding="utf-8") as fh:
        for ligne in fh:
            if not ligne.startswith("SEQ homo_sapiens "):
                continue
            f = ligne.split()
            if len(f) >= 9 and f[8] in genes_cibles:
                doublons[f[8]].add(f[2])
    for g, s in doublons.items():
        # Plusieurs proteines humaines pour un meme symbole : on ne devine pas laquelle
        # correspond au proteome, la passe C le verifiera sur la sequence.
        prot_de_gene[g] = sorted(s)
    with gzip.open(cache_a, "wt", encoding="utf-8") as fh:
        json.dump(prot_de_gene, fh)
    print(f"  {len(prot_de_gene)} genes du perimetre trouves dans le dump")

toutes_prot = {p for v in prot_de_gene.values() for p in v}
gene_de_prot = {p: g for g, v in prot_de_gene.items() for p in v}
print(f"  {len(toutes_prot)} proteines humaines ciblees")

# -------------------------------------------------- B. relation d'orthologie, par le TSV
cache_b = PROCESSED / "orthologues_genome.json.gz"
if cache_b.exists():
    ortho = {g: set(v) for g, v in json.loads(
        gzip.open(cache_b, "rt", encoding="utf-8").read()).items()}
    print(f"passe B : relue du cache ({len(ortho)} genes)")
else:
    print(f"passe B : lecture de {TSV.name} "
          f"({TSV.stat().st_size / 2**30:.2f} Gio) ...", flush=True)
    ortho = defaultdict(set)
    n = 0
    with gzip.open(TSV, "rt", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(head)}
        ia, ib, it = (ix["protein_stable_id"], ix["homology_protein_stable_id"],
                      ix["homology_type"])
        for ligne in fh:
            n += 1
            if n % 50_000_000 == 0:
                print(f"    {n / 1e6:.0f} M lignes", flush=True)
            f = ligne.split("\t")
            if len(f) <= it or "ortholog" not in f[it]:
                continue
            a, b = f[ia], f[ib]
            if a in gene_de_prot:
                ortho[gene_de_prot[a]].add(b)
            elif b in gene_de_prot:
                ortho[gene_de_prot[b]].add(a)
    print(f"  {n} lignes lues, {len(ortho)} genes avec au moins un orthologue")
    with gzip.open(cache_b, "wt", encoding="utf-8") as fh:
        json.dump({g: sorted(v) for g, v in ortho.items()}, fh)
    ortho = {g: set(v) for g, v in ortho.items()}

# --------------------------------- C. colonnes et scores, gene par gene, sans les garder
exclus = {}
rejets_variant = defaultdict(int)   # variants ecartes DANS un gene score, comptes
sorties = {s: [] for s in SEUILS_COLONNE}
faits = set()
stats_gene = {}


def traite_bloc(seqs, data):
    prots = [x[2] for x in seqs]
    touche = sorted({p for p in prots if p in toutes_prot})
    if not touche:
        return
    n = len(seqs)
    cols = [l for l in data if len(l) == n]
    anormales = [len(l) for l in data if len(l) != n and l != "//"]
    if anormales:
        sys.exit(f"ARRET : {len(anormales)} ligne(s) de DATA n'ont pas {n} caracteres "
                 f"(une par SEQ), par exemple {sorted(set(anormales))[:5]}. La lecture "
                 f"du format EMF est fausse ; refus de construire des colonnes dessus.")

    for p in touche:
        g = gene_de_prot[p]
        if g in faits:
            continue
        j = prots.index(p)
        humaines = [c for c in cols if c[j] != "-"]
        seq = "".join(c[j] for c in humaines)
        ref = sequence_proteome(g)
        if ref is None:
            exclus[g] = "sequence du proteome absente"
            continue
        if seq != ref:
            # Panne silencieuse attrapee sur KRAS en analyse 05 : si la sequence Ensembl
            # differe du proteome, les colonnes ne correspondent pas aux positions
            # ClinVar et tous les scores du gene seraient faux sans rien signaler.
            exclus[g] = f"sequence Ensembl != proteome ({len(seq)} vs {len(ref)} aa)"
            continue
        garde = ortho.get(g, set())
        idx = [i for i, r in enumerate(prots) if r in garde]
        if len(idx) < MIN_ORTHOLOGUES:
            exclus[g] = f"{len(idx)} orthologues < {MIN_ORTHOLOGUES}"
            continue

        L = len(humaines)
        comptes = np.zeros((L, 20), dtype=np.int32)
        prof = np.zeros(L, dtype=np.int32)
        for i, c in enumerate(humaines):
            for k in idx:
                t = IDX.get(c[k])
                if t is not None:
                    comptes[i, t] += 1
                    prof[i] += 1
            t = IDX.get(c[j])
            if t is not None:
                comptes[i, t] += 1
                prof[i] += 1

        faits.add(g)
        stats_gene[g] = {"n_membres_arbre": len(prots), "n_orthologues_retenus": len(idx),
                         "n_positions": L, "profondeur_mediane": int(np.median(prof))}
        for i_v in par_gene.get(g, ()):
            pos = int(v_pos[i_v]) - 1
            if pos < 0 or pos >= L:
                # Rejets COMPTES, pas silencieux : la regle « exclu et compte, jamais
                # impute » (QUESTION-07 section 6) vaut aussi pour les variants, et
                # ces deux `continue` n'incrementaient rien. Une relecture adverse a
                # releve que le bilan du rapport ne bouclait qu'au niveau du gene.
                rejets_variant["position hors sequence"] += 1
                continue
            c = comptes[pos].astype(np.float64)
            tot = c.sum()
            if tot == 0:
                rejets_variant["colonne vide"] += 1
                continue
            pp = c / tot
            mut = AA[int(v_mut[i_v])]
            fm = c[IDX[mut]] / tot if mut in IDX else 0.0
            # i_variant : l'indice du variant dans dataset06.npz. SANS LUI, deux
            # variants de la meme position sont indiscernables dans ce fichier, et
            # 04_evaluate07.py - qui les reappariait par la clef « gene:pos » - donnait
            # a tous le meme residu mutant. Defaut trouve par une relecture adverse :
            # 5 741 variants sur 58 160 recevaient un log-odds qui n'etait pas le leur.
            ligne = {"gene": g, "pos": int(v_pos[i_v]), "label": int(v_label[i_v]),
                     "i_variant": int(i_v),
                     "iwt": int(v_wt[i_v]), "imut": int(v_mut[i_v]),
                     "profondeur_colonne": int(prof[pos]),
                     "cons_jsd": jsd(pp), "cons_entropie": -entropie(pp),
                     "cons_freq_mutant": -float(fm)}
            for s in SEUILS_COLONNE:
                if prof[pos] >= s:
                    sorties[s].append(ligne)
        if len(faits) % 500 == 0:
            print(f"    {len(faits)} genes scores, {len(exclus)} exclus", flush=True)


print(f"passe C : lecture de {EMF.name} pour les colonnes ...", flush=True)
seqs, data, dans_data = [], [], False
with gzip.open(EMF, "rt", encoding="utf-8") as fh:
    for ligne in fh:
        ligne = ligne.rstrip("\n")
        if ligne.startswith("SEQ "):
            if dans_data:
                traite_bloc(seqs, data)
                seqs, data, dans_data = [], [], False
            seqs.append(ligne.split())
        elif ligne == "DATA":
            dans_data = True
        elif dans_data and ligne:
            data.append(ligne)
if dans_data:
    traite_bloc(seqs, data)

sans_arbre = sorted(genes_cibles - faits - set(exclus))
for g in sans_arbre:
    exclus[g] = "aucun arbre proteique dans le dump"

print(f"\ngenes scores : {len(faits)} sur {len(genes_cibles)}")
print(f"genes exclus : {len(exclus)}")
motifs = defaultdict(int)
for r in exclus.values():
    motifs[r.split(" (")[0].split(" <")[0] if "orthologues" not in r else
           f"< {MIN_ORTHOLOGUES} orthologues"] += 1
for m, k in sorted(motifs.items(), key=lambda x: -x[1]):
    print(f"  {m} : {k}")
for s in SEUILS_COLONNE:
    n_g = len({x['gene'] for x in sorties[s]})
    print(f"seuil de colonne {s:2d} : {len(sorties[s]):6d} variants, {n_g} genes")

with gzip.open(PROCESSED / "conservation_genome.json.gz", "wt", encoding="utf-8") as fh:
    json.dump({str(k): v for k, v in sorties.items()}, fh)

(RESULTS / "construction_conservation07.json").write_text(json.dumps({
    "source": f"dumps Compara release {RELEASE}, voie en masse validee sur le panel",
    "validation_panel": "results/validation_panel07.json",
    "n_genes_perimetre": len(genes_cibles),
    "n_genes_scores": len(faits),
    "n_genes_exclus": len(exclus),
    "motifs_exclusion": dict(motifs),
    "genes_exclus": exclus,
    "min_orthologues": MIN_ORTHOLOGUES,
    "seuils_profondeur_colonne": list(SEUILS_COLONNE),
    "n_variants_par_seuil": {str(k): len(v) for k, v in sorties.items()},
    # Bilan au niveau VARIANT, pour que la chaine perimetre -> evalue boucle, et pas
    # seulement le bilan par gene.
    "n_variants_perimetre": int(len(v_gene)),
    "n_variants_sur_genes_exclus": int(sum(
        len(par_gene.get(g, ())) for g in exclus)),
    "rejets_variant_dans_genes_scores": dict(rejets_variant),
    "n_genes_par_seuil": {str(k): len({x["gene"] for x in v}) for k, v in sorties.items()},
    "stats_par_gene": stats_gene,
    "fond": "BLOSUM62 (Robinson & Robinson), constante publiee",
    "jsd": "Capra & Singh 2007, sans le terme de fenetre",
}, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\n{RESULTS / 'construction_conservation07.json'}")
