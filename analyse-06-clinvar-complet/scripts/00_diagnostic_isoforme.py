"""Le choix d'isoforme est-il faux ? Mesure, par gene, la discordance du residu sauvage.

MOTIF. Le compteur `residu_sauvage_discordant` de `01_dataset06.py` vaut 0 sur les 62 620
variants — mais c'est **tautologique** : le recensement de l'analyse 03 avait deja filtre
sur ce meme proteome (`01_census03.py:142`), donc 06 reteste une condition garantie vraie.
Le vrai chiffre est en amont, et c'est CE SCRIPT qui le produit : il est dans
`results/diagnostic_isoforme.json`, nulle part ailleurs. Aucun chiffre n'est repete ici,
parce qu'une docstring ne se rejoue pas : la premiere version de ce fichier annoncait
« 160 116 sur 2 575 714, soit 6,2 % », trois valeurs fausses, dans le fichier meme cense
fournir les bonnes.

CE QUE CE SCRIPT TRANCHE. ClinVar exprime ses changements proteiques sur un transcrit
RefSeq precis ; le depot a retenu l'isoforme SwissProt canonique. Deux mondes possibles :

  * discordance **diffuse** (un peu partout) : erreurs ponctuelles de ClinVar ou variantes
    d'annotation, perte de puissance sans biais ;
  * discordance **concentree** sur certains genes : pour ces genes l'isoforme retenue n'est
    pas celle que la clinique utilise, et leurs variants sont perdus ou, pire, **decales**.

Le script separe les deux en comptant concordants et discordants **par gene**, et verifie
si la perte est **biaisee par la classe** (P contre B) — car une perte independante de la
pathogenicite coute de la puissance, tandis qu'une perte correlee fausse l'AUROC.

Il ne modifie rien et ne depend d'aucun resultat : il relit ClinVar et le proteome.
"""
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths06 import PROTEOME, RESULTS  # noqa: E402

RACINE01 = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(RACINE01 / "analyse-03-pm5-contre-frequence" / "scripts"))
from paths03 import CLINVAR  # noqa: E402

MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")
AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}
STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, single submitter": 1,
}
P = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
B = {"benign", "likely benign", "benign/likely benign"}


def main():
    with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
        seqs = json.load(fh)
    print(f"proteome : {len(seqs):,} genes")

    conc = Counter()          # par gene : residu sauvage concordant
    disc = Counter()          # par gene : discordant
    hors = Counter()          # par gene : position hors sequence
    # biais de classe : (concordant?, classe) -> n
    par_classe = defaultdict(Counter)
    decalages = Counter()     # decalage apparent, pour les discordants
    dec_par_gene = defaultdict(Counter)

    print("lecture de ClinVar...")
    with gzip.open(CLINVAR, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        for no, ligne in enumerate(fh, 2):
            if no % 2_000_000 == 0:
                print(f"  {no:,} lignes...", end="\r", flush=True)
            f = ligne.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            if f[idx["Assembly"]] != "GRCh38":
                continue
            if f[idx["Type"]] != "single nucleotide variant":
                continue
            m = MISSENSE_RE.search(f[idx["Name"]])
            if not m:
                continue
            wt3, pos_s, mut3 = m.groups()
            if wt3 not in AA3_TO_1 or mut3 not in AA3_TO_1:
                continue
            wt, mut = AA3_TO_1[wt3], AA3_TO_1[mut3]
            if wt == mut:
                continue
            if STARS.get(f[idx["ReviewStatus"]].strip()) is None:
                continue
            gene = f[idx["GeneSymbol"]]
            seq = seqs.get(gene)
            if seq is None:
                continue
            pos = int(pos_s)
            tete = f[idx["ClinicalSignificance"]].strip().split(";")[0].strip().lower()
            cl = "P" if tete in P else ("B" if tete in B else "VUS_autre")
            if pos < 1 or pos > len(seq):
                hors[gene] += 1
                par_classe["hors"][cl] += 1
                continue
            if seq[pos - 1] != wt:
                disc[gene] += 1
                par_classe["discordant"][cl] += 1
                # Un mauvais transcrit donne souvent un DECALAGE CONSTANT (extension ou
                # troncature N-terminale). On cherche le PLUS PETIT |d| qui ferait
                # correspondre le residu. ATTENTION : parcourir range(-60, 61) et
                # retenir le premier match biaise vers les d les plus negatifs et
                # produit un « top » qui n'est que la borne de recherche.
                trouve = None
                for ad in range(1, 61):
                    for d in (-ad, ad):
                        q = pos - 1 + d
                        if 0 <= q < len(seq) and seq[q] == wt:
                            trouve = d
                            break
                    if trouve is not None:
                        break
                if trouve is None:
                    decalages["aucun_dans_60"] += 1
                else:
                    decalages[trouve] += 1
                    dec_par_gene[gene][trouve] += 1
            else:
                conc[gene] += 1
                par_classe["concordant"][cl] += 1
    print()

    genes = sorted(set(conc) | set(disc))
    tot_c, tot_d = sum(conc.values()), sum(disc.values())
    print(f"faux-sens mappables : {tot_c + tot_d:,}  "
          f"concordants {tot_c:,}  discordants {tot_d:,} "
          f"({100 * tot_d / max(tot_c + tot_d, 1):.2f} %)")

    # --- concentre ou diffus ? ---
    # un gene « casse » = isoforme vraisemblablement fausse : forte proportion discordante
    seuils = {}
    for s in (0.5, 0.8, 0.95):
        casses = [g for g in genes if (conc[g] + disc[g]) >= 10
                  and disc[g] / (conc[g] + disc[g]) >= s]
        perdus = sum(disc[g] for g in casses)
        seuils[str(s)] = {
            "n_genes": len(casses),
            "variants_discordants_portes": perdus,
            "part_de_toute_la_discordance": perdus / max(tot_d, 1),
        }
        print(f"  genes a >={s:.0%} de discordance (n>=10) : {len(casses):5d} genes, "
              f"{perdus:7,} variants, soit {100 * perdus / max(tot_d, 1):5.1f} % de "
              f"toute la discordance")

    propres = [g for g in genes if (conc[g] + disc[g]) >= 10 and disc[g] == 0]
    print(f"  genes totalement concordants (n>=10)        : {len(propres):5d}")

    # --- exposition au mauvais scoring SILENCIEUX ---
    # Un variant discordant est ECARTE : il n'est jamais score, donc jamais faux.
    # Le vrai danger est ailleurs : dans un gene dont l'isoforme est fausse, un variant
    # dont le residu sauvage correspond PAR HASARD a la mauvaise position (environ 1
    # chance sur 20) est RETENU et score a la mauvaise position, sans rien signaler.
    casses = [g for g in genes if (conc[g] + disc[g]) >= 10
              and disc[g] / (conc[g] + disc[g]) >= 0.5]
    exposes = sum(conc[g] for g in casses)
    print(f"\nexposition au mauvais scoring silencieux :")
    print(f"  variants RETENUS vivant dans un gene a >=50 % de discordance : "
          f"{exposes:,} ({100 * exposes / max(tot_c, 1):.2f} % des retenus)")

    # decalage constant par gene : un gene dont la discordance s'explique par UN seul
    # decalage est remappable ; un gene sans decalage dominant est du bruit
    constants = 0
    for g in casses:
        c = dec_par_gene.get(g)
        if c and c.most_common(1)[0][1] >= 0.8 * max(disc[g], 1):
            constants += 1
    print(f"  genes casses dont >=80 % de la discordance s'explique par UN decalage "
          f"constant : {constants}/{len(casses)}")

    # --- biais de classe ---
    print("\nbiais de classe :")
    for etat in ("concordant", "discordant"):
        c = par_classe[etat]
        n = sum(c.values())
        pb = c["P"] + c["B"]
        print(f"  {etat:12s} n={n:>9,}  P={c['P']:>8,} B={c['B']:>8,} "
              f"VUS={c['VUS_autre']:>8,}  prevalence P/(P+B) = "
              f"{c['P'] / max(pb, 1):.4f}")

    print("\ndecalage apparent des discordants (top 8) :")
    for d, n in decalages.most_common(8):
        print(f"  {str(d):>14s} : {n:>8,}")

    res = {
        "_motif": "le compteur de 01_dataset06.py est tautologique ; voici le vrai chiffre",
        "n_faux_sens_mappables": tot_c + tot_d,
        "n_concordants": tot_c,
        "n_discordants": tot_d,
        "part_discordante": tot_d / max(tot_c + tot_d, 1),
        "n_genes": len(genes),
        "n_genes_totalement_concordants_n10": len(propres),
        "concentration": seuils,
        "par_classe": {k: dict(v) for k, v in par_classe.items()},
        "prevalence_P_parmi_PB": {
            k: (v["P"] / max(v["P"] + v["B"], 1)) for k, v in par_classe.items()},
        "decalages_apparents": {str(k): v for k, v in decalages.most_common(20)},
        "exposition_scoring_silencieux": {
            "_quoi": "variants retenus vivant dans un gene a >=50 % de discordance : "
                     "leur residu sauvage peut correspondre par hasard a la mauvaise "
                     "position, ils seraient scores faux sans rien signaler",
            "n_variants_retenus_exposes": exposes,
            "part_des_retenus": exposes / max(tot_c, 1),
            "n_genes_casses": len(casses),
            "n_genes_casses_a_decalage_constant": constants,
        },
        # liste COMPLETE : un plafond ici ferait sous-estimer l'impact en aval
        "genes_casses_80pct": sorted(
            [g for g in genes if (conc[g] + disc[g]) >= 10
             and disc[g] / (conc[g] + disc[g]) >= 0.8]),
        "genes_casses_50pct": sorted(casses),
    }
    (RESULTS / "diagnostic_isoforme.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\necrit : {RESULTS / 'diagnostic_isoforme.json'}")


if __name__ == "__main__":
    main()
