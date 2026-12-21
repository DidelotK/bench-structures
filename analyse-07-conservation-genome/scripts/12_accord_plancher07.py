"""L'accord des deux voies d'alignement la ou la voie en masse est la plus faible.

Pre-enregistre en section 11 de QUESTION-07.md, commitee AVANT le premier appel REST de
cette mesure (`ff8a3ac`). Aucune regle de decision : les chiffres sont descriptifs.

POURQUOI. L'accord mesure sur le panel (`accord_voies07.json`) a montre que sur 12 des
13 genes evaluables les deux voies rendent exactement le meme score a partir de la meme
colonne. La validation de la section 4 compare donc deux instruments la ou ils effectuent
le meme calcul. Le panel a de 138 a 255 orthologues retenus ; le perimetre etendu descend
au plancher de 50. Ce script va voir la.

LES DEUX GROUPES, pris selon la regle de rang de la section 11 — un rang, pas une bande,
pour qu'aucune frontiere ne bouge apres coup :
  - **plancher** : les 60 genes au plus petit nombre d'orthologues retenus portant au
    moins un variant evalue a la profondeur 20 ;
  - **contraste** : les 60 au plus grand, meme condition.
Le second existe pour rendre le premier lisible : une part d'accord au plancher ne veut
rien dire sans reference.

LA REIMPLEMENTATION DE LA VOIE REST EST VERIFIEE, PAS AFFIRMEE. `02_conservation.py` de
l'analyse 05 est un script a effets de bord : l'importer reecrirait ses resultats publies.
Ses colonnes sont donc reconstruites ici, ce qui est exactement le genre d'ecart non
declare que ce depot refuse. Le script commence donc par **rejouer le panel entier depuis
les caches REST deja sur disque** — aucun appel reseau — et exige que les trois scores
redonnent, variant par variant, ceux de `data/analyse05/processed/conservation.json.gz`.
Au moindre ecart il s'arrete. La reimplementation n'est pas supposee fidele, elle est
montree telle, ou la mesure n'a pas lieu.

LE GARDE-FOU QUI DECIDE DE TOUT. Les dumps sont de la release 116 et l'analyse 05 a
interroge REST a la release 116. Si REST en annonce une autre, le script S'ARRETE : un
ecart entre voies ne serait plus attribuable a la methode, et les deux causes ne seraient
pas separables.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/12_accord_plancher07.py
"""
import csv
import gzip
import json
import math
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import stats

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI))
from paths07 import AGENT, DATA, PROCESSED, RESULTS  # noqa: E402

DEPOT = ICI.parent.parent
A05 = DEPOT / "analyse-05-conservation-orthologues"

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}
# Distribution de fond de BLOSUM62 (Robinson & Robinson), constante publiee. Identique
# a celle de l'analyse 05 et de 03_conservation_genome.py.
FOND = np.array([0.0780, 0.0190, 0.0536, 0.0629, 0.0386, 0.0738, 0.0227, 0.0534,
                 0.0586, 0.0936, 0.0234, 0.0416, 0.0492, 0.0391, 0.0512, 0.0722,
                 0.0573, 0.0640, 0.0130, 0.0318])
FOND = FOND / FOND.sum()

RELEASE_EXIGEE = 116          # celle des dumps ET celle interrogee par l'analyse 05
MIN_ORTHOLOGUES = 50          # le plancher de la voie en masse, repris tel quel
PROFONDEUR = "20"             # profondeur primaire de l'analyse 07
N_PAR_GROUPE = 60             # decision de depense, section 11
SCORES = ("cons_jsd", "cons_entropie", "cons_freq_mutant")
MIN_PAR_CLASSE = 20           # sous ce seuil, le point de fonctionnement est non evaluable

BASE = "https://rest.ensembl.org"
PAUSE, MAX_ESSAIS = 0.2, 5
CACHE = DATA / "orthologues_plancher"
CACHE.mkdir(parents=True, exist_ok=True)

SENSIBILITE = json.loads((A05 / "results" / "marge_equivalence.json").read_text(
    encoding="utf-8"))["sensibilite_fixee"]


# ----------------------------------------------------------------- les trois formules
def jsd(p, q=FOND):
    m = 0.5 * (p + q)

    def kl(a, b):
        nz = a > 0
        return float((a[nz] * np.log2(a[nz] / b[nz])).sum())
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def entropie(p):
    nz = p > 0
    return float(-(p[nz] * np.log2(p[nz])).sum())


def colonnes_rest(homs, ref):
    """Colonnes de la voie REST : alignements PAR PAIRES ancres sur la proteine humaine.

    Reproduit `analyse-05/scripts/02_conservation.py` ligne pour ligne, y compris ses
    choix discutables, qui ne sont pas a corriger ici : une homologie dont les deux
    sequences alignees n'ont pas la meme longueur est sautee, et le residu humain est
    compte une fois par position depuis la sequence du proteome. L'egalite avec la sortie
    publiee est verifiee par `autotest_panel()` avant toute mesure.
    """
    L = len(ref)
    comptes = np.zeros((L, 20), dtype=np.int32)
    prof = np.zeros(L, dtype=np.int32)
    for h in homs:
        s, t = h["source"]["align_seq"], h["target"]["align_seq"]
        if len(s) != len(t):
            continue
        i = 0
        for cs, ct in zip(s, t):
            if cs != "-":
                if ct != "-" and ct in IDX:
                    comptes[i, IDX[ct]] += 1
                    prof[i] += 1
                i += 1
    for i, a in enumerate(ref):
        if a in IDX:
            comptes[i, IDX[a]] += 1
            prof[i] += 1
    return comptes, prof


def scores_position(comptes, i, mut):
    c = comptes[i].astype(np.float64)
    tot = c.sum()
    if tot == 0:
        return None
    p = c / tot
    fm = c[IDX[mut]] / tot if mut in IDX else 0.0
    return {"cons_jsd": jsd(p), "cons_entropie": -entropie(p),
            "cons_freq_mutant": -float(fm)}


# --------------------------------------------- le proteome, celui qui a servi au scoring
_seqs = json.load(gzip.open(
    DEPOT / "data" / "analyse02" / "proteome" / "sequences.json.gz",
    "rt", encoding="utf-8"))


def sequence_proteome(g):
    x = _seqs.get(g)
    return x["sequence"] if isinstance(x, dict) else x


def homologies(fichier):
    d = json.loads(gzip.open(fichier, "rt", encoding="utf-8").read())
    return d["data"][0]["homologies"] if d.get("data") else []


# ------------------------------------------------------- 0. l'autotest, sans reseau
def autotest_panel():
    """Rejoue le panel depuis les caches REST de l'analyse 05 et exige l'egalite exacte.

    Sans reseau : les 14 caches sont deja sur disque. Si la reconstruction ne redonne pas
    les scores publies, la reimplementation differe de la methode publiee et la mesure qui
    suit ne comparerait pas ce qu'elle annonce. Le script s'arrete alors, au lieu de
    publier une comparaison contre un instrument qui n'est pas celui qu'on nomme.
    """
    publie = json.loads(gzip.open(
        DEPOT / "data" / "analyse05" / "processed" / "conservation.json.gz",
        "rt", encoding="utf-8").read())[PROFONDEUR]
    ortho05 = DEPOT / "data" / "analyse05" / "orthologues"
    cols = {}
    for f in sorted(ortho05.glob("*.json.gz")):
        g = f.name.split(".")[0]
        ref = sequence_proteome(g)
        homs = homologies(f)
        if ref is None or len(homs) < MIN_ORTHOLOGUES:
            continue
        if homs[0]["source"]["align_seq"].replace("-", "") != ref:
            continue
        cols[g] = colonnes_rest(homs, ref)
    if not cols:
        sys.exit("ARRET : autotest impossible, aucun cache REST du panel exploitable. "
                 "Un garde-fou qui ne peut pas verifier doit echouer, pas passer.")
    n_ok = 0
    for x in publie:
        g = x["gene"]
        if g not in cols:
            sys.exit(f"ARRET : autotest, le gene {g} est dans la sortie publiee mais la "
                     f"reconstruction ne l'a pas retenu. Les regles d'exclusion "
                     f"different de celles de l'analyse 05.")
        comptes, prof = cols[g]
        i = int(x["pos"]) - 1
        if int(prof[i]) != int(x["profondeur_colonne"]):
            sys.exit(f"ARRET : autotest, profondeur de colonne {prof[i]} reconstruite "
                     f"contre {x['profondeur_colonne']} publiee pour {g}:{x['pos']}.")
        s = scores_position(comptes, i, x["mut"])
        for cle in SCORES:
            if s[cle] != x[cle]:
                sys.exit(f"ARRET : autotest, {cle} reconstruit {s[cle]!r} contre "
                         f"{x[cle]!r} publie pour {g}:{x['pos']}{x['mut']}. La "
                         f"reimplementation de la voie REST n'est pas celle de "
                         f"l'analyse 05 ; refus de comparer contre un autre instrument.")
        n_ok += 1
    print(f"autotest : {n_ok} variants du panel reconstruits a l'identique depuis les "
          f"caches REST, profondeurs comprises")
    return {"n_variants_rejoues": n_ok, "n_genes": len(cols),
            "verdict": "la reimplementation de la voie REST redonne exactement la sortie "
                       "publiee de l'analyse 05"}


# ------------------------------------------------------------------ 1. l'acces REST
def appelle(chemin):
    """GET avec backoff exponentiel sur 429 et 5xx, et respect de Retry-After.

    Identifiant de client GENERIQUE : ni nom, ni adresse, et il n'y en aura pas meme si
    l'API en reclame une pour les clients automatises (QUESTION-07 section 8).
    """
    req = urllib.request.Request(
        BASE + chemin, headers={"Content-Type": "application/json", "User-Agent": AGENT})
    for k in range(MAX_ESSAIS):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or k == MAX_ESSAIS - 1:
                raise
            attente = float(e.headers.get("Retry-After") or 2 ** k)
            print(f"    HTTP {e.code}, nouvelle tentative dans {attente:.0f} s",
                  flush=True)
            time.sleep(attente)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            if k == MAX_ESSAIS - 1:
                raise
            print(f"    echec ({type(e).__name__}), nouvelle tentative dans {2 ** k} s",
                  flush=True)
            time.sleep(2 ** k)


# -------------------------------------------------------------- 2. les deux groupes
def groupes():
    fstats = RESULTS / "construction_stats_par_gene07.csv"
    if not fstats.exists():
        sys.exit(f"ARRET : {fstats.name} absent. Relancer 03_conservation_genome.py.")
    lignes = fstats.read_text(encoding="utf-8").splitlines()
    lecteur = csv.DictReader(lignes)
    ortho = {r["gene"]: int(r["n_orthologues_retenus"]) for r in lecteur}

    cons = json.loads(gzip.open(PROCESSED / "conservation_genome.json.gz",
                                "rt", encoding="utf-8").read())[PROFONDEUR]
    par_gene = {}
    for x in cons:
        par_gene.setdefault(x["gene"], []).append(x)
    avec = [g for g in ortho if g in par_gene]
    # Regle de rang de la section 11, egalites departagees par le symbole du gene.
    bas = sorted(avec, key=lambda g: (ortho[g], g))[:N_PAR_GROUPE]
    haut = sorted(avec, key=lambda g: (-ortho[g], g))[:N_PAR_GROUPE]
    if set(bas) & set(haut):
        sys.exit(f"ARRET : les deux groupes se recoupent sur "
                 f"{sorted(set(bas) & set(haut))}. La comparaison ne serait pas entre "
                 f"deux ensembles disjoints.")
    return ortho, par_gene, {"plancher": bas, "contraste": haut}


# ------------------------------------------------------ 3. la mesure, groupe par groupe
def mesure(nom, genes, ortho, par_gene):
    exclus, apparies = {}, []
    n_variants_selection = sum(len(par_gene[g]) for g in genes)
    rejets = {"gene exclu": 0, "profondeur REST sous le seuil": 0,
              "position hors sequence REST": 0, "colonne REST vide": 0,
              "residu sauvage discordant": 0}
    for g in sorted(genes):
        f = CACHE / f"{g}.json.gz"
        homs = homologies(f)
        ref = sequence_proteome(g)
        if ref is None:
            exclus[g] = "sequence du proteome absente"
        elif not homs:
            exclus[g] = "aucune homologie rendue par REST"
        elif len(homs) < MIN_ORTHOLOGUES:
            exclus[g] = f"{len(homs)} homologies < {MIN_ORTHOLOGUES}"
        elif homs[0]["source"]["align_seq"].replace("-", "") != ref:
            exclus[g] = (f"sequence Ensembl REST != proteome "
                         f"({len(homs[0]['source']['align_seq'].replace('-', ''))} vs "
                         f"{len(ref)} aa)")
        if g in exclus:
            rejets["gene exclu"] += len(par_gene[g])
            continue
        comptes, prof = colonnes_rest(homs, ref)
        for x in par_gene[g]:
            i = int(x["pos"]) - 1
            if i < 0 or i >= len(prof):
                rejets["position hors sequence REST"] += 1
                continue
            if ref[i] != AA[int(x["iwt"])]:
                rejets["residu sauvage discordant"] += 1
                continue
            if int(prof[i]) < int(PROFONDEUR):
                # Les deux voies n'evaluent alors pas le meme variant : c'est un
                # desaccord en soi, compte et non masque.
                rejets["profondeur REST sous le seuil"] += 1
                continue
            s = scores_position(comptes, i, AA[int(x["imut"])])
            if s is None:
                rejets["colonne REST vide"] += 1
                continue
            apparies.append({"gene": g, "pos": int(x["pos"]), "label": int(x["label"]),
                             "prof_rest": int(prof[i]),
                             "prof_masse": int(x["profondeur_colonne"]),
                             "rest": s, "masse": {c: x[c] for c in SCORES}})

    n_app = len(apparies)
    bilan = {"n_genes_selectionnes": len(genes),
             "n_genes_exclus": len(exclus), "genes_exclus": exclus,
             "n_variants_de_la_selection": n_variants_selection,
             "rejets_variant": rejets, "n_variants_apparies": n_app,
             "boucle": n_variants_selection - sum(rejets.values()) == n_app}
    if not bilan["boucle"]:
        sys.exit(f"ARRET : le bilan du groupe {nom} ne boucle pas : "
                 f"{n_variants_selection} - {sum(rejets.values())} != {n_app}.")
    if n_app == 0:
        sys.exit(f"ARRET : aucun variant apparie dans le groupe {nom}. Il n'y a rien a "
                 f"comparer, et publier une part sur zero variant serait une faute.")

    o = sorted(ortho[g] for g in genes)
    bloc = {
        "orthologues_retenus_voie_en_masse": {"min": o[0], "max": o[-1],
                                              "median": o[len(o) // 2]},
        "bilan": bilan,
        "n_variants_a_profondeur_identique": sum(
            1 for a in apparies if a["prof_rest"] == a["prof_masse"]),
        "scores": {},
    }
    labels = np.array([a["label"] for a in apparies], dtype=np.int64)
    n_path, n_benin = int((labels == 1).sum()), int((labels == 0).sum())
    bloc["n_pathogenes"], bloc["n_benins"] = n_path, n_benin

    for cle in SCORES:
        a = np.array([x["rest"][cle] for x in apparies], dtype=np.float64)
        b = np.array([x["masse"][cle] for x in apparies], dtype=np.float64)
        ecart = np.abs(a - b)
        ident = int((ecart == 0).sum())
        diff_i = [i for i in range(n_app) if ecart[i] > 0]
        par_g = {}
        for i in diff_i:
            par_g[apparies[i]["gene"]] = par_g.get(apparies[i]["gene"], 0) + 1
        genes_app = {x["gene"] for x in apparies}
        etendue = float(max(a.max() - a.min(), b.max() - b.min()))
        e = {
            "n_variants_au_score_identique": ident,
            "part_variants_au_score_identique": ident / n_app,
            "n_variants_differents": len(diff_i),
            "n_genes_apparies": len(genes_app),
            "n_genes_sans_aucune_divergence": len(genes_app) - len(par_g),
            "part_genes_sans_aucune_divergence": (len(genes_app) - len(par_g))
            / len(genes_app),
            "variants_differents_par_gene": dict(sorted(par_g.items(),
                                                        key=lambda x: -x[1])),
            "ecart_median": float(np.median(ecart)),
            "ecart_maximum": float(ecart.max()),
            "etendue_du_score": etendue,
        }
        if n_app >= 3 and len(set(a)) > 1 and len(set(b)) > 1:
            e["spearman_rho"] = float(stats.spearmanr(a, b).statistic)
            e["kendall_tau_b"] = float(stats.kendalltau(a, b).statistic)
            dep = np.abs(stats.rankdata(a) - stats.rankdata(b))
            e["deplacement_de_rang_median"] = float(np.median(dep))
            e["deplacement_de_rang_maximum"] = float(dep.max())
        else:
            e["concordance_de_rangs"] = ("non evaluable : trop peu de variants ou score "
                                         "constant")
        # Point de fonctionnement : secondaire, et declare non evaluable sous le seuil.
        if n_path < MIN_PAR_CLASSE or n_benin < MIN_PAR_CLASSE:
            e["point_de_fonctionnement"] = (
                f"non evaluable : {n_path} pathogenes et {n_benin} benins, seuil "
                f"{MIN_PAR_CLASSE} par classe (QUESTION-07 section 11)")
        else:
            def seuil(s):
                p = np.sort(s[labels == 1])[::-1]
                return float(p[math.ceil(SENSIBILITE * len(p)) - 1])
            sa, sb = seuil(a), seuil(b)
            ra = {i for i in range(n_app) if labels[i] == 0 and a[i] >= sa}
            rb = {i for i in range(n_app) if labels[i] == 0 and b[i] >= sb}
            inter, union = len(ra & rb), len(ra | rb)
            att = len(ra) * len(rb) / n_benin if n_benin else float("nan")
            e["point_de_fonctionnement"] = {
                "avertissement": f"grossier : avec {n_path} pathogenes, le seuil a "
                                 f"{100 * SENSIBILITE:.0f} % de sensibilite est fixe par "
                                 f"un seul variant",
                "benins_a_relire_rest": len(ra), "benins_a_relire_en_masse": len(rb),
                "communs": inter,
                "jaccard": inter / union if union else float("nan"),
                "communs_attendus_si_independants": att,
                "rapport_observe_sur_attendu": inter / att if att else float("nan"),
            }
        bloc["scores"][cle] = e
        print(f"  {cle:18s} identiques {ident:4d}/{n_app:4d} "
              f"({100 * ident / n_app:5.1f} %)  genes sans divergence "
              f"{e['n_genes_sans_aucune_divergence']:3d}/{e['n_genes_apparies']:3d}  "
              f"ecart max {e['ecart_maximum']:.4f}")
    return bloc


def main():
    print("--- autotest de la reimplementation de la voie REST, sans reseau ---",
          flush=True)
    auto = autotest_panel()

    ortho, par_gene, grp = groupes()
    for nom, g in grp.items():
        o = sorted(ortho[x] for x in g)
        print(f"groupe {nom:10s} : {len(g)} genes, orthologues retenus {o[0]} a {o[-1]}, "
              f"{sum(len(par_gene[x]) for x in g)} variants evalues")

    print("\n--- release Ensembl, garde-fou de la section 11 ---", flush=True)
    info = appelle("/info/data")
    soft = appelle("/info/software")
    releases = info.get("releases") or []
    if list(releases) != [RELEASE_EXIGEE]:
        sys.exit(f"ARRET : REST annonce la ou les releases {releases}, et non "
                 f"[{RELEASE_EXIGEE}] — celle des dumps et celle interrogee par "
                 f"l'analyse 05. Un ecart entre les deux voies ne serait plus "
                 f"attribuable a la methode : la release en serait une cause "
                 f"concurrente, et les deux effets ne seraient pas separables. La "
                 f"mesure est abandonnee, comme le pre-enregistrement l'exige.")
    print(f"  releases={releases} REST={soft.get('release')} — conforme")

    prov = {"source": "Ensembl Compara, /homology/symbol/human/{gene}",
            "releases": list(releases), "rest_version": soft.get("release"),
            "agent": AGENT, "genes": {}}

    a_prendre = [g for grp_genes in grp.values() for g in grp_genes]
    print(f"\n--- telechargement de {len(a_prendre)} genes "
          f"(cache : {CACHE}) ---", flush=True)
    for k, g in enumerate(sorted(a_prendre), 1):
        f = CACHE / f"{g}.json.gz"
        if f.exists():
            d = json.loads(gzip.open(f, "rt", encoding="utf-8").read())
            prov["genes"][g] = d["_provenance"]
            continue
        t = time.perf_counter()
        d = appelle(f"/homology/symbol/human/{g}?type=orthologues&sequence=protein"
                    "&format=full")
        dt = time.perf_counter() - t
        homs = d["data"][0]["homologies"] if d.get("data") else []
        meta = {"n_homologies": len(homs),
                "n_especes": len({h["target"]["species"] for h in homs}),
                "proteines_source": sorted({h["source"]["protein_id"] for h in homs}),
                "horodatage_utc": datetime.now(timezone.utc).isoformat(
                    timespec="seconds"),
                "duree_s": round(dt, 2)}
        d["_provenance"] = meta
        with gzip.open(f, "wt", encoding="utf-8") as fh:
            json.dump(d, fh)
        prov["genes"][g] = meta
        print(f"  [{k:3d}/{len(a_prendre)}] {g:16s} {len(homs):4d} homologies, "
              f"{meta['n_especes']:3d} especes, {dt:.1f} s", flush=True)
        time.sleep(PAUSE)

    sortie = {
        "question": "les deux voies produisent-elles encore la meme colonne sur les genes "
                    "les moins bien echantillonnes du perimetre ?",
        "pre_enregistrement": "QUESTION-07.md section 11, commit ff8a3ac, ecrite avant le "
                              "premier appel REST de cette mesure",
        "statut": "descriptif ; aucune regle de decision pre-enregistree, aucun verdict de "
                  "l'analyse 07 n'en depend",
        "profondeur": int(PROFONDEUR), "n_par_groupe": N_PAR_GROUPE,
        "regle_de_selection": "un RANG et non une bande : les N genes aux plus petit et "
                              "plus grand nombres d'orthologues retenus portant au moins "
                              "un variant evalue, egalites departagees par le symbole",
        "release_exigee": RELEASE_EXIGEE,
        "autotest_voie_rest": auto,
        # La provenance PAR GENE va dans un CSV, pas ici : meme raison mesuree que pour
        # stats_par_gene (commit f7f5412). 120 genes fois trois entiers elargiraient
        # l'ensemble des formes que 07_verifie_rapport07.py accepte, et son controle
        # negatif est deja tombe sous son seuil une fois pour cette raison. La section 9
        # du pre-enregistrement exige que cette provenance soit enregistree, pas qu'elle
        # soit dans un JSON.
        "provenance_rest": {k: v for k, v in prov.items() if k != "genes"}
        | {"n_genes": len(prov["genes"]),
           "detail_par_gene": "results/provenance_plancher07.csv",
           "n_homologies_total": sum(v["n_homologies"] for v in prov["genes"].values())},
        "groupes": {},
    }
    for nom, g in grp.items():
        print(f"\n--- groupe {nom} ---", flush=True)
        sortie["groupes"][nom] = mesure(nom, g, ortho, par_gene)

    sortie["ce_que_ca_ne_dit_pas"] = [
        "Laquelle des deux voies a raison. Aucune n'est une verite de terrain : un "
        "desaccord dit qu'au moins l'une se trompe, jamais laquelle.",
        "Rien sur les genes du plancher qui ne portent aucun variant evalue, et ils sont "
        "la majorite : la selection exige au moins un variant a la profondeur primaire.",
        "Aucun effet causal de la profondeur d'echantillonnage. Les genes a peu "
        "d'orthologues different des autres par bien plus que ce nombre — plus souvent "
        "recents, mal annotes ou specifiques d'une lignee.",
        "Rien avec un intervalle. Aucun bootstrap n'est fait ; les parts portent sur "
        "quelques centaines de variants groupes en quelques dizaines de genes.",
    ]
    lignes_prov = ["gene,n_homologies,n_especes,proteines_source,horodatage_utc,duree_s"]
    for g in sorted(prov["genes"]):
        v = prov["genes"][g]
        lignes_prov.append(f"{g},{v['n_homologies']},{v['n_especes']},"
                           f"\"{' '.join(v['proteines_source'])}\","
                           f"{v['horodatage_utc']},{v['duree_s']}")
    (RESULTS / "provenance_plancher07.csv").write_text(
        "\n".join(lignes_prov) + "\n", encoding="utf-8")

    (RESULTS / "accord_plancher07.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{RESULTS / 'accord_plancher07.json'}")
    print(f"{RESULTS / 'provenance_plancher07.csv'} ({len(prov['genes'])} genes)")


if __name__ == "__main__":
    main()
