"""Tableaux du rapport 07, tous depuis results/*.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import RESULTS  # noqa: E402

PROV = json.loads((RESULTS / "provenance07_dumps.json").read_text(encoding="utf-8"))
VAL = json.loads((RESULTS / "validation_panel07.json").read_text(encoding="utf-8"))
CONS = json.loads((RESULTS / "construction_conservation07.json").read_text(encoding="utf-8"))
EV = json.loads((RESULTS / "evaluation07.json").read_text(encoding="utf-8"))
FIC = RESULTS / "ic_tailles07.json"
IC = json.loads(FIC.read_text(encoding="utf-8")) if FIC.exists() else None
FACC = RESULTS / "accord_voies07.json"
ACC = json.loads(FACC.read_text(encoding="utf-8")) if FACC.exists() else None
FPLA = RESULTS / "accord_plancher07.json"
PLA = json.loads(FPLA.read_text(encoding="utf-8")) if FPLA.exists() else None
FVAR = RESULTS / "variances_genes_h2_07.json"
VARH2 = json.loads(FVAR.read_text(encoding="utf-8")) if FVAR.exists() else None
FCNV = RESULTS / "convergence_voies07.json"
CNV = json.loads(FCNV.read_text(encoding="utf-8")) if FCNV.exists() else None
FBNC = RESULTS / "banc_seuils07.json"
BNC = json.loads(FBNC.read_text(encoding="utf-8")) if FBNC.exists() else None
FREC = RESULTS / "recensement_bandes07.json"
REC = json.loads(FREC.read_text(encoding="utf-8")) if FREC.exists() else None

PRIM = EV["modele_primaire"]
PROF = str(EV["profondeur_primaire"])
BLOC = EV["profondeurs"][PROF]

LIB = {
    "score_esm": "ESM-2, log-odds masque",
    "score_pos_entropy": "ESM-2, entropie de position",
    "cons_jsd": "conservation, divergence de Jensen-Shannon de la colonne",
    "cons_entropie": "conservation, entropie de colonne",
    "cons_freq_mutant": "conservation, frequence du residu mutant",
    "score_gene_null": "null d'identite de gene (laisser-un-dehors lisse)",
}


# Chaque nombre affiche est enregistre avec la valeur dont il est la mise en forme.
# C'est ce registre, et non la simple suite de chiffres, que 07_verifie_rapport07.py
# verifie : un nombre du rapport est accepte parce qu'un tableau l'a rendu a partir
# d'une valeur persistee sous une cle, pas parce que ses chiffres se retrouvent
# quelque part dans results/*.json.
_RENDUS: dict[str, set] = {}


def _note(rendu, valeur, mise_en_forme):
    _RENDUS.setdefault(rendu, set()).add((float(valeur), mise_en_forme))
    return rendu


def n(x, d=4):
    return _note(f"{x:,.{d}f}".replace(",", " ").replace(".", ","), x, f"n:{d}")


def mil(v):
    return _note(f"{v:,.0f}".replace(",", " "), v, "mil")


def gio(octets):
    return _note(f"{octets / 2**30:.2f}".replace(".", ","), octets, "gio")


S = []
# Quantites derivees affichees par les tableaux : ecrites sur disque, pour que la regle
# « tout chiffre du rapport sort d'un fichier » reste vraie.
DERIVES = {}

# T1 : provenance des dumps
L = ["| Fichier | Taille annoncee | Taille obtenue | Somme de controle | Release |",
     "|---|---:|---:|---|---:|"]
for nom, f in PROV["fichiers"].items():
    ok = "**concorde**" if f["md5_publie"] == f["md5_calcule"] else "**DISCORDANTE**"
    L.append(f"| `{nom}` | {gio(f['taille_annoncee'])} Gio "
             f"| {gio(f['taille_obtenue'])} Gio | {ok} | {PROV['release']} |")
L += ["", "Les deux dumps sont telecharges vers un fichier temporaire, verifies sur la "
          "taille annoncee **et** sur la somme de controle publiee par Ensembl, puis "
          "renommes atomiquement. Un fichier sans sa marque de validation est "
          "retelecharge : un dump de plusieurs Gio interrompu ne doit jamais etre relu "
          "comme valide.",
      "", f"Le client s'annonce `{PROV['agent']}` — identifiant **generique**, sans nom "
          f"ni adresse. La voie en masse n'emet aucune requete a l'API REST."]
S.append(("provenance des dumps Compara, et leur validation", L))

# T2 : la validation sur le panel, critere ecrit avant la mesure
L = ["| Score | AUROC publiee (analyse 05) | AUROC en masse | Ecart absolu | Dans la marge ? |",
     "|---|---:|---:|---:|---|"]
for cle, s in VAL["scores"].items():
    L.append(f"| {LIB.get(cle, cle)} | {n(s['auroc_publiee'])} | {n(s['auroc_en_masse'])} "
             f"| {n(s['ecart_absolu'])} | {'**oui**' if s['dans_la_marge'] else '**NON**'} |")
tous = all(s["dans_la_marge"] for s in VAL["scores"].values())
# « les 14 memes genes » etait faux : 14 est la taille du panel, pas le nombre de genes
# du jeu recalcule - KRAS avait ete exclu en analyse 05 pour sequence discordante, donc
# aucun de ses variants n'est dans les 1 967. Chiffre juste, grandeur fausse : la classe
# d'erreur que le verificateur ne peut pas attraper.
L += ["", f"Critere pre-enregistre : {VAL['critere']}, marge {n(VAL['marge'])}. "
          # « aucun laisse de cote » etait du TEXTE EN DUR, imprime quels que soient les
          # deux nombres qui l'encadrent. Dans cette execution les faits le soutiennent,
          # mais l'affirmation ne derivait de rien. Elle derive maintenant du comptage,
          # et 02_valide_panel.py s'arrete si les deux effectifs different.
          f"Recalcul sur **exactement** les {mil(VAL['n_variants_publies'])} memes "
          f"variants que l'analyse 05, "
          f"{'aucun laisse de cote' if not VAL['non_recalcules'] else 'AVEC DES MANQUANTS, voir non_recalcules'} "
          f"({mil(VAL['n_variants_recalcules'])} recalcules), a la profondeur de colonne "
          f"{mil(VAL['seuil_profondeur_colonne'])}. Les {mil(VAL['n_genes_panel'])} genes du panel "
          f"ont tous un arbre proteique dans le dump "
          f"({mil(VAL['n_genes_avec_colonnes'])} sur {mil(VAL['n_genes_panel'])}) ; le jeu de "
          f"variants publie, lui, ne couvre pas KRAS, que l'analyse 05 avait exclu pour "
          f"sequence discordante.",
      "", ("**La voie en masse est jugee equivalente a la methode publiee au perimetre du "
           "panel**, et l'extension l'utilise. Les trois ecarts sont d'un ordre de "
           "grandeur sous la marge." if tous else
           "**Un ecart au moins depasse la marge : la voie en masse n'est pas "
           "equivalente.** L'extension repart sur la voie REST, comme le "
           "pre-enregistrement l'exigeait."),
      "", "Le repli etait le defaut ecrit d'avance, non parce que la voie REST serait "
          "meilleure — rien ne le dit — mais parce qu'on ne remplace pas un instrument "
          "valide par un instrument non valide au milieu d'une extension de perimetre.",
      "", "**Trois limites de cette validation, qu'il faut lire avec elle.** "
          "**(1)** Le critere porte sur des estimations **ponctuelles** : aucun "
          "intervalle n'accompagne les trois ecarts. Un test d'equivalence en bonne et "
          "due forme exigerait que l'IC de l'ecart tienne dans la bande ; tel quel, le "
          "dispositif conclut des que le point y tombe, donc il peut declarer une "
          "equivalence alors que la vraie difference est a la marge. La comparaison "
          "etant parfaitement appariee, ce calcul aurait ete bon marche. "
          "**(2)** L'AUROC est un critere d'accord **faible** : deux instruments "
          "peuvent classer les variants differemment et rendre la meme AUROC. Cette "
          "limite etait declaree et laissee ouverte ; l'accord variant par variant est "
          "desormais mesure, et rendu plus bas dans la meme section. Il reste que ce "
          "critere-ci, a lui seul, n'etablissait rien de l'accord des classements. "
          "**(3)** Le domaine de validation ne couvre pas celui de l'extension, sur un "
          "axe quantifiable : voir le tableau du perimetre couvert, section 3."]
S.append(("la voie en masse contre la methode publiee, sur le panel", L))

# T3 : perimetre couvert et exclusions
L = ["| | |", "|---|---:|"]
L.append(f"| Genes du perimetre de l'analyse 06 | {mil(CONS['n_genes_perimetre'])} |")
L.append(f"| Genes scores | **{mil(CONS['n_genes_scores'])}** |")
L.append(f"| Genes exclus | {mil(CONS['n_genes_exclus'])} |")
for motif, k in sorted(CONS["motifs_exclusion"].items(), key=lambda x: -x[1]):
    L.append(f"| &nbsp;&nbsp;dont « {motif} » | {mil(k)} |")
L.append(f"| Variants evalues a la profondeur {PROF} | **{mil(BLOC['n_variants'])}** |")
L.append(f"| Genes correspondants | {mil(BLOC['n_genes'])} |")
L.append(f"| Variants sur genes a deux classes (perimetre de H4a et H4b) "
         f"| {mil(BLOC['n_variants_deux_classes'])} |")
# n_genes_deux_classes existait dans le JSON et n'etait pas imprime : H4a et H4b sont
# bootstrapees sur CES grappes-la, pas sur les 6 417.
L.append(f"| **Genes** a deux classes (grappes de H4a et H4b) "
         f"| **{mil(BLOC['n_genes_deux_classes'])}** |")
# Les statistiques par gene sont dans un CSV et non dans results/*.json, pour que le
# verificateur du rapport ne tienne pas 6 421 x 4 entiers pour autant de valeurs
# acceptables. Son absence est une erreur, pas un cas a contourner.
FSTATS = RESULTS / "construction_stats_par_gene07.csv"
if not FSTATS.exists():
    sys.exit(f"ARRET : {FSTATS.name} absent. Relancer 03_conservation_genome.py ; refus "
             f"de rendre un tableau de perimetre sans les statistiques par gene.")
_lignes = FSTATS.read_text(encoding="utf-8").splitlines()
_col = _lignes[0].split(",").index("n_orthologues_retenus")
_genes_stats = [l.split(",")[0] for l in _lignes[1:] if l]
ortho_par_gene = [int(l.split(",")[_col]) for l in _lignes[1:] if l]
ortho = sorted(ortho_par_gene)
if len(ortho) != CONS["n_genes_scores"]:
    sys.exit(f"ARRET : {FSTATS.name} decrit {len(ortho)} genes alors que la construction "
             f"en a score {CONS['n_genes_scores']}. Les deux fichiers ne viennent pas du "
             f"meme run.")
DERIVES["n_genes_sous_le_minimum_du_panel"] = sum(
    1 for x in ortho if x < min(a["n_orthologues_retenus"] for a in VAL["arbres"].values()))
DERIVES["mediane_orthologues_perimetre"] = ortho[len(ortho) // 2]
mini_panel = min(a["n_orthologues_retenus"] for a in VAL["arbres"].values())
sous_panel = sum(1 for x in ortho if x < mini_panel)
L += ["", f"**Le panel sur lequel la voie a ete validee n'echantillonne pas le domaine "
          f"ou elle est appliquee.** Ses {mil(VAL['n_genes_panel'])} genes ont entre "
          f"{mil(mini_panel)} et {mil(max(a['n_orthologues_retenus'] for a in VAL['arbres'].values()))} "
          f"orthologues retenus. Le perimetre etendu descend jusqu'au plancher de "
          f"{mil(CONS['min_orthologues'])} fixe par le script, et "
          f"**{mil(sous_panel)} genes ({n(DERIVES.setdefault('part_genes_sous_le_minimum_du_panel', 100 * sous_panel / len(ortho)), 1)} %) sont "
          f"sous le minimum du panel** (mediane du perimetre : {mil(ortho[len(ortho) // 2])}). "
          f"La validation n'a donc teste l'instrument sur aucun gene proche de ce "
          f"plancher. C'est un axe de generalisation distinct de celui que le "
          f"pre-enregistrement declarait (« genes longs, bien annotes et tres etudies »), "
          f"et il est mesurable, donc il est mesure ici.",
      "", "Un gene sans arbre proteique, sans assez d'orthologues, ou dont la sequence "
          "Ensembl contredit le proteome est **exclu et compte, jamais impute**. "
          "L'exclusion pour sequence discordante est la meme regle qui avait attrape "
          "KRAS en analyse 05 : si la proteine d'Ensembl et celle scoree par ESM-2 "
          "different, les colonnes de l'alignement ne correspondent pas aux positions "
          "de ClinVar, et le score serait faux sans rien signaler."]
S.append(("ce que la conservation couvre, et ce qu'elle laisse dehors", L))

# T4 : AUROC poolees des six predicteurs
L = ["| Predicteur | AUROC poolee |", "|---|---:|"]
for cle, v in BLOC["modeles"][PRIM]["auroc"].items():
    L.append(f"| {LIB.get(cle, cle)} | {n(v)} |")
L += ["", f"Modele primaire **{PRIM}**, profondeur de colonne {PROF}, "
          f"{mil(BLOC['n_variants'])} variants. Les trois scores de conservation sont "
          f"**exterieurs a ESM-2** : construits depuis les arbres Compara, jamais derives "
          f"d'une distribution du modele. C'est ce qui donne sa valeur a la comparaison.",
      "", f"Comme en analyse 06, l'AUROC poolee du null d'identite de gene est calculee "
          f"ici sur le perimetre entier et **n'est pas l'adversaire de H4a** : celle-ci "
          f"est rendue sur les seuls genes a deux classes."]
S.append(("AUROC poolee de chaque predicteur", L))

# T5 : les cinq comparaisons
comps = BLOC["modeles"][PRIM]["comparaisons"]
L = ["| # | Comparaison | Ecart | IC 95 % groupe par gene | Verdict |",
     "|---|---|---:|---:|---|"]
for cle, c in comps.items():
    ic = c.get("ic95_grappe_gene")
    L.append(f"| **{cle}** | {c['libelle']} | {n(c['delta'])} "
             f"| {f'[{n(ic[0])} ; {n(ic[1])}]' if ic else '—'} "
             f"| **{c['verdict']}** |")
L += ["", f"Regle de decision pre-enregistree (amendement du 20 decembre) : **atteinte** "
          f"si l'IC exclut entierement la bande [−marge ; +marge] par le haut, "
          f"**rejetee** s'il l'exclut par le bas, **indeterminee** sinon. "
          f"Marge {n(EV['marge'])}, {mil(EV['n_bootstrap'])} tirages, graine "
          f"{EV['seed']}. La grappe est le **gene**, pas le variant.",
      "", "Aucune hypothese nouvelle : ce sont les cinq comparaisons de l'analyse 05, "
          "transportees telles quelles au perimetre etendu."]
S.append(("les cinq comparaisons au perimetre etendu", L))

# T6 : sensibilite a la profondeur de colonne
autres = [p for p in EV["profondeurs"] if p != PROF]
if autres:
    L = ["| # | " + " | ".join(f"profondeur {p}" for p in sorted(autres, key=int))
         + f" | profondeur {PROF} (primaire) |",
         "|---|" + "---:|" * (len(autres) + 1)]
    for cle in comps:
        vals = [n(EV["profondeurs"][p]["modeles"][PRIM]["comparaisons"][cle]["delta"])
                for p in sorted(autres, key=int)]
        L.append(f"| **{cle}** | " + " | ".join(vals) + f" | {n(comps[cle]['delta'])} |")
    L += ["", "Estimations **ponctuelles**, sans IC : l'amendement prevoit le bootstrap "
              "complet a la seule profondeur primaire. Elles servent a voir si un verdict "
              "tiendrait a un autre seuil de profondeur de colonne, pas a le trancher.",
          "", "| Profondeur | Variants | Genes |", "|---:|---:|---:|"]
    for p in sorted(EV["profondeurs"], key=int):
        b = EV["profondeurs"][p]
        L.append(f"| {p} | {mil(b['n_variants'])} | {mil(b['n_genes'])} |")
    S.append(("sensibilite au seuil de profondeur de colonne", L))

# T7 : l'effet de la taille du modele, avec IC sur la difference
if IC:
    L = ["| # | Ecart 650M | Ecart 3B | Difference 3B − 650M | IC 95 % de la difference "
         "| Etablie ? |", "|---|---:|---:|---:|---:|---|"]
    for cle, c in IC["comparaisons"].items():
        ic = c.get("ic95_difference")
        etablie = "**oui**" if ic and not c.get("ic_contient_zero") else "non"
        L.append(f"| **{cle}** | {n(c['ecart_650M'])} | {n(c['ecart_3B'])} "
                 f"| {n(c['difference_3B_moins_650M'])} "
                 f"| {f'[{n(ic[0])} ; {n(ic[1])}]' if ic else '—'} | {etablie} |")
    L += ["", f"**{IC['avertissement']}**",
          "", f"Les genes sont reechantillonnes **une seule fois par tirage** et les deux "
              f"modeles recalcules sur le meme rechantillon : les deux ecarts sont "
              f"apparies par gene. Les traiter comme independants surestimerait la "
              f"variance de leur difference. "
              f"{', '.join(sorted(IC['sans_esm2_ecart_nul_verifie']))} ne font pas "
              f"intervenir ESM-2 ; leur ecart est identique aux deux tailles, et le "
              f"script le **verifie** au lieu de le supposer.",
          "", "| # | IC 95 % a 650M | enjambe la bande ? | IC 95 % a 3B | enjambe la bande ? |",
          "|---|---:|---|---:|---|"]
    for cle, c in IC["comparaisons"].items():
        if "ic95_650M" not in c:
            continue
        a, b = c["ic95_650M"], c["ic95_3B"]
        L.append(f"| **{cle}** | [{n(a[0])} ; {n(a[1])}] "
                 f"| {'**oui**' if c['ic_650M_enjambe_la_bande'] else 'non'} "
                 f"| [{n(b[0])} ; {n(b[1])}] "
                 f"| {'**oui**' if c['ic_3B_enjambe_la_bande'] else 'non'} |")
    L += ["", "Un IC qui enjambe la bande d'equivalence signale un verdict **non etabli "
              "a cette taille**, quel que soit le mot que la regle de decision y attache. "
              "C'est le controle qui manquait a H3 de l'analyse 06, et il est fait ici "
              "avant la redaction, non apres."]
    S.append(("l'effet de la taille du modele, et s'il est etabli", L))

# T8 : H4a - H4b, l'asymetrie TESTEE et non deduite
if IC and "H4a_moins_H4b" in IC:
    h = IC["H4a_moins_H4b"]
    L = ["| Taille | Difference | IC 95 % | Zero dans l'IC ? | Verdict |",
         "|---|---:|---:|---|---|"]
    for t, b in h["modeles"].items():
        L.append(f"| {t} | {n(b['difference'])} "
                 f"| [{n(b['ic95'][0])} ; {n(b['ic95'][1])}] "
                 f"| {'oui' if b['ic_contient_zero'] else '**non**'} "
                 f"| **{b['verdict']}** |")
    L += ["", f"{h['libelle']}, sur {mil(h['n_variants'])} variants et "
              f"{mil(h['n_genes'])} genes. **{h['note']}**",
          "", f"**Resultat : l'asymetrie est etablie, et plus nettement que H1.** Sur ce "
              f"sous-ensemble, l'intervalle est entierement au-dessus de la marge "
              f"({n(IC['marge'])}), alors que celui de H1 sur le perimetre entier "
              f"l'enjambe. Les deux ne se contredisent pas : ils portent sur des "
              f"perimetres differents, et celui-ci est **selectionne sur les etiquettes** "
              f"— il faut au moins un pathogene et un benin par gene. C'est une raison de "
              f"plus de ne pas transporter ce verdict au perimetre entier."]
    S.append(("H4a moins H4b : l'asymetrie, testee", L))

# T9 : le bilan d'exclusion au niveau du VARIANT, et sa cloture
BIL = CONS.get("bilan_variants_par_seuil")
if BIL is None:
    # Le bilan vient de 03_conservation_genome.py. S'il manque, c'est que le fichier de
    # construction date d'avant son ajout : on ne fabrique pas un bilan a partir d'autre
    # chose, on arrete. Un garde-fou qui ne peut pas verifier doit echouer, pas passer.
    sys.exit("ARRET : construction_conservation07.json ne contient pas "
             "`bilan_variants_par_seuil`. Relancer 03_conservation_genome.py ; refus de "
             "reconstituer un bilan d'exclusion autrement que par le script qui le mesure.")
b = BIL[PROF]
L = ["| Etape | Variants |", "|---|---:|"]
for i, (etape, v) in enumerate(b["etapes"].items()):
    # La premiere etape est le perimetre de depart ; toutes les suivantes en sont
    # retranchees, y compris celles qui valent zero. Un zero indente reste une etape.
    creux = "" if i == 0 else "&nbsp;&nbsp;"
    signe = "" if i == 0 or v == 0 else "−"
    L.append(f"| {creux}{etape} | {signe}{mil(abs(v))} |")
L.append(f"| **Variants evalues a la profondeur {PROF}** | **{mil(b['retenus'])}** |")
DERIVES["part_variants_perdus_profondeur_primaire"] = 100 * (
    1 - b["retenus"] / CONS["n_variants_perimetre"])
L += ["", f"**La somme des etapes redonne exactement le nombre de variants evalues**, et "
          f"ce n'est pas la prose qui l'affirme : `03_conservation_genome.py` compare les "
          f"deux et **s'arrete** si l'egalite est fausse, a chacun des trois seuils de "
          f"profondeur. Un bilan qui ne boucle pas signalerait qu'un variant quitte le "
          f"perimetre par un chemin que le script ne compte pas.",
      "", f"Au total, {n(DERIVES['part_variants_perdus_profondeur_primaire'], 2)} % des "
          f"variants du perimetre de l'analyse 06 ne sont pas evalues ici. "
          + ("L'essentiel part avec les genes exclus, et non avec le filtre de "
             "profondeur."
             if CONS["n_variants_sur_genes_exclus"]
             > CONS["rejets_variant_profondeur_par_seuil"][PROF]
             else "L'essentiel part par le filtre de profondeur de colonne, et non "
                  "avec les genes exclus."),
      "", "| Motif d'exclusion du gene | Genes | Variants emportes |", "|---|---:|---:|"]
for motif, k in sorted(CONS["motifs_exclusion"].items(), key=lambda x: -x[1]):
    L.append(f"| « {motif} » | {mil(k)} | {mil(CONS['motifs_exclusion_variants'][motif])} |")
L += ["", "Le compte par gene et le compte par variant ne se deduisent pas l'un de "
          "l'autre : un motif qui ne frappe que deux genes peut emporter beaucoup de "
          "variants, ou presque aucun. C'est pourquoi les deux sont rendus.",
      "", "| Seuil de profondeur | Variants ecartes par le seuil | Bilan boucle ? |",
      "|---:|---:|---|"]
for s in sorted(BIL, key=int):
    r = CONS["rejets_variant_profondeur_par_seuil"][s]
    L.append(f"| {s} | {mil(r)} | {'**oui**' if BIL[s]['boucle'] else '**NON**'} |")
AUTRES = CONS["rejets_variant_dans_genes_scores"]
nuls = [k for k, v in AUTRES.items() if v == 0]
non_nuls = {k: v for k, v in AUTRES.items() if v != 0}
L += ["", "Les deux autres rejets du script — position hors de la sequence reconstruite, "
          "colonne vide — "
          + ("sont **nuls sur ces donnees**. " if not non_nuls else
             f"ne sont pas tous nuls : "
             + ", ".join(f"« {k} » {mil(v)}" for k, v in non_nuls.items()) + ". ")
      + "Ils sont comptes quand meme : la regle « exclu et compte, jamais impute » doit "
        "etre tenue par le code, pas constatee apres coup, et un compteur a zero est une "
        "mesure, pas une absence."]
S.append(("le bilan d'exclusion au niveau du variant, et sa cloture", L))

# T10 : l'accord des deux voies, variant par variant
if ACC:
    L = ["| Score | Variants au score identique | Ecart max | Spearman | Kendall tau-b "
         "| Deplacement de rang median | 90e centile |",
         "|---|---:|---:|---:|---:|---:|---:|"]
    for cle, c in ACC["scores"].items():
        e, d = c["ecart_des_scores"], c["deplacement_de_rang"]
        DERIVES[f"n_variants_differents_{cle}"] = (ACC["n_variants"]
                                                  - e["n_identiques_au_bit_pres"])
        DERIVES[f"part_variants_identiques_{cle}"] = (
            100 * e["n_identiques_au_bit_pres"] / ACC["n_variants"])
        L.append(f"| {LIB.get(cle, cle)} | {mil(e['n_identiques_au_bit_pres'])} sur "
                 f"{mil(ACC['n_variants'])} | {n(e['maximum'], 4)} "
                 f"| {n(c['spearman_rho'])} | {n(c['kendall_tau_b'])} "
                 f"| {n(d['median'], 1)} | {n(d['centile_90'], 1)} |")
    cj = ACC["scores"]["cons_jsd"]
    lo = cj["ou_se_trouve_la_divergence"]
    DERIVES["n_genes_identiques_entre_voies"] = (
        lo["n_genes_comparables"] - lo["n_genes_portant_au_moins_un_variant_different"])
    L += ["", f"**Le resultat marquant n'est pas la correlation, c'est le nombre de "
              f"variants au score rigoureusement identique.** Sur la divergence de "
              f"Jensen-Shannon, "
              f"{mil(cj['ecart_des_scores']['n_identiques_au_bit_pres'])} des "
              f"{mil(ACC['n_variants'])} variants recoivent exactement la meme valeur par "
              f"les deux voies, soit "
              f"{n(DERIVES['part_variants_identiques_cons_jsd'], 1)} %.",
          "", "| | |", "|---|---:|"]
    L.append(f"| Genes comparables | {mil(lo['n_genes_comparables'])} |")
    L.append(f"| Genes ou **aucun** variant ne diverge "
             f"| **{mil(DERIVES['n_genes_identiques_entre_voies'])}** |")
    L.append(f"| Genes portant au moins un variant divergent "
             f"| {mil(lo['n_genes_portant_au_moins_un_variant_different'])} |")
    for g, k in lo["variants_differents_par_gene"].items():
        L.append(f"| &nbsp;&nbsp;dont `{g}` | {mil(k)} variants |")
    L.append(f"| Variants a profondeur de colonne identique entre les deux voies "
             f"| {mil(lo['n_variants_a_profondeur_de_colonne_identique'])} sur "
             f"{mil(ACC['n_variants'])} |")
    L.append(f"| Variants divergents dont la profondeur differe aussi "
             f"| {mil(lo['n_variants_differents_dont_la_profondeur_differe'])} sur "
             f"{mil(lo['n_variants_differents'])} |")
    L += ["", f"**La divergence n'est pas repartie, elle est portee par "
              f"{'un seul gene' if lo['n_genes_portant_au_moins_un_variant_different'] == 1 else mil(lo['n_genes_portant_au_moins_un_variant_different']) + ' genes'}"
              f"**, et la les deux voies n'ont pas construit la meme colonne : la "
              f"profondeur differe pour **tous** les variants divergents. "
              f"Ailleurs, les deux voies ne donnent pas des scores proches, elles donnent "
              f"le **meme** score a partir de la **meme** colonne. Aucune moyenne, et "
              f"aucune difference d'AUROC, ne pouvait montrer cela.",
          "", f"Ce constat se lit d'abord comme une **limite de la validation** : "
              f"comparer deux instruments la ou ils effectuent le meme calcul ne les "
              f"departage pas. Il reste que l'ecart existe la ou les colonnes different, "
              f"et qu'il peut etre grand : jusqu'a "
              f"{n(cj['ecart_des_scores']['maximum'], 4)} sur une etendue de "
              f"{n(cj['ecart_des_scores']['etendue_du_score'], 4)}, et un deplacement "
              f"allant jusqu'a {n(cj['deplacement_de_rang']['maximum'], 0)} rangs."]
    L += ["", f"Au point de fonctionnement pre-enregistre de l'analyse 05 — capturer "
              f"{n(100 * ACC['sensibilite_point_de_fonctionnement'], 0)} % des "
              f"pathogenes, la sensibilite dont la marge d'equivalence est derivee — "
              f"les deux voies se trompent-elles sur les MEMES variants ?",
          "", "| Score | Ensemble | Voie REST | Voie en masse | Communs "
              "| Attendus si independants | Rapport | Jaccard |",
          "|---|---|---:|---:|---:|---:|---:|---:|"]
    for cle, c in ACC["scores"].items():
        for quoi, titre in (("benins_a_relire", "benins a relire"),
                            ("pathogenes_manques", "pathogenes manques")):
            x = c[quoi]
            L.append(f"| {LIB.get(cle, cle)} | {titre} | {mil(x['n_voie_rest'])} "
                     f"| {mil(x['n_voie_en_masse'])} | {mil(x['n_communs'])} "
                     f"| {n(x['n_communs_attendus_si_independants'], 1)} "
                     f"| {n(x['rapport_observe_sur_attendu'], 2)} "
                     f"| {n(x['jaccard'], 3)} |")
    L += ["", "**Les deux voies se trompent sur les memes variants, et tres loin de ce "
              "qu'un tirage independant donnerait.** Pour les deux scores de position, "
              "les ensembles d'erreurs sont **identiques** : meme liste de benins a "
              "relire, meme liste de pathogenes manques. Pour la frequence du residu "
              "mutant ils different de quelques variants. Le rapport observe sur attendu "
              "est ce qui rend ce constat lisible : deux ensembles de cette taille dans "
              "cet univers se recouvriraient deja partiellement par hasard, et le "
              "recouvrement mesure est plusieurs fois superieur. Vu ce qui precede, ce "
              "n'est pas une surprise : des scores identiques produisent les memes "
              "erreurs.",
          "", "**Ce que cela ne dit pas, et il faut le dire ici.** Que deux instruments "
              "se trompent ensemble ne dit pas qu'ils ont raison : un recouvrement "
              "d'erreurs total est exactement ce qu'on attend de deux mesures de la meme "
              "quantite, qu'elle soit la bonne ou non. Ce resultat retire une "
              "inquietude — les deux voies ne sont pas deux instruments differents dont "
              "les AUROC coincideraient par compensation — il n'en valide aucune."]
    for x in ACC["ce_que_ca_ne_dit_pas"]:
        L += ["", f"— {x}"]
    S.append(("l'accord des deux voies d'alignement, variant par variant", L))

# T11 : les quantites par gene qui entrent dans l'intervalle de H2
if VARH2:
    v = VARH2
    L = ["| | |", "|---|---:|"]
    L.append(f"| AUROC de l'entropie de position, 650M | {n(v['auroc_pos_entropy_650M'])} |")
    L.append(f"| AUROC de l'entropie de position, 3B | {n(v['auroc_pos_entropy_3B'])} |")
    L.append(f"| Difference 3B − 650M | **{n(v['difference_3B_moins_650M'])}** |")
    L.append(f"| Ecart-type de grappe (jackknife par gene) | {n(v['ecart_type_de_grappe'])} |")
    L.append(f"| IC 95 % normal, depuis cette variance "
             f"| [{n(v['ic95_normal_depuis_la_variance_de_grappe'][0])} ; "
             f"{n(v['ic95_normal_depuis_la_variance_de_grappe'][1])}] |")
    L.append(f"| IC 95 % par percentiles du bootstrap, publie "
             f"| [{n(v['ic95_percentiles_du_bootstrap'][0])} ; "
             f"{n(v['ic95_percentiles_du_bootstrap'][1])}] |")
    L.append(f"| Largeur normal / largeur bootstrap "
             f"| {n(v['largeur_normal'])} / {n(v['largeur_bootstrap'])} |")
    L.append(f"| Genes decrits, un par ligne de `variances_genes_h2_07.csv` "
             f"| {mil(v['n_genes'])} |")
    di = v["difference_intra_gene"]
    L += ["", f"**La difference de H2 entre tailles se simplifie exactement.** "
              f"`cons_entropie` ne depend pas de la taille du modele, donc "
              f"(AUROC 3B − conservation) − (AUROC 650M − conservation) est la "
              f"difference des deux AUROC d'ESM-2, et rien d'autre. Le script le "
              f"**verifie** contre `ic_tailles07.json` a la precision machine et "
              f"s'arrete si l'egalite est fausse, au lieu de l'affirmer.",
          "", f"L'intervalle normal tire de la variance de grappe et l'intervalle par "
              f"percentiles "
              f"{'concluent la meme chose sur zero' if v['meme_conclusion_sur_zero'] else 'NE concluent PAS la meme chose sur zero'}"
              f", et leurs largeurs se tiennent. **Cet ecart mesure ce que "
              f"l'approximation normale coute ; il ne la valide pas.** L'AUROC compare "
              f"des variants de genes differents : elle n'est pas une somme sur les "
              f"genes, donc aucune statistique par gene ne redonne exactement "
              f"l'intervalle par percentiles. Ce qui devient reconstructible depuis "
              f"`results/` seuls est la variance de grappe et l'intervalle normal.",
          "", f"Les AUROC **intra-gene** sont dans le meme fichier, pour les "
              f"{mil(v['genes_a_deux_classes_intra'])} genes qui portent les deux "
              f"classes : le 3B fait mieux sur "
              f"{mil(di['n_genes_ou_le_3B_fait_mieux'])} d'entre eux, le 650M sur "
              f"{mil(di['n_genes_ou_le_650M_fait_mieux'])}, et "
              f"{mil(di['n_genes_ex_aequo'])} sont ex aequo, pour une difference moyenne "
              f"de {n(di['moyenne'])} et un ecart-type de {n(di['ecart_type'])}. "
              f"**Ces signes ne doivent pas etre lus comme un vote** : beaucoup de ces "
              f"AUROC portent sur quelques variants, aucun intervalle ne les accompagne, "
              f"et ce n'est pas la statistique sur laquelle le verdict repose."]
    if di["moyenne"] * v["difference_3B_moins_650M"] < 0:
        L += ["", f"**Et surtout, les deux lectures ne s'accordent meme pas sur le "
                  f"signe.** La difference moyenne intra-gene vaut {n(di['moyenne'])} "
                  f"— le 3B au-dessus — tandis que la difference des AUROC poolees vaut "
                  f"{n(v['difference_3B_moins_650M'])} — le 3B en dessous. Il n'y a la "
                  f"aucune contradiction : ce sont deux quantites differentes, et "
                  f"l'AUROC poolee classe aussi des variants de genes differents, ce "
                  f"qu'aucune AUROC intra-gene ne fait. C'est la demonstration la plus "
                  f"directe de ce que le tableau affirme plus haut — **aucune statistique "
                  f"par gene ne redonne la statistique poolee** — et la raison pour "
                  f"laquelle le verdict de H2 reste celui du bootstrap, pas celui d'un "
                  f"decompte de genes."]
    S.append(("ce qui entre dans l'intervalle de H2, par gene", L))

# T12 : l'accord des deux voies au plancher d'orthologues, et loin de lui
if PLA:
    G = PLA["groupes"]
    TITRES = {"plancher": "au plancher", "contraste": "loin du plancher"}
    L = ["| | " + " | ".join(f"groupe **{k}** ({TITRES.get(k, k)})" for k in G) + " |",
         "|---|" + "---:|" * len(G)]

    def ligne(libelle, f):
        L.append(f"| {libelle} | " + " | ".join(f(G[k]) for k in G) + " |")

    ligne("Genes selectionnes", lambda b: mil(b["bilan"]["n_genes_selectionnes"]))
    ligne("Orthologues retenus par la voie en masse",
          lambda b: f"{mil(b['orthologues_retenus_voie_en_masse']['min'])} a "
                    f"{mil(b['orthologues_retenus_voie_en_masse']['max'])}")
    ligne("Genes exclus par la voie REST", lambda b: mil(b["bilan"]["n_genes_exclus"]))
    ligne("Variants evalues par la voie en masse",
          lambda b: mil(b["bilan"]["n_variants_de_la_selection"]))
    ligne("Variants apparies entre les deux voies",
          lambda b: f"**{mil(b['bilan']['n_variants_apparies'])}**")
    ligne("dont profondeur de colonne identique",
          lambda b: mil(b["n_variants_a_profondeur_identique"]))
    for cle in ("cons_jsd", "cons_entropie", "cons_freq_mutant"):
        ligne(f"**{LIB[cle]}** — variants au score identique",
              lambda b, c=cle: f"**{mil(b['scores'][c]['n_variants_au_score_identique'])} "
                               f"sur {mil(b['bilan']['n_variants_apparies'])}** "
                               f"({n(100 * b['scores'][c]['part_variants_au_score_identique'], 1)} %)")
        ligne(f"&nbsp;&nbsp;genes sans aucune divergence",
              lambda b, c=cle: f"{mil(b['scores'][c]['n_genes_sans_aucune_divergence'])} "
                               f"sur {mil(b['scores'][c]['n_genes_apparies'])}")
        ligne(f"&nbsp;&nbsp;ecart maximal / etendue du score",
              lambda b, c=cle: f"{n(b['scores'][c]['ecart_maximum'], 4)} / "
                               f"{n(b['scores'][c]['etendue_du_score'], 4)}")
        ligne(f"&nbsp;&nbsp;Spearman",
              lambda b, c=cle: n(b["scores"][c]["spearman_rho"])
              if "spearman_rho" in b["scores"][c] else "non evaluable")
    bas, haut = G["plancher"]["scores"]["cons_jsd"], G["contraste"]["scores"]["cons_jsd"]
    DERIVES["part_identiques_plancher_jsd"] = 100 * bas["part_variants_au_score_identique"]
    DERIVES["part_identiques_contraste_jsd"] = 100 * haut["part_variants_au_score_identique"]
    for k, b in G.items():
        DERIVES[f"part_profondeur_identique_{k}"] = (
            100 * b["n_variants_a_profondeur_identique"]
            / b["bilan"]["n_variants_apparies"])
    # Combien de genes du perimetre sont dans le regime du groupe plancher : c'est
    # l'exposition reelle du resultat, et elle ne se lit pas dans le tableau ci-dessus.
    plafond = G["plancher"]["orthologues_retenus_voie_en_masse"]["max"]
    exposes = [g for g, k in zip(_genes_stats, ortho_par_gene) if k <= plafond]
    DERIVES["n_genes_du_perimetre_sous_le_plafond_du_groupe_plancher"] = len(exposes)
    DERIVES["part_genes_du_perimetre_sous_le_plafond_du_groupe_plancher"] = (
        100 * len(exposes) / len(_genes_stats))
    L += ["", f"**Combien de genes du perimetre sont dans ce regime ? On ne le sait pas, "
              f"et il faut le dire.** La bande effectivement mesuree — au plus autant "
              f"d'orthologues retenus que le plus fourni du groupe plancher — compte "
              f"{mil(DERIVES['n_genes_du_perimetre_sous_le_plafond_du_groupe_plancher'])} "
              f"genes, soit "
              f"{n(DERIVES['part_genes_du_perimetre_sous_le_plafond_du_groupe_plancher'], 1)} % "
              f"du perimetre. Ce n'est **ni** la part du perimetre touchee, **ni** une "
              f"borne : rien n'a ete mesure entre ce plafond et les "
              f"{mil(mini_panel)} orthologues du gene le moins fourni du panel, et c'est "
              f"la que vit l'essentiel du perimetre. L'accord peut s'y retablir "
              f"progressivement ou pas du tout ; ces deux groupes ne le disent pas. "
              f"A l'interieur meme de la bande mesuree, la divergence ne frappe qu'une "
              f"partie des genes.",
          "", "Au point de fonctionnement pre-enregistre, **pour les trois scores** — "
              "mesure **secondaire et grossiere**, le seuil a 90 % de sensibilite etant "
              "fixe par un seul variant. Une version anterieure de ce tableau n'affichait "
              "que la divergence de Jensen-Shannon, alors que le fichier porte les trois "
              "et que la section 11 du pre-enregistrement ne restreint pas cette mesure "
              "descriptive a un score : la restriction a `cons_jsd` declaree en section 12 "
              "ne porte que sur la **regle d'equivalence**. Le score omis etait le moins "
              "favorable a la phrase qui suit :",
          "", "| Groupe | Score | Benins a relire, voie REST | Voie en masse | Communs "
              "| Jaccard |",
          "|---|---|---:|---:|---:|---:|"]
    for k, b in G.items():
        for sc in ("cons_jsd", "cons_entropie", "cons_freq_mutant"):
            pf = b["scores"][sc]["point_de_fonctionnement"]
            if isinstance(pf, str):
                L.append(f"| **{k}** | {sc} | — | — | — | non evaluable |")
                continue
            L.append(f"| **{k}** | {sc} | {mil(pf['benins_a_relire_rest'])} "
                     f"| {mil(pf['benins_a_relire_en_masse'])} | {mil(pf['communs'])} "
                     f"| {n(pf['jaccard'], 3)} |")
    _pl = G["plancher"]["scores"]
    L += ["", f"Loin du plancher, les deux voies designent **exactement la meme liste** de "
              f"benins a relire. Au plancher, **le desaccord depend du score, et deux des "
              f"trois seulement vont dans le sens d'un desaccord lourd.** Sur la "
              f"divergence de Jensen-Shannon et sur l'entropie, les deux voies n'en "
              f"designent meme pas le meme nombre et moins de la moitie de l'union est "
              f"commune (Jaccard "
              f"{n(_pl['cons_jsd']['point_de_fonctionnement']['jaccard'], 3)} et "
              f"{n(_pl['cons_entropie']['point_de_fonctionnement']['jaccard'], 3)}). Sur "
              f"la frequence du mutant, au contraire, la voie en masse en designe "
              f"**plus** — "
              f"{mil(_pl['cons_freq_mutant']['point_de_fonctionnement']['benins_a_relire_en_masse'])} "
              f"contre "
              f"{mil(_pl['cons_freq_mutant']['point_de_fonctionnement']['benins_a_relire_rest'])} "
              f"— et pres des trois quarts de l'union sont communs (Jaccard "
              f"{n(_pl['cons_freq_mutant']['point_de_fonctionnement']['jaccard'], 3)}). "
              f"Ce chiffre est grossier et ne doit pas porter la conclusion — c'est la "
              f"part de variants au score identique, qui ne regarde aucune etiquette, qui "
              f"la porte — mais il montre que le desaccord a une consequence du cote ou il "
              f"se lit, **sur deux scores sur trois**.",
          "", "**Et ce que ce tableau ne contient pas.** La section 11 annonce « le "
              "recouvrement des erreurs au point de fonctionnement » sans la restreindre "
              "aux benins. Le tableau 10, loin du plancher, rend bien les deux ensembles "
              "d'erreurs — benins a relire **et** pathogenes manques. Ici les pathogenes "
              "manques ne sont ni affiches ni calcules : ils sont absents du fichier. "
              "C'est une lacune de la mesure, pas un choix de presentation, et elle est "
              "declaree plutot que passee sous silence.",
          "", f"Selection par **rang et non par bande** (QUESTION-07 section 11, commitee "
              f"avant le premier appel) : les {mil(PLA['n_par_groupe'])} genes aux plus "
              f"petit et plus grand nombres d'orthologues retenus portant au moins un "
              f"variant evalue, egalites departagees par le symbole. Aucune frontiere ne "
              f"pouvait donc etre deplacee apres avoir vu un resultat.",
          "", f"**La voie REST est reconstruite ici, et la reconstruction est verifiee et "
              f"non affirmee** : avant toute mesure, le script rejoue les "
              f"{mil(PLA['autotest_voie_rest']['n_variants_rejoues'])} variants du panel "
              f"depuis les caches REST deja sur disque et exige que les trois scores "
              f"**et** les profondeurs de colonne redonnent exactement la sortie publiee "
              f"de l'analyse 05. Au moindre ecart il s'arrete.",
          "", f"**La release est verifiee avant tout appel** : REST annonce "
              f"{PLA['provenance_rest']['releases'][0]}, celle des dumps et celle "
              f"interrogee par l'analyse 05. Une autre release aurait fait abandonner la "
              f"mesure — l'ecart entre voies n'aurait plus ete attribuable a la methode."]
    S.append(("l'accord des deux voies au plancher d'orthologues, et loin de lui", L))

# ---------------------------------------------------------------- T13 : convergence
if CNV is not None and BNC is not None:
    L = ["| bande | orthologues retenus | variants apparies | "
         "variants au score identique | Spearman | delta d'AUROC | "
         "IC de grappe, Bonferroni | equivalence atteignable ? | verdict |",
         "|---|---:|---:|---:|---:|---:|---|---|---|"]
    MOTS = {"equivalence": "**equivalentes**",
            "le premier apporte": "difference etablie (REST au-dessus)",
            "le second apporte": "difference etablie (voie en masse au-dessus)",
            "indetermine": "indetermine", "non evaluable": "non evaluable"}
    for nom, b in CNV["bandes"].items():
        d, r = b.get("descriptif") or {}, b.get("regle") or {}
        lo, hi = r.get("ic_normal_bonferroni", [None, None])
        bo = b["bornes_declarees"]
        borne = (f"{mil(bo[0])} a {mil(bo[1])}" if bo[1]
                 else f"{mil(bo[0])} et plus")
        att = r.get("equivalence_atteignable_a_delta_nul")
        L.append(
            f"| {nom} | {borne} | "
            f"{mil(d.get('n_variants_apparies', 0))} | "
            f"{mil(d.get('n_variants_au_score_identique', 0))} "
            f"({n(100 * d.get('part_variants_au_score_identique', 0), 1)} %) | "
            f"{n(d.get('spearman_rho'), 4) if d.get('spearman_rho') is not None else '—'} | "
            f"{n(r.get('delta'), 4) if r.get('delta') is not None else '—'} | "
            f"{('[' + n(lo, 4) + ' ; ' + n(hi, 4) + ']') if lo is not None else '—'} | "
            f"{'oui' if att else '**non**' if att is False else '—'} | "
            f"{MOTS.get(r.get('verdict'), r.get('verdict'))} |")

    # Toute quantite derivee affichee est persistee, jamais seulement calculee ici.
    DERIVES["elargissement_ic_bonferroni_pct"] = 100 * (
        CNV["z_bonferroni"] / CNV["z_non_corrige"] - 1)
    rep = CNV["reponse"]
    _ng = sorted({b["regle"]["n_genes"] for b in CNV["bandes"].values()})
    L += ["", f"**La reponse que la regle rend : {rep['lecture']}.** "
              f"Chaque bande part de {CNV['bandes']['B1']['n_genes_tires']} genes "
              f"**tires**, mais la mesure ne repose pas sur autant : la voie REST en "
              f"exclut un a deux par bande, si bien que les six bandes portent de "
              f"**{mil(_ng[0])} a {mil(_ng[-1])} genes**. Une version anterieure de ce "
              f"paragraphe ecrivait « chaque bande compte 60 genes tires » sans le dire, "
              f"la ou le tableau 12, pour la meme mesure, porte une ligne « genes exclus "
              f"par la voie REST ». Le detail des exclusions est dans "
              f"`convergence_voies07.json`, sous `bilan.genes_exclus` de chaque bande. "
              f"Le bilan au niveau variant de chacune boucle."]
    L += ["", "| bande | genes tires | genes retenus | variants apparies | pathogenes |",
          "|---|---:|---:|---:|---:|"]
    for _b, _v in CNV["bandes"].items():
        L.append(f"| {_b} | {mil(_v['n_genes_tires'])} | {mil(_v['regle']['n_genes'])} "
                 f"| {mil(_v['bilan']['n_variants_apparies'])} "
                 f"| {mil(_v['regle']['n_pathogenes'])} |")
    L += ["", "**La derniere colonne explique l'essentiel des largeurs d'intervalle, et "
              "elle manquait.** B1 ne compte que "
              f"{mil(CNV['bandes']['B1']['regle']['n_pathogenes'])} pathogenes pour "
              f"{mil(CNV['bandes']['B1']['bilan']['n_variants_apparies'])} variants "
              f"apparies, contre "
              f"{mil(CNV['bandes']['B4']['regle']['n_pathogenes'])} pour B4 : une AUROC "
              f"se paie en paires, et la colonne « variants apparies » seule ne le "
              f"laissait pas deviner."]
    inat = rep.get("bandes_ou_l_equivalence_etait_inatteignable") or []
    if inat:
        L += ["", f"**Et voici pourquoi ce seuil ne doit pas se lire comme l'endroit "
                  f"ou les deux voies deviennent equivalentes.** Une equivalence exige "
                  f"que l'ecart ET tout son intervalle tiennent dans la marge, donc "
                  f"que la demi-largeur de l'intervalle soit deja plus petite que la "
                  f"marge a elle seule : au-dela d'un ecart-type de grappe de "
                  f"**{n(CNV['ecart_type_de_grappe_maximal_pour_une_equivalence'], 4)}** "
                  f"— le plafond d'atteignabilite **de la grille a "
                  f"{CNV['n_bandes']} bandes**, corrige sur ces "
                  f"{CNV['n_bandes']} comparaisons —, "
                  f"aucune bande ne peut etre jugee equivalente, **quel que soit son "
                  f"ecart, meme nul**. Les bandes "
                  f"{', '.join(inat)} sont dans ce cas. Leur « indetermine » ne dit "
                  f"donc rien sur l'accord des deux voies : il dit que la bande n'a "
                  f"pas ete mesuree assez precisement pour trancher. **Le seuil rendu "
                  f"marque d'abord l'endroit ou la mesure devient assez fine**, et a "
                  f"60 genes par bande cette regle mesure autant la precision que "
                  f"l'accord. C'est la fragilite que le banc avait annoncee sous une "
                  f"autre forme en designant l'equivalence comme la branche menacee."]
        b4 = CNV["bandes"].get("B4", {}).get("regle") or {}
        b5 = CNV["bandes"].get("B5", {}).get("regle") or {}
        if b4.get("delta") is not None and b5.get("delta") is not None:
            L += ["", f"La comparaison des deux bandes qui encadrent le seuil le "
                      f"montre sans detour : B4 a un ecart de "
                      f"{n(b4['delta'], 4)} et B5 un ecart de {n(b5['delta'], 4)} — "
                      f"deux ecarts aussi proches de zero l'un que l'autre. Ce qui "
                      f"les separe n'est pas leur accord mais leur precision : "
                      f"l'ecart-type de grappe passe de "
                      f"{n(b4['ecart_type_de_grappe'], 4)} a "
                      f"{n(b5['ecart_type_de_grappe'], 4)}. **B4 n'a pas ete jugee "
                      f"non equivalente : elle n'a pas pu etre jugee.**"]
    L += ["", f"La marge n'est pas rechoisie : c'est celle de l'analyse 05, "
              f"**{n(CNV['marge_equivalence'], 4)}**, la meme que tous les verdicts du "
              f"depot. Les intervalles qui tranchent sont corriges par Bonferroni sur "
              f"{CNV['n_bandes']} bandes (z = {n(CNV['z_bonferroni'], 4)} au lieu de "
              f"{n(CNV['z_non_corrige'], 4)}, soit un intervalle elargi de "
              f"{n(DERIVES['elargissement_ic_bonferroni_pct'], 0)} %), parce "
              f"que la reponse retenue est la plus petite bande qui passe : c'est une "
              f"selection sur les donnees, et la taire rendrait l'intervalle trop "
              f"optimiste. Les intervalles non corriges sont dans "
              f"`convergence_voies07.json`."]

    bb = BNC["regles"][0]
    L += ["", f"**Ce que cette regle ne peut pas rendre, su d'avance.** Le banc d'essai "
              f"`13_banc_seuils07.py` a simule la regle avant que l'amendement ne soit "
              f"ecrit. Ses trois branches sont vivantes, mais son balayage borne ce "
              f"qu'elle pourra dire : la branche d'equivalence est **morte** tant que "
              f"les deux voies ne s'accordent pas sur la grande majorite des variants, "
              f"et la branche « difference etablie » reste faible partout — le balayage "
              f"chiffre par chiffre est dans `banc_seuils07.json`. A cette taille "
              f"d'echantillon, une difference "
              f"d'AUROC est trop peu sensible pour etre etablie meme quand les scores "
              f"par variant divergent grossierement. **Un verdict « indetermine » sur "
              f"une bande basse ne se lit donc jamais comme une equivalence** : c'est "
              f"pour cela que la mesure descriptive du tableau precedent, qui montre le "
              f"desaccord au plancher sans intervalle, est gardee a cote plutot que "
              f"remplacee."]

    rhos = {k: (v.get("descriptif") or {}).get("spearman_rho")
            for k, v in CNV["bandes"].items()}
    rhos = {k: v for k, v in rhos.items() if v is not None}
    if rhos:
        L += ["", "**Ce que la courbe descriptive montre, et dont il est interdit de "
                  "lire un seuil.** La concordance de rang des deux voies monte de "
                  "facon reguliere avec le nombre d'orthologues : "
                  + ", ".join(f"{k} {n(v, 4)}" for k, v in rhos.items())
                  + ". Aucune rupture n'y apparait — les deux voies se rapprochent "
                    "progressivement, ce qui est precisement pourquoi un seuil net "
                    "serait un artefact du decoupage en bandes."]
    ident = {k: (v.get("descriptif") or {}).get("part_variants_au_score_identique")
             for k, v in CNV["bandes"].items()}
    ident = {k: v for k, v in ident.items() if v is not None}
    if ident:
        L += ["", "La part de variants au score **rigoureusement identique**, elle, "
                  "n'est pas monotone : "
                  + ", ".join(f"{k} {n(100 * v, 1)} %" for k, v in ident.items())
                  + ". Une bande peut donc mieux concorder en rang tout en ayant "
                    "moins de scores exactement egaux. Ces parts ne tranchent rien, "
                    "et la section 12 du pre-enregistrement interdit d'y lire un "
                    "seuil."]
    S.append(("a partir de quelle bande d'orthologues les deux voies se rejoignent", L))

# ------------------------------------------- T14 : recensement des bandes B2 a B4
if REC is not None:
    L = ["| bande | orthologues retenus | genes pris | variants apparies | "
         "score identique | profondeur identique | genes sans divergence / apparies | "
         "Spearman | ecart maximum |",
         "|---|---:|---|---:|---:|---:|---:|---:|---:|"]
    for nom, b in REC["bandes"].items():
        r = b["recensement"]
        bo = b["bornes_declarees"]
        pris = (f"**{mil(b['n_genes_pris'])}, toute la bande**"
                if b["recensement_complet"]
                else f"{mil(b['n_genes_pris'])} tires sur "
                     f"{mil(b['n_genes_eligibles_dans_la_bande'])}")
        L.append(
            f"| {nom} | {mil(bo[0])} a {mil(bo[1])} | {pris} | "
            f"{mil(r['n_variants_apparies'])} | "
            f"{mil(r['n_variants_au_score_identique'])} "
            f"({n(100 * r['part_variants_au_score_identique'], 1)} %) | "
            f"{n(100 * r['part_variants_a_profondeur_identique'], 1)} % | "
            # Le pourcentage se rapporte aux genes APPARIES, qui sont moins nombreux que
            # les genes PRIS de la meme ligne : un lecteur qui refaisait la division avec
            # le nombre de sa ligne tombait a cote. Le denominateur est donc dans la
            # cellule, et la colonne dit lequel c'est.
            f"{mil(r['n_genes_sans_aucune_divergence'])} sur "
            f"{mil(r['n_genes_apparies'])} "
            f"({n(100 * r['part_genes_sans_aucune_divergence'], 1)} %) | "
            f"{n(r['spearman_rho'], 4)} | {n(r['ecart_maximum'], 4)} |")

    L += ["", f"**Pour B2 et B3, ce ne sont pas des estimations : ce sont les comptes "
              f"complets de la bande.** Tous les genes eligibles y sont pris — "
              f"{mil(REC['bandes']['B2']['n_genes_eligibles_dans_la_bande'])} et "
              f"{mil(REC['bandes']['B3']['n_genes_eligibles_dans_la_bande'])} —, un "
              f"gene etant eligible s'il porte au moins un variant evalue a la "
              f"profondeur {mil(REC['profondeur'])}. B4 reste un tirage de "
              f"{mil(REC['bandes']['B4']['n_genes_pris'])} genes sur "
              f"{mil(REC['bandes']['B4']['n_genes_eligibles_dans_la_bande'])}. Le "
              f"bilan au niveau variant de chaque bande boucle, et les genes exclus "
              f"sont listes dans `exclus_recensement07.csv`."]

    if CNV is not None:
        a12 = {k: (v.get("descriptif") or {}).get("part_variants_au_score_identique")
               for k, v in CNV["bandes"].items()}
        L += ["", f"**Et le recensement corrige la courbe de la section precedente, "
                  f"assez pour en inverser l'ordre.** Sur 60 genes tires, la part de "
                  f"variants au score identique se lisait "
                  f"{n(100 * a12['B2'], 1)} % en B2, {n(100 * a12['B3'], 1)} % en B3 "
                  f"et {n(100 * a12['B4'], 1)} % en B4. Recensee, elle vaut "
                  f"{n(100 * REC['bandes']['B2']['recensement']['part_variants_au_score_identique'], 1)} %, "
                  f"{n(100 * REC['bandes']['B3']['recensement']['part_variants_au_score_identique'], 1)} % "
                  f"et "
                  f"{n(100 * REC['bandes']['B4']['recensement']['part_variants_au_score_identique'], 1)} %. "
                  f"L'ecart va **dans les deux sens** et atteint dix points sur B3, la "
                  f"seule des trois bandes a les depasser : les deux autres se deplacent "
                  f"vers le haut de moins de dix points. B3 passait "
                  f"pour mieux accordee que B2, elle l'est moins. **Un tirage de 60 "
                  f"genes ne suffisait pas a ordonner ces bandes.** Les chiffres du "
                  f"tableau precedent restent ceux qui ont ete pre-enregistres pour "
                  f"B1, B5 et B6, qui n'ont pas ete recensees."]
    S.append(("recensement des bandes intermediaires", L))

# ------------------------------- grandeurs derivees de la loi d'echelle, persistees
# Le pre-enregistrement n'arbitre pas entre les deux agregations des replicats. Tout ce
# que la prose du tableau 15 avance sur la seconde est donc calcule ici et ECRIT dans
# results/, pour qu'un lecteur le retrouve a sa cle au lieu de l'accepter sur parole.
if REC is not None:
    from math import sqrt as _sqrt
    from statistics import median as _median

    for _nom, _b in REC["bandes"].items():
        _pts = _b["loi_d_echelle"]["points"]
        _ser = []
        for _pt in _pts:
            _v = _pt["se_median"] * _sqrt(_pt["K"])
            DERIVES[f"se_median_fois_racine_K_{_nom}_{_pt['K']}"] = _v
            _ser.append(_v)
        _med = _median(_ser)
        DERIVES[f"ecart_relatif_max_a_la_constante_median_{_nom}"] = max(
            abs(x - _med) / _med for x in _ser)
        DERIVES[f"rapport_dernier_sur_premier_median_{_nom}"] = _ser[-1] / _ser[0]
        DERIVES[f"serie_median_monotone_croissante_{_nom}"] = all(
            _ser[i] <= _ser[i + 1] for i in range(len(_ser) - 1))
        DERIVES[f"serie_moyen_monotone_croissante_{_nom}"] = all(
            _pts[i]["se_fois_racine_K"] <= _pts[i + 1]["se_fois_racine_K"]
            for i in range(len(_pts) - 1))

# --------------------------------------------- T15 : la loi d'echelle de precision
if REC is not None:
    # Chaque point porte DEUX agregations des replicats, se_moyen et se_median, et le
    # pre-enregistrement (section 13) n'arbitre pas entre elles. Publier la seule qui
    # soutient la phrase serait un choix d'estimateur fait sur son resultat : les deux
    # sont donc affichees, et la phrase est rendue sur les deux. Le nombre de replicats
    # est affiche aussi, parce que la derniere ligne de chaque bande n'en a qu'un -- la
    # bande entiere n'admet pas de sous-echantillon -- et c'est elle qui ancre la loi.
    L = ["| bande | genes | replicats | ecart-type de grappe (moyenne) "
         "| x racine(genes) | ecart-type de grappe (mediane) | x racine(genes) |",
         "|---|---:|---:|---:|---:|---:|---:|"]
    for nom, b in REC["bandes"].items():
        for pt in b["loi_d_echelle"]["points"]:
            L.append(f"| {nom} | {mil(pt['K'])} | {mil(pt['n_replicats'])} "
                     f"| {n(pt['se_moyen'], 5)} | {n(pt['se_fois_racine_K'], 5)} "
                     f"| {n(pt['se_median'], 5)} "
                     f"| {n(DERIVES['se_median_fois_racine_K_' + nom + '_' + str(pt['K'])], 5)} |")

    def _ec(nom, cle="ecart_relatif_max_a_la_constante"):
        if cle.endswith("constante"):
            return n(100 * REC["bandes"][nom]["loi_d_echelle"][cle], 1)
        return n(100 * DERIVES[f"{cle}_{nom}"], 1)

    L += ["", f"**Les deux colonnes « x racine(genes) » sont tout le tableau.** Si la "
              f"precision s'achete en ajoutant des genes au rythme attendu, elles sont "
              f"constantes d'une ligne a l'autre d'une meme bande. **Elles ne le sont "
              f"ni l'une ni l'autre, et elles ne s'ecartent pas de la meme facon.** Sur "
              f"la moyenne des replicats, l'ecart relatif maximal a la mediane de la "
              f"colonne vaut {_ec('B3')} % sur B3, {_ec('B4')} % sur B4 et "
              f"{_ec('B2')} % sur B2 ; sur la mediane des replicats, "
              f"{_ec('B3', 'ecart_relatif_max_a_la_constante_median')} % sur B3, "
              f"{_ec('B4', 'ecart_relatif_max_a_la_constante_median')} % sur B4 et "
              f"{_ec('B2', 'ecart_relatif_max_a_la_constante_median')} % sur B2. "
              f"**La bande qui parait la plus reguliere change avec l'estimateur** : "
              f"B3 sur la moyenne, B2 sur la mediane. Aucune des deux agregations n'est "
              f"arbitree par la section 13 du pre-enregistrement, et choisir celle qui "
              f"donne le plus petit ecart reviendrait a choisir un estimateur sur son "
              f"resultat. Les deux sont donc publiees, et ce paragraphe est rendu sur "
              f"les deux."]

    L += ["", f"**Ce que cette mesure tranche, et ce qu'elle ne tranche pas.** La "
              f"section 13 demandait si `se x racine(K)` « se stabilise enfin ou "
              f"continue de monter ». La reponse honnete est **ni l'un ni l'autre, et "
              f"cette mesure ne tranche pas**. Elle ne monte pas regulierement : la "
              f"serie n'est croissante d'un bout a l'autre dans aucune des trois bandes, "
              f"sur aucun des deux estimateurs. Mais elle ne se stabilise pas non plus : "
              f"sur la mediane des replicats, le dernier point se tient "
              f"**{n(DERIVES['rapport_dernier_sur_premier_median_B2'], 2)} fois** "
              f"au-dessus du premier sur B2, "
              f"**{n(DERIVES['rapport_dernier_sur_premier_median_B3'], 2)} fois** "
              f"sur B3 et "
              f"**{n(DERIVES['rapport_dernier_sur_premier_median_B4'], 2)} fois** "
              f"sur B4. Une version anterieure de ce paragraphe concluait « aucune des "
              f"trois bandes ne montre la tendance montante » : c'etait trop dire, et "
              f"dans le sens de la these. La sonde preliminaire ne depassait pas "
              f"59 genes et lisait une tendance dans du bruit — cela reste etabli, la "
              f"section 14 le consigne. Ce qui ne l'est pas, c'est la conclusion "
              f"inverse. **Rien ici ne depend de cette lecture** : la section 13 declare "
              f"explicitement qu'aucun seuil n'est pre-enregistre et qu'aucun verdict "
              f"n'en depend, et l'extrapolation ci-dessous est conduite sur la moyenne, "
              f"l'estimateur declare, en le disant."]

    L += ["", f"**Ce que cela change pour les bandes basses, et ce que cela ne change "
              f"pas.** La loi etant connue, le nombre de genes qu'il faudrait pour "
              f"que l'ecart-type de grappe passe sous le plafond d'atteignabilite "
              f"**du recensement**, soit "
              f"**{n(REC['ecart_type_de_grappe_maximal_pour_une_equivalence'], 4)}** "
              f"— **et non le "
              f"{n(CNV['ecart_type_de_grappe_maximal_pour_une_equivalence'], 4)} de la "
              f"section precedente** : le recensement ne porte que sur trois bandes, "
              f"la correction de Bonferroni s'y fait donc sur trois comparaisons et non "
              f"sur {CNV['n_bandes']}, ce qui donne z = "
              f"{n(REC['z_bonferroni'], 4)} au lieu de {n(CNV['z_bonferroni'], 4)} et "
              f"releve le plafond. Les deux valeurs sont justes, chacune pour son "
              f"perimetre ; reporter la premiere sur les extrapolations ci-dessous "
              f"donnerait des effectifs plus grands et faux. Une version anterieure de "
              f"ce rapport appelait les deux « le plafond d'atteignabilite » sans les "
              f"distinguer — "
              f"se deduit, par extrapolation declaree : il en faudrait "
              f"**{mil(REC['bandes']['B2']['loi_d_echelle']['n_genes_pour_atteindre_le_plafond'])}** "
              f"pour B2, qui n'en compte que "
              f"{mil(REC['bandes']['B2']['n_genes_eligibles_dans_la_bande'])}, et "
              f"**{mil(REC['bandes']['B3']['loi_d_echelle']['n_genes_pour_atteindre_le_plafond'])}** "
              f"pour B3, qui n'en compte que "
              f"{mil(REC['bandes']['B3']['n_genes_eligibles_dans_la_bande'])}. Les deux "
              f"effectifs de comparaison sont les genes **eligibles** ; la loi, elle, est "
              f"calee sur les genes **apparies**, un peu moins nombreux "
              f"({mil(REC['bandes']['B2']['recensement']['n_genes_apparies'])} et "
              f"{mil(REC['bandes']['B3']['recensement']['n_genes_apparies'])}), ce qui "
              f"rend la conclusion un peu plus ferme et non moins. **Ces "
              f"deux bandes ne peuvent donc pas etre tranchees, meme recensees en "
              f"entier : la bande s'epuise avant que la precision ne suffise.** "
              f"L'indecidabilite de B2 et B3 est ainsi confirmee, mais sa raison "
              f"change — ce n'est pas que la precision refuse de s'acheter, c'est que "
              f"la bande ne contient pas assez de genes pour l'acheter. B4, elle, en "
              f"aurait eu besoin de "
              f"{mil(REC['bandes']['B4']['loi_d_echelle']['n_genes_pour_atteindre_le_plafond'])} "
              f"et en compte "
              f"{mil(REC['bandes']['B4']['n_genes_eligibles_dans_la_bande'])}."]

    rg = {k: v["regle_pour_continuite"] for k, v in REC["bandes"].items()}
    L += ["", f"**La regle d'equivalence, publiee pour continuite et non comme mesure "
              f"primaire.** La section 13 l'a abandonnee comme primaire AVANT cette "
              f"mesure, sur la foi de la sonde erronee et du refus du banc qui en "
              f"decoulait. Appliquee ici, elle rend « indetermine » sur B2 (ecart "
              f"{n(rg['B2']['delta'], 4)}, ecart-type {n(rg['B2']['se'], 4)}) et sur "
              f"B3 ({n(rg['B3']['delta'], 4)} et {n(rg['B3']['se'], 4)}), les deux "
              f"restant au-dessus du plafond d'atteignabilite, et **equivalence** sur "
              f"B4, ou l'ecart vaut {n(rg['B4']['delta'], 4)} pour un ecart-type de "
              f"{n(rg['B4']['se'], 4)} et un intervalle de Bonferroni de "
              f"[{n(rg['B4']['ic_normal_bonferroni'][0], 4)} ; "
              f"{n(rg['B4']['ic_normal_bonferroni'][1], 4)}] — cette fois entierement "
              f"dans la marge, et pour une bande ou l'equivalence etait bel et bien "
              f"atteignable. **Ce statut n'est pas releve retroactivement parce que le "
              f"resultat s'avere favorable** : un pre-enregistrement s'ecrit avant la "
              f"mesure, et le relever apres coup reviendrait a choisir la regle sur "
              f"ses resultats. Le resultat est publie, son statut reste celui qui "
              f"avait ete declare, et l'erreur qui a conduit a ce statut est "
              f"consignee. **Les « indetermine » de B2 et B3 ne valent toujours pas "
              f"accord des deux voies.**"]
    S.append(("la precision s'achete-t-elle en ajoutant des genes", L))


out = ["<!-- Genere par scripts/06_tables07.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables07.md").write_text("\n".join(out) + "\n", encoding="utf-8")
(RESULTS / "derives_tables07.json").write_text(
    json.dumps(DERIVES, indent=2, ensure_ascii=False), encoding="utf-8")


# ----------------------------------------------- le manifeste des nombres affiches
def _cle_num(v):
    """Normalise a 12 chiffres significatifs.

    Une fraction affichee en pourcentage passe par v * 100, et (v * 100) / 100 ne
    redonne pas toujours v au bit pres en binaire. Comparer les valeurs brutes faisait
    donc echouer la resolution de nombres pourtant persistes. On compare des valeurs
    normalisees, des deux cotes.
    """
    return float(f"{float(v):.12g}")


def _index_resultats():
    """Toutes les valeurs numeriques de results/*.json, avec le chemin de leur cle."""
    idx = {}

    def visite(o, fichier, chemin):
        if isinstance(o, bool):
            return
        if isinstance(o, (int, float)):
            # Le chemin est une LISTE de segments, jamais une chaine jointe par des
            # points : des cles de provenance07_dumps.json contiennent elles-memes des
            # points (« Compara.116.protein_default.aln.emf.gz »), et un chemin joint
            # serait alors impossible a reparcourir.
            idx.setdefault(_cle_num(o), []).append([fichier, list(chemin)])
        elif isinstance(o, str) and o.isdigit():
            idx.setdefault(_cle_num(o), []).append([fichier, list(chemin)])
        elif isinstance(o, dict):
            for k, v in o.items():
                visite(v, fichier, chemin + [str(k)])
        elif isinstance(o, list):
            for i, v in enumerate(o):
                visite(v, fichier, chemin + [str(i)])

    for f in sorted(RESULTS.glob("*.json")):
        # Le manifeste est EXCLU de son propre index. L'y laisser rendrait
        # l'ensemble accepte auto-referentiel : un rendu deja enregistre une fois se
        # retrouverait « sous une cle » — celle du manifeste — et se justifierait
        # tout seul au tour suivant. Un garde-fou qui se nourrit de sa propre sortie
        # ne verifie plus rien.
        if f.name == "manifeste_nombres07.json":
            continue
        visite(json.loads(f.read_text(encoding="utf-8")), f.name, [])
    return idx


IDX = _index_resultats()
# Les seules transformations declarees : une fraction ecrite en pourcentage, et rien
# d'autre. Toute autre arithmetique faite dans une f-string rendrait le nombre
# introuvable, et c'est voulu : la quantite derivee doit etre persistee dans DERIVES.
TRANSFORMS = (("tel quel", lambda v: v), ("pourcentage d'une fraction",
                                          lambda v: v / 100))

manifeste, orphelins = {}, []
for rendu, entrees in sorted(_RENDUS.items()):
    trouve = None
    for valeur, mise_en_forme in sorted(entrees):
        for nom_t, f_t in TRANSFORMS:
            cand = _cle_num(f_t(valeur))
            if cand in IDX:
                trouve = {"valeur_persistee": cand, "transformation": nom_t,
                          "mise_en_forme": mise_en_forme,
                          "cles": IDX[cand][:4], "n_cles": len(IDX[cand])}
                break
        if trouve:
            break
    if trouve:
        manifeste[rendu] = trouve
    else:
        orphelins.append((rendu, sorted(v for v, _ in entrees)))

if orphelins:
    print(f"ARRET : {len(orphelins)} nombre(s) affiche(s) par les tableaux ne se "
          f"retrouvent sous AUCUNE cle de results/*.json. Une quantite derivee "
          f"affichee doit etre persistee, pas seulement calculee dans une f-string :")
    for rendu, valeurs in orphelins[:40]:
        print(f"  « {rendu} »  (valeur {valeurs})")
    sys.exit(1)

import hashlib  # noqa: E402

(RESULTS / "manifeste_nombres07.json").write_text(json.dumps({
    "a_quoi_ca_sert":
        "registre des nombres affiches par les tableaux, chacun rattache a la cle de "
        "results/*.json dont il est la mise en forme. 07_verifie_rapport07.py s'en sert "
        "comme ensemble de formes acceptees, a la place d'une recherche de suite de "
        "chiffres dans tous les resultats : c'est la difference entre « ce nombre existe "
        "quelque part » et « ce nombre vient de cette cle ».",
    "empreinte_tables07_md": hashlib.sha256(
        (RESULTS / "tables07.md").read_bytes()).hexdigest(),
    "n_rendus": len(manifeste),
    "transformations_declarees": [t[0] for t in TRANSFORMS],
    "rendus": manifeste,
}, indent=1, ensure_ascii=True), encoding="utf-8")

print(f"results/tables07.md ({len(S)} tableaux)")
print(f"results/manifeste_nombres07.json ({len(manifeste)} nombres affiches, "
      f"tous rattaches a une cle)")
