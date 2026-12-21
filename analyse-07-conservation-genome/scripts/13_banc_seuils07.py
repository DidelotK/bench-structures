"""Banc d'essai de la regle d'equivalence par bande d'orthologues, AVANT amendement.

POURQUOI CE SCRIPT EXISTE ICI
=============================
La machinerie (Loi, Regle, examine, PLANCHER_BRANCHE) est recopiee de
`../horloges-vieillissement/scripts/banc_seuils.py`, ou elle a ete ecrite pour
l'analyse 04 de l'autre depot. Elle y a retrouve trois hypotheses sur quatre avec
une branche de verdict qui ne pouvait pratiquement jamais se declencher, fixee de
bonne foi avant toute donnee.

La question « a partir de combien d'orthologues les deux voies d'alignement se
rejoignent-elles ? » n'est PAS descriptive : c'est une regle de decision par
bande, avec des branches, et c'est exactement la forme qui porte ce defaut. Le
banc tourne donc avant que l'amendement ne soit commite, et son verdict decide si
une regle est declaree ou si la mesure reste descriptive.

CE QUE LE BANC NE DIT PAS
=========================
Ni si la regle est interessante, ni si son comparateur a un sens. Un banc vert
atteste qu'aucune branche n'est morte, et rien d'autre.
"""
import hashlib
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.stats import norm, rankdata

RACINE = Path(__file__).resolve().parents[1]
RESULTS = RACINE / "results"

# --- Machinerie recopiee de banc_seuils.py (analyse 04), sans modification ---
PLANCHER_BRANCHE = 0.01
N_TIRAGES = 200_000


@dataclass
class Loi:
    tirage: Callable[[np.random.Generator, int], np.ndarray]
    source: str
    anteriorite: str  # "anterieure" | "non_sourcee" | "posterieure"
    large: tuple[float, float] | None = None


@dataclass
class Regle:
    nom: str
    enonce: str
    lois: dict[str, Loi]
    verdict: Callable[[dict[str, np.ndarray]], np.ndarray]
    branches: tuple[str, ...] = ("atteinte", "rejetee", "indeterminee")
    balayage: tuple[str, np.ndarray] | None = None
    notes: list[str] = field(default_factory=list)
    # Une regle que le banc a REFUSEE et qui, pour cette raison, n'est portee par
    # aucun pre-enregistrement. Le banc la garde comme trace du refus : c'est la
    # reparation qu'il exige - « reecrire la regle, ou y renoncer et le dire » -, et
    # non un contournement. Elle ne fait donc pas echouer le banc, mais son etat de
    # branche reste imprime tel quel.
    renoncee_suite_a_ce_banc: bool = False


def _tire(lois, rng, n, large):
    out = {}
    for nom, loi in lois.items():
        if large:
            if loi.large is None:
                raise ValueError(
                    f"ARRET : le parametre '{nom}' n'a pas de bornes larges, donc "
                    f"l'atteignabilite logique ne peut pas etre testee. Un "
                    f"garde-fou qui ne peut pas verifier echoue, il ne passe pas.")
            bas, haut = loi.large
            out[nom] = rng.uniform(bas, haut, n)
        else:
            out[nom] = loi.tirage(rng, n)
    return out


def frequences(regle, rng, n, large=False):
    v = np.asarray(regle.verdict(_tire(regle.lois, rng, n, large)))
    inconnues = set(np.unique(v)) - set(regle.branches)
    if inconnues:
        sys.exit(f"ARRET : la regle '{regle.nom}' a rendu des verdicts hors de ses "
                 f"branches declarees : {sorted(inconnues)}.")
    return {b: float(np.mean(v == b)) for b in regle.branches}


def ou_meurt(regle, rng):
    if regle.balayage is None:
        return []
    nom, valeurs = regle.balayage
    lignes = []
    for val in valeurs:
        lois = dict(regle.lois)
        lois[nom] = Loi(tirage=lambda r, n, _v=val: np.full(n, _v),
                        source="balaye par le banc", anteriorite="non_sourcee",
                        large=regle.lois[nom].large)
        f = frequences(Regle(regle.nom, regle.enonce, lois, regle.verdict,
                             regle.branches), rng, 20_000)
        vivantes = [b for b, x in f.items() if x >= PLANCHER_BRANCHE]
        lignes.append(f"    {nom} = {val:<8.4g} -> vivantes : "
                      f"{', '.join(vivantes) if vivantes else 'AUCUNE'}"
                      f"   (atteinte {f['atteinte']:.4f}, rejetee {f['rejetee']:.4f})")
    return lignes


def examine(regle, graine):
    rng = np.random.default_rng(graine)
    f = frequences(regle, rng, N_TIRAGES)
    fl = frequences(regle, np.random.default_rng(graine + 1), N_TIRAGES, large=True)
    etats = {}
    for b in regle.branches:
        if f[b] >= PLANCHER_BRANCHE:
            etats[b] = "vivante"
        elif fl[b] >= PLANCHER_BRANCHE or fl[b] > 0:
            etats[b] = "morte_en_pratique"
        else:
            etats[b] = "impossible"
    return {
        "nom": regle.nom, "enonce": regle.enonce,
        "frequences_sous_les_lois_declarees": f,
        "frequences_en_balayage_large": fl,
        "etat_des_branches": etats,
        "lois": {n: {"source": l.source, "anteriorite": l.anteriorite}
                 for n, l in regle.lois.items()},
        "lois_non_anterieures": sorted(
            n for n, l in regle.lois.items() if l.anteriorite != "anterieure"),
        "notes": regle.notes,
        "verdict_du_banc": ("passe" if all(e == "vivante" for e in etats.values())
                            else "echoue"),
        "renoncee_suite_a_ce_banc": regle.renoncee_suite_a_ce_banc,
        "ou_meurt": ou_meurt(regle, np.random.default_rng(graine + 2)),
    }


# --- Constantes de l'analyse 07, lues et non recopiees ---
# La meme marge que tous les verdicts du depot, lue a la meme source que
# 04_evaluate07.py : elle n'est PAS rechoisie ici.
MARGE = json.loads((RACINE.parent / "analyse-05-conservation-orthologues" /
                    "results" / "comparaison05.json").read_text(
                        encoding="utf-8"))["marge_equivalence"]
N_BANDES = 6
Z_BONF = float(norm.ppf(1 - 0.025 / N_BANDES))
Z_NU = float(norm.ppf(0.975))

# Mesures DEJA COMMITEES (5d2ae08) qui sourcent les lois ci-dessous.
ACC = json.loads((RESULTS / "accord_plancher07.json").read_text(encoding="utf-8"))
Q_PLANCHER = ACC["groupes"]["plancher"]["scores"]["cons_jsd"][
    "part_variants_au_score_identique"]
Q_CONTRASTE = ACC["groupes"]["contraste"]["scores"]["cons_jsd"][
    "part_variants_au_score_identique"]
# Dispersion sondee avant l'amendement, et DECLAREE comme telle : seul l'ecart-type
# de grappe a ete regarde, jamais le delta ni ses bornes. Le verdict depend des
# deux ; connaitre la seule dispersion ne revele donc aucun verdict.
SE_PLANCHER, SE_CONTRASTE = 0.02207, 0.00416


def _se_de_q(q):
    """Interpole l'ecart-type de grappe entre les deux points sondes, en log."""
    t = (np.clip(q, Q_PLANCHER, Q_CONTRASTE) - Q_PLANCHER) / (Q_CONTRASTE - Q_PLANCHER)
    return np.exp(np.log(SE_PLANCHER) + t * (np.log(SE_CONTRASTE) - np.log(SE_PLANCHER)))


def _auroc(scores, y):
    """AUROC par rangs, sur un lot de colonnes."""
    r = rankdata(scores, axis=0)
    npos = y.sum()
    nneg = len(y) - npos
    return (r[y == 1].sum(axis=0) - npos * (npos + 1) / 2) / (npos * nneg)


def _table_delta(graine, n_par_q=4000):
    """Loi DERIVEE du delta d'AUROC, par simulation, pour une grille de q.

    Modele de perturbation declare et CONSERVATEUR : un variant divergent recoit
    un score sans rapport avec celui de l'autre voie. C'est l'hypothese qui donne
    le plus grand delta a q donne ; elle majore donc la branche de rejet et
    minore la branche d'equivalence. Les q viennent des mesures commitees, le
    modele de perturbation est une hypothese, et le banc l'imprime.
    """
    rng = np.random.default_rng(graine)
    qs = np.linspace(0.40, 1.00, 13)
    table = {}
    for q in qs:
        n, K = 300, 60
        prev = 0.15
        y = np.zeros(n, dtype=int)
        y[rng.choice(n, max(2, int(n * prev)), replace=False)] = 1
        a = rng.random((n, n_par_q))
        b = a.copy()
        # Les variants pathogenes sont un peu mieux classes : sinon l'AUROC est a
        # 0,5 et la difference de deux AUROC a 0,5 est artificiellement petite.
        a[y == 1] += 0.35
        b[y == 1] += 0.35
        masque = rng.random((n, n_par_q)) > q
        b[masque] = rng.random(int(masque.sum()))
        b[(y == 1)[:, None] & masque] += 0.35
        table[round(float(q), 4)] = _auroc(a, y) - _auroc(b, y)
    return qs, table


def _regle_07(graine):
    qs, table = _table_delta(graine)
    cles = np.array(sorted(table))
    # Quantiles pre-tries : delta sachant q se lit par interpolation de quantile,
    # ce qui rend la dependance EXPLICITE dans le verdict.
    #
    # Une version precedente de ce script tirait delta via un etat mutable partage
    # entre les deux lois. Le balayage, qui REMPLACE la loi de q, laissait alors
    # delta tire sous l'ancienne loi de q : les lignes de balayage ne mesuraient
    # pas ce qu'elles annoncaient. Un banc dont le balayage ment est precisement
    # un garde-fou qui passe quand il ne peut pas verifier.
    quant = {k: np.sort(v) for k, v in table.items()}
    mat = np.stack([quant[float(k)] for k in cles])

    def delta_sachant(q, u):
        i = np.clip(np.searchsorted(cles, q), 0, len(cles) - 1)
        j = np.clip((u * (mat.shape[1] - 1)).astype(int), 0, mat.shape[1] - 1)
        return mat[i, j]

    def verdict(d):
        q = d["q"]
        delta = delta_sachant(q, d["u_delta"])
        se = _se_de_q(q) * d["facteur_se"]
        bas, haut = delta - Z_BONF * se, delta + Z_BONF * se
        equivalence = (bas >= -MARGE) & (haut <= MARGE)
        difference = (bas > MARGE) | (haut < -MARGE)
        return np.where(equivalence, "atteinte",
                        np.where(difference, "rejetee", "indeterminee"))

    return Regle(
        nom="EQ(bande)",
        enonce=(f"par bande d'orthologues : IC de grappe Bonferroni "
                f"(z = {Z_BONF:.4f} pour {N_BANDES} bandes) du delta d'AUROC entre "
                f"les deux voies, contre la marge pre-enregistree +-{MARGE:.6f} ; "
                f"IC entierement dans la marge -> equivalence, IC entierement hors "
                f"de la marge -> difference etablie, sinon indeterminee"),
        lois={
            "q": Loi(lambda g, n: g.uniform(0.40, 1.00, n),
                     f"part de variants au score identique dans une bande. Les deux "
                     f"points connus sont mesures et commites (5d2ae08) : "
                     f"{Q_PLANCHER:.4f} au plancher, {Q_CONTRASTE:.4f} au contraste. "
                     f"Tire uniforme sur [0,40 ; 1,00], elargi sous le plancher car "
                     f"rien n'interdit qu'une bande intermediaire fasse pire.",
                     "anterieure", (0.0, 1.0)),
            "u_delta": Loi(lambda g, n: g.uniform(0.0, 1.0, n),
                           "quantile du delta d'AUROC SACHANT q, DERIVE par "
                           "simulation sous un modele de perturbation conservateur "
                           "(un variant divergent recoit un score sans rapport avec "
                           "celui de l'autre voie). Le modele est une hypothese "
                           "declaree ; les q qui le pilotent sont mesures.",
                           "anterieure", (0.0, 1.0)),
            "facteur_se": Loi(lambda g, n: g.uniform(0.7, 1.6, n),
                              "facteur d'incertitude sur l'ecart-type de grappe "
                              "interpole entre les deux points sondes (0,02207 au "
                              "plancher, 0,00416 au contraste, K ~ 60 genes). La "
                              "sonde n'a regarde que la dispersion, jamais le delta "
                              "ni ses bornes.",
                              "anterieure", (0.2, 4.0)),
        },
        verdict=verdict,
        balayage=("q", np.array([0.40, 0.55, 0.58, 0.70, 0.80, 0.90, 0.95, 1.00])),
        notes=[
            f"La marge n'est PAS rechoisie : c'est celle de l'analyse 05 "
            f"({MARGE:.6f}), derivee d'une consequence pratique et utilisee par "
            f"tous les verdicts du depot.",
            f"Correction de multiplicite : {N_BANDES} bandes testees, donc "
            f"z = {Z_BONF:.4f} au lieu de {Z_NU:.4f}. Elle elargit l'IC de "
            f"{100 * (Z_BONF / Z_NU - 1):.0f} %, ce qui durcit la branche "
            f"d'equivalence : c'est la branche menacee, et c'est voulu.",
            "LIMITE : la dispersion est interpolee entre DEUX points seulement, "
            "tous deux a K ~ 60 genes. Une bande plus fournie en genes aurait un "
            "IC plus etroit, donc une branche d'equivalence plus facile : le banc "
            "est conservateur sur ce point.",
        ],
    )


# --- La mesure elargie de la section 13 : memes regle et marge, plus de genes ---
# Dispersions SONDEES avant d'ecrire l'amendement, moyennees sur 19 a 20
# sous-echantillons de genes par taille, et declarees comme telles. Seule la
# dispersion a ete regardee.
SONDE_ECHELLE = {           # bande : {K : ecart-type de grappe moyen}
    "B2": {15: 0.03682, 25: 0.03506, 40: 0.02661, 59: 0.02054},
    "B3": {15: 0.01885, 25: 0.02125, 40: 0.01631, 59: 0.02009},
    "B4": {15: 0.01223, 25: 0.01319, 40: 0.01147, 59: 0.01172},
}
N_BANDES_ELARGIE = 3
Z_BONF_ELARGIE = float(norm.ppf(1 - 0.025 / N_BANDES_ELARGIE))


def _regle_07_elargie():
    """La meme regle, sous la dispersion qu'on peut REELLEMENT esperer en elargissant.

    Le dimensionnement naif supposait se proportionnel a 1/racine(K). La sonde dit le
    contraire : se x racine(K) MONTE avec K dans les trois bandes (B4 : 0,047 a 0,090),
    donc la precision ne s'achete presque pas en ajoutant des genes a ces tailles. La
    loi de dispersion declaree ici est donc l'intervalle REELLEMENT observe, sans
    reduction esperee - l'hypothese optimiste est refusee.
    """
    bas = min(min(d.values()) for d in SONDE_ECHELLE.values())
    haut = max(max(d.values()) for d in SONDE_ECHELLE.values())

    def verdict(d):
        se = d["se"]
        delta = d["delta"]
        b, h = delta - Z_BONF_ELARGIE * se, delta + Z_BONF_ELARGIE * se
        equivalence = (b >= -MARGE) & (h <= MARGE)
        difference = (b > MARGE) | (h < -MARGE)
        return np.where(equivalence, "atteinte",
                        np.where(difference, "rejetee", "indeterminee"))

    return Regle(
        nom="EQ(bande elargie)",
        enonce=(f"la meme regle sur les bandes B2 a B4 elargies a quelques centaines de "
                f"genes : IC de grappe Bonferroni sur {N_BANDES_ELARGIE} bandes "
                f"(z = {Z_BONF_ELARGIE:.4f}) contre la marge +-{MARGE:.6f}"),
        lois={
            "se": Loi(lambda g, n: g.uniform(bas, haut, n),
                      f"ecart-type de grappe REELLEMENT sonde sur B2 a B4, de {bas:.5f} "
                      f"a {haut:.5f}, moyenne sur 19 a 20 sous-echantillons de genes par "
                      f"taille. Aucune reduction par elargissement n'est supposee : la "
                      f"sonde montre que se x racine(K) monte avec K au lieu d'etre "
                      f"constant.",
                      "anterieure", (0.0001, 0.05)),
            "delta": Loi(lambda g, n: g.normal(0.0, 0.01, n),
                         "delta d'AUROC centre sur zero, d'ecart-type 0,01 : les deltas "
                         "mesures sur B2 a B4 valent +0,0284, -0,0369 et -0,0025, donc "
                         "cette loi est GENEREUSE envers la branche d'equivalence, pas "
                         "conservatrice. Si la branche meurt sous une loi genereuse, "
                         "elle est morte.",
                         "anterieure", (-0.5, 0.5)),
        },
        verdict=verdict,
        renoncee_suite_a_ce_banc=True,
        balayage=("se", np.array([0.0030, 0.0050, 0.0068, 0.0075, 0.0100, 0.0150,
                                  0.0200, 0.0270])),
        notes=[
            f"Plafond d'atteignabilite : une equivalence exige z*se <= marge, donc "
            f"se <= {MARGE / Z_BONF_ELARGIE:.6f}. La dispersion sondee la plus BASSE "
            f"des trois bandes vaut {bas:.5f}, soit deja "
            f"{bas / (MARGE / Z_BONF_ELARGIE):.2f} fois ce plafond.",
            "Ce banc-ci sert a decider s'il faut encore presenter la regle "
            "d'equivalence comme la mesure primaire de la section 13. S'il echoue, la "
            "reponse est non, et l'amendement doit le dire avant la mesure.",
        ],
    )


def main():
    graine = 0
    print(__doc__.split("CE QUE LE BANC NE DIT PAS")[0].strip())
    print("=" * 78)
    rapports = []
    for reg in (_regle_07(graine), _regle_07_elargie()):
        rap = examine(reg, graine)
        rapports.append(rap)

        print(f"\n### {rap['nom']}\n{rap['enonce']}")
        print()
        for b in reg.branches:
            f = rap["frequences_sous_les_lois_declarees"][b]
            fl = rap["frequences_en_balayage_large"][b]
            sens = {"atteinte": "equivalence etablie",
                    "rejetee": "difference etablie",
                    "indeterminee": "indeterminee"}[b]
            print(f"  {b:<14} {rap['etat_des_branches'][b]:<18} frequence {f:.4f}   "
                  f"(balayage large {fl:.4f})   [{sens}]")
        if rap["lois_non_anterieures"]:
            print(f"\n  lois NON anterieures : {', '.join(rap['lois_non_anterieures'])}")
        else:
            print("\n  toutes les lois sont anterieures (mesures deja commitees).")
        for nt in rap["notes"]:
            print(f"  note : {nt}")
        print("\n  ou meurt chaque branche :")
        for l in rap["ou_meurt"]:
            print(l)
        suffixe = ("  — REGLE ABANDONNEE pour cette raison : aucun "
                   "pre-enregistrement ne la porte"
                   if rap["renoncee_suite_a_ce_banc"] else "")
        print(f"\n  -> banc : {rap['verdict_du_banc'].upper()}{suffixe}")
    rap = rapports[0]

    sortie = {
        "question": "chaque branche de la regle d'equivalence par bande peut-elle "
                    "se declencher ?",
        "statut": "banc d'essai lance AVANT l'amendement qui porte la regle ; "
                  "aucune mesure, aucun verdict de l'analyse 07 n'en depend",
        "machinerie_recopiee_de": "../horloges-vieillissement/scripts/banc_seuils.py",
        "plancher_de_branche": PLANCHER_BRANCHE,
        "n_tirages": N_TIRAGES,
        "graine": graine,
        "marge": MARGE,
        "n_bandes": N_BANDES,
        "z_bonferroni": Z_BONF,
        "ce_que_le_banc_ne_dit_pas":
            "ni si la regle est interessante, ni si son comparateur a un sens. Un "
            "banc vert atteste qu'aucune branche n'est morte, et rien d'autre.",
        "regles": rapports,
        "regles_en_echec": [r["nom"] for r in rapports
                            if r["verdict_du_banc"] == "echoue"
                            and not r["renoncee_suite_a_ce_banc"]],
        "regles_refusees_et_abandonnees": [
            r["nom"] for r in rapports if r["renoncee_suite_a_ce_banc"]],
    }
    emp = hashlib.sha256(json.dumps(sortie, sort_keys=True).encode()).hexdigest()[:16]
    sortie["empreinte"] = emp
    (RESULTS / "banc_seuils07.json").write_text(
        json.dumps(sortie, indent=1, ensure_ascii=True), encoding="utf-8")
    print(f"\n{RESULTS / 'banc_seuils07.json'} (empreinte {emp})")

    if sortie["regles_en_echec"]:
        print(f"\nBRANCHE MORTE dans : {', '.join(sortie['regles_en_echec'])}. Un amendement portant cette regle ne doit "
              "pas etre commite tel quel. Ne PAS deplacer la marge ni la "
              "correction pour faire passer le banc : reecrire la regle, ou "
              "renoncer a la regle et le dire.")
        sys.exit(1)
    ab = sortie["regles_refusees_et_abandonnees"]
    if ab:
        print(f"\nBranche morte dans {', '.join(ab)}, et la regle est ABANDONNEE pour "
              f"cette raison : aucun pre-enregistrement ne la porte comme mesure "
              f"primaire. C'est la reparation que ce banc exige, pas un contournement. "
              f"La trace du refus est gardee ici expres.")
    print("\nToutes les branches des regles RETENUES sont vivantes. Cela n'atteste "
          "rien d'autre.")


if __name__ == "__main__":
    main()
