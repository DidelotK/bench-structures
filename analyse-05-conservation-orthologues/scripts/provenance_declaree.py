"""Provenance DECLAREE : le generateur RECOIT le chemin de la cle et lit a travers lui.

POURQUOI CE FICHIER EXISTE
==========================
`../../scripts/provenance.py` enregistre le rendu et la valeur, puis `ecris_manifeste`
CHERCHE apres coup les cles de results/*.json dont la valeur reproduit le nombre affiche.
Sa propre docstring le declare, et `RELECTURE-ADVERSE-2026-12-22.md` le redit : la
provenance d'un rendu est alors un ENSEMBLE DE CANDIDATS, et le controle passe des qu'UNE
cle le reproduit, y compris par coincidence de chiffres. Le manifeste ne sait pas quelle
cle le generateur a lue, parce que le generateur ne la lui a jamais dite.

Ce module renverse le sens de la declaration. Le generateur ne passe plus une valeur, il
passe un CHEMIN DE CLE ; la valeur est lue a travers ce chemin, et c'est ce chemin-la qui
est inscrit au manifeste. Il n'y a donc plus de recherche, plus de candidats, plus de
coincidence possible : le manifeste dit « ce nombre vient de cette cle », et le
verificateur le reparcourt pour l'exiger.

La forme forte existe ailleurs dans le projet et sert ici de modele :
`audit-scoring/scripts/09_rapport_q02.py` (`v(*chemin, format_=...)`) et
`horloges-vieillissement/scripts/assemble07.py` (motif `{{R.H1.valeur|3}}`).

CE QUE CE MODULE AJOUTE, ET QUI N'EXISTAIT PAS
==============================================
1. `v()` lit a travers la cle. Un chemin introuvable, ou qui ne porte pas un nombre,
   ARRETE le generateur. Il n'y a pas de chemin de repli.
2. `ecris_manifeste` relit le fichier de tableaux PRODUIT et exige que chacun de ses
   jetons numeriques soit couvert : soit par un rendu declare, soit par une constante
   declaree AVEC SON MOTIF. L'ancien controle d'orphelins portait sur ce que le registre
   avait vu passer ; celui-ci porte sur ce que le fichier affiche vraiment, donc il
   attrape aussi les nombres ecrits en clair dans une f-string, que l'ancien ne voyait
   pas du tout.
3. `constante()` refuse une constante sans motif.

CE QUE CE MODULE NE FAIT PAS, ET IL FAUT LE SAVOIR
==================================================
Il ne dit pas que la cle declaree est la BONNE pour la phrase qui entoure le nombre : une
cle juste citee au mauvais endroit passe toujours. C'est la limite que `provenance.py`
declare deja, et elle n'est pas levee ici.

Le manifeste est indexe PAR RENDU, parce que c'est ce que
`provenance.rendus_recontroles` attend. Deux cles distinctes peuvent donc rendre la meme
chaine — « 0 », ou deux rapports qui s'arrondissent pareil. Dans ce cas le manifeste ne
peut epingler qu'une valeur persistee : on retient le groupe de cles le plus nombreux, et
`ecris_manifeste` IMPRIME les declarations laissees de cote pour qu'elles soient visibles.
Chacune a bien ete lue a travers sa cle par le generateur — c'est le manifeste qui ne sait
pas porter deux valeurs sous une meme chaine, pas la lecture qui manque. L'etat anterieur
n'etait pas meilleur sur ce point : il portait la meme forme, avec des cles cherchees.

Il ne corrige rien dans `provenance.py` : les mises en forme, leur seconde implementation
(`applique_bis`, `applique_les_deux`) et le recontrole cle par cle viennent de la, et ce
fichier-la a une copie jumelle dans un autre depot.

CE FICHIER EST DUPLIQUE dans les cinq `analyse-0X/scripts/`, a l'identique. La duplication
est assumee, pas oubliee : `scripts/provenance.py` est le bon endroit pour ce mecanisme, et
il y sera remonte quand sa copie jumelle pourra l'etre en meme temps. La meme duplication
assumee existe deja entre `audit-scoring/scripts/04_rapport.py` et `09_rapport_q02.py`,
pour la meme raison : ne pas toucher une chaine de verification eprouvee au passage.
"""
import hashlib
import json
import sys
from pathlib import Path

import provenance

MARQUE_PROVENANCE = "cle_declaree"


def _exp(valeur, chiffres):
    """Mise en forme exponentielle, que `provenance.py` ne porte pas.

    Les medianes de frequence allelique valent 1e-5 : la convention francaise du depot en
    ferait « 0,0000 », qui ne dit rien. Ce rendu-la est donc declare a part dans le
    manifeste, sous une section que `provenance.rendus_recontroles` ignore, et le
    verificateur le recontrole avec sa propre implementation.
    """
    return f"{float(valeur):.{int(chiffres)}e}"


def applique_une(spec, valeur):
    """Applique une mise en forme, qu'elle vienne de `provenance.py` ou soit exponentielle."""
    nom, _, arg = spec.partition(":")
    if nom == "exp":
        return _exp(valeur, arg or 0)
    return provenance.applique(spec, valeur)


class _Noeud:
    """Un fichier de results/, eventuellement descendu a un sous-chemin.

    APPELER le noeud lit la valeur a travers le chemin et rend sa mise en forme. C'est le
    seul chemin par lequel un nombre entre dans un tableau :

        CENSUS = D.fichier("census03.json")
        CENSUS("tier1", "n_genes", mef="n:0")        # lit, met en forme, declare la cle
        c = CENSUS.sous("tier1"); c("n_genes", mef="n:0")   # meme chose, prefixe

    `mef` est obligatoire et sans valeur par defaut : les anciens generateurs portaient
    chacun leur propre defaut de decimales, et un defaut implicite ici changerait
    silencieusement un fichier de tableaux deja publie.
    """

    __slots__ = ("_r", "_f", "_p")

    def __init__(self, registre, fichier, prefixe=()):
        self._r = registre
        self._f = fichier
        self._p = tuple(str(s) for s in prefixe)

    def sous(self, *chemin):
        """Le meme fichier, descendu d'un cran. Ne lit rien et ne declare rien."""
        return _Noeud(self._r, self._f, self._p + tuple(str(s) for s in chemin))

    def lis(self, *chemin):
        """La valeur BRUTE, pour une condition, une iteration ou un calcul intermediaire.

        A ne jamais employer pour afficher : un nombre affiche doit passer par l'appel,
        qui seul declare la cle. Un intermediaire affiche ensuite doit etre PERSISTE puis
        relu a travers sa cle, sans quoi `ecris_manifeste` l'arrete.
        """
        return self._r.lis(self._f, *(self._p + tuple(str(s) for s in chemin)))

    def cles(self, *chemin):
        """Les cles d'un objet, pour iterer dessus. Ne declare rien."""
        return list(self.lis(*chemin))

    def __call__(self, *chemin, mef):
        return self._r.v(self._f, *(self._p + tuple(str(s) for s in chemin)), mef=mef)


class RegistreDeclare:
    """Enregistre, pour chaque nombre affiche, LE CHEMIN DE CLE a travers lequel il a ete lu."""

    def __init__(self, results, nom_manifeste):
        self.results = Path(results)
        self.nom_manifeste = nom_manifeste
        self._docs = {}
        self.declarations = {}   # rendu -> [(valeur, mise_en_forme, fichier, chemin)]
        self.constantes = {}     # rendu -> motif
        self.chaines = []        # [(fichier, chemin, chaine)]

    # ------------------------------------------------------------------ lecture
    def fichier(self, nom):
        return _Noeud(self, nom)

    def _doc(self, nom):
        if nom == self.nom_manifeste:
            sys.exit(f"ARRET : le generateur lirait sa cle dans {nom}, sa propre sortie. "
                     f"Un garde-fou qui se nourrit de ce qu'il a ecrit ne verifie plus rien.")
        if nom not in self._docs:
            chemin = self.results / nom
            if not chemin.exists():
                sys.exit(f"ARRET : results/{nom} manque, et un nombre y est declare. "
                         f"Relancez l'etape qui l'ecrit.")
            self._docs[nom] = json.loads(chemin.read_text(encoding="utf-8"))
        return self._docs[nom]

    def lis(self, fichier, *chemin):
        """Reparcourt un chemin de cle. ARRETE si le chemin n'existe pas."""
        o = self._doc(fichier)
        parcouru = []
        for seg in chemin:
            seg = str(seg)
            parcouru.append(seg)
            try:
                o = o[int(seg)] if isinstance(o, list) else o[seg]
            except (KeyError, IndexError, TypeError, ValueError) as x:
                sys.exit(f"ARRET : le chemin de cle {fichier}:{parcouru} n'existe pas "
                         f"({type(x).__name__}). Un nombre affiche dont la cle est "
                         f"introuvable doit arreter le generateur, jamais passer.")
        return o

    # --------------------------------------------------------------- declaration
    def v(self, fichier, *chemin, mef):
        """Lit la valeur A TRAVERS la cle, la met en forme, et inscrit la cle au registre."""
        valeur = self.lis(fichier, *chemin)
        if isinstance(valeur, bool) or not isinstance(valeur, (int, float)):
            sys.exit(f"ARRET : {fichier}:{list(chemin)} porte {valeur!r}, qui n'est pas un "
                     f"nombre. Une etiquette n'a pas a passer par une mise en forme "
                     f"numerique : ou bien la cle est fausse, ou bien ce rendu n'est pas "
                     f"un nombre et n'a rien a faire ici.")
        rendu = applique_une(mef, valeur)
        self.declarations.setdefault(rendu, []).append(
            (float(valeur), mef, fichier, [str(s) for s in chemin]))
        return rendu

    def texte(self, fichier, *chemin):
        """Une CHAINE de results/ reproduite telle quelle dans un tableau.

        Certains fichiers de resultats portent un message plutot qu'une valeur : le motif
        d'exclusion d'un gene, par exemple, est la phrase « sequence Ensembl != UniProt
        (188 vs 189 aa) ». Les nombres qu'elle contient sont bien dans results/, mais sous
        aucune cle numerique. Les declarer ici fait deux choses : ils cessent d'etre des
        orphelins du fichier de tableaux, et leur cle est inscrite au manifeste, ou
        `provenance.citations_texte_recontrolees` la reparcourt et exige que la chaine
        contienne bien le nombre.

        C'est plus faible qu'une egalite sur une valeur numerique — le nombre n'est pas
        recalculable — mais c'est une verification, pas une dispense. Le bon correctif de
        fond reste que l'etape amont persiste ces nombres comme nombres.
        """
        v = self.lis(fichier, *chemin)
        if not isinstance(v, str):
            sys.exit(f"ARRET : {fichier}:{list(chemin)} n'est pas une chaine.")
        self.chaines.append((fichier, [str(s) for s in chemin], v))
        return v

    def constante(self, rendu, motif):
        """Un nombre qui n'est PAS une mesure : seuil ecrit en clair, numero, date.

        Le motif est OBLIGATOIRE. Une constante sans motif est une porte ouverte : c'est
        le seul endroit ou ce generateur affiche un nombre sans cle, et il ne doit pas
        pouvoir servir a faire passer une grandeur mesuree.
        """
        rendu = str(rendu)
        if not motif or not str(motif).strip():
            sys.exit(f"ARRET : la constante « {rendu} » est declaree sans motif. "
                     f"Pas de constante sans motif ecrit.")
        ancien = self.constantes.get(rendu)
        if ancien and motif not in ancien:
            self.constantes[rendu] = f"{ancien} ; {motif}"
        else:
            self.constantes.setdefault(rendu, motif)
        return rendu


def _entrees_par_rendu(declarations):
    """Pour chaque rendu, l'entree de manifeste et les declarations laissees de cote.

    Le manifeste etant indexe par rendu, il ne porte qu'une valeur persistee par chaine.
    On retient le groupe (valeur, mise en forme) le plus nombreux — a egalite, la plus
    petite valeur, pour que la sortie ne depende pas de l'ordre d'appel — et on rend les
    autres declarations pour qu'elles soient imprimees.
    """
    entrees, ecartees = {}, []
    for rendu, decls in sorted(declarations.items()):
        groupes = {}
        for valeur, spec, fichier, chemin in decls:
            groupes.setdefault((provenance.cle_num(valeur), spec), []).append(
                [fichier, chemin])
        (valeur, spec), cles = max(
            sorted(groupes.items(), key=lambda kv: (kv[0][0], kv[0][1])),
            key=lambda kv: len(kv[1]))
        vus, uniques = set(), []
        for fichier, chemin in cles:
            marque = (fichier, tuple(chemin))
            if marque not in vus:
                vus.add(marque)
                uniques.append([fichier, chemin])
        entrees[rendu] = {"valeur_persistee": valeur, "mise_en_forme": spec,
                          "cles": uniques, "n_cles": len(uniques)}
        for (v_, s_), autres in sorted(groupes.items()):
            if (v_, s_) != (valeur, spec):
                ecartees.append((rendu, v_, s_, autres))
    return entrees, ecartees


def ecris_manifeste(registre, fichier_tables, analyse):
    """Controle la couverture du fichier de tableaux, puis ecrit le manifeste.

    Deux arrets, et aucun des deux n'est contournable :
      - un jeton numerique du fichier de tableaux qui n'est couvert ni par un rendu
        declare ni par une constante declaree ;
      - un rendu dont la mise en forme ne se rejoue pas a l'identique.

    Le premier est le resserrement par rapport a `provenance.ecris_manifeste` : celui-ci
    cherchait des cles pour ce que le REGISTRE avait vu passer, donc un nombre ecrit en
    clair dans une f-string lui etait invisible. Ici, c'est le FICHIER PRODUIT qui est
    relu, et tout ce qu'il affiche doit etre couvert.
    """
    texte = fichier_tables.read_text(encoding="utf-8")

    couverts = set()
    for rendu in list(registre.declarations) + list(registre.constantes):
        couverts |= provenance.nombres_du_rapport(rendu)
    chaines = {}
    for fichier, chemin, valeur in registre.chaines:
        for jeton in provenance.nombres_du_rapport(valeur):
            couverts.add(jeton)
            chaines.setdefault(jeton, [fichier, chemin])
    orphelins = sorted(provenance.nombres_du_rapport(texte) - couverts)
    if orphelins:
        print(f"ARRET : {len(orphelins)} nombre(s) de {fichier_tables.name} ne viennent "
              f"d'aucune cle declaree ni d'aucune constante declaree. Un nombre affiche "
              f"sans cle doit arreter le generateur :")
        for o in orphelins[:40]:
            print(f"  {o}")
        sys.exit(1)

    entrees, ecartees = _entrees_par_rendu(registre.declarations)

    # Le generateur se relit : chaque entree doit se rejouer depuis sa valeur persistee.
    # C'est faible — c'est la meme implementation qu'a l'aller — mais cela attrape une
    # valeur persistee mal recopiee avant que le fichier ne parte au verificateur, qui,
    # lui, rejoue avec la SECONDE implementation de provenance.py.
    for rendu, e in entrees.items():
        if applique_une(e["mise_en_forme"], e["valeur_persistee"]) != rendu:
            sys.exit(f"ARRET : « {rendu} » ne se rejoue pas depuis "
                     f"{e['valeur_persistee']!r} par « {e['mise_en_forme']} ».")

    rendus = {r: e for r, e in entrees.items()
              if not e["mise_en_forme"].startswith("exp:")}
    exposants = {r: e for r, e in entrees.items()
                 if e["mise_en_forme"].startswith("exp:")}

    empreinte = hashlib.sha256(fichier_tables.read_bytes()).hexdigest()
    (registre.results / registre.nom_manifeste).write_text(json.dumps({
        "a_quoi_ca_sert":
            "Registre des nombres affiches par les tableaux. Chaque rendu porte LA CLE "
            "que le generateur a lue pour le produire, et non des cles cherchees apres "
            "coup : la valeur a ete lue A TRAVERS ce chemin. Le verificateur ne fait pas "
            "confiance a ce fichier : il reparcourt chaque chemin, relit la valeur et "
            "reapplique la mise en forme avec une SECONDE implementation.",
        "provenance": MARQUE_PROVENANCE,
        "analyse": analyse,
        "fichier_tables": fichier_tables.name,
        "empreinte_sha256_du_fichier_tables": empreinte,
        "n_rendus": len(rendus),
        "rendus": rendus,
        "n_rendus_exponentiels": len(exposants),
        "rendus_exponentiels": exposants,
        "nombres_dans_une_chaine": dict(sorted(chaines.items())),
        "constantes_declarees": dict(sorted(registre.constantes.items())),
    }, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"{registre.results.name}/{registre.nom_manifeste} ({len(rendus)} nombres "
          f"affiches, chacun lu a travers la cle declaree"
          + (f" ; {len(exposants)} en notation exponentielle" if exposants else "")
          + f" ; {len(registre.constantes)} constantes motivees)")
    if ecartees:
        # Pas un arret : le nombre a bien ete lu a travers sa cle, c'est le manifeste,
        # indexe par rendu, qui ne sait pas porter deux valeurs sous une meme chaine.
        print(f"  {len(ecartees)} declaration(s) partagent leur rendu avec une autre "
              f"valeur et ne sont donc pas epinglees au manifeste :")
        for rendu, valeur, spec, cles in ecartees[:20]:
            print(f"    « {rendu} » <- {valeur!r} ({spec}) : "
                  + ", ".join(f"{f}:{c}" for f, c in cles[:2]))
    return rendus


# ----------------------------------------------------------------- cote verificateur
def exige_provenance_declaree(results, nom_manifeste):
    """ARRETE si le manifeste n'est pas de la forme DECLAREE, ou si une seule des cles
    qu'il annonce ne reproduit pas son rendu.

    Pourquoi ce controle, et pourquoi il porte sur TOUTES les cles :
    `provenance.rendus_recontroles` essaie les cles d'une entree l'une apres l'autre et
    s'arrete a la PREMIERE qui reproduit le rendu. Sur un manifeste a cles cherchees,
    c'etait la seule chose possible — les cles y etaient des candidats, dont on savait
    d'avance que certains ne reproduiraient pas le rendu (mesure sur l'analyse 07 : « 12 »
    rattache a l'entier 12 et au flottant 12,0). Il en resultait qu'une entree passait des
    qu'UNE coincidence tenait.

    Dans un manifeste declare, une entree ne porte plus de candidats : elle porte les
    chemins que le generateur a REELLEMENT lus pour produire cette chaine. Un meme nombre
    publie dans deux tableaux en a legitimement plusieurs, et tous portent la meme valeur
    par construction. Exiger que CHACUN la reproduise transforme donc la recherche en
    egalite, sans rien interdire de legitime. Une cle qui ne reproduit pas est un cablage
    faux, pas un candidat ecarte.

    La mise en forme est rejouee par `provenance.applique_les_deux`, donc par deux
    implementations ecrites separement : une erreur commune aux deux cotes du generateur ne
    se compenserait pas ici.
    """
    results = Path(results)
    chemin = results / nom_manifeste
    if not chemin.exists():
        sys.exit(f"ARRET : {nom_manifeste} manque. Relancez le generateur de tableaux.")
    man = json.loads(chemin.read_text(encoding="utf-8"))
    if man.get("provenance") != MARQUE_PROVENANCE:
        sys.exit(f"ARRET : {nom_manifeste} ne porte pas la marque "
                 f"« {MARQUE_PROVENANCE} ». Il a ete ecrit par l'ancien mecanisme, qui "
                 f"CHERCHE les cles apres coup : ses cles sont des candidats et non la "
                 f"source lue. Relancez le generateur de tableaux converti.")

    echecs, n_cles = [], 0
    for rendu, e in sorted(man["rendus"].items()):
        if not e.get("cles"):
            echecs.append((rendu, "aucune cle declaree"))
            continue
        if e.get("n_cles") != len(e["cles"]):
            echecs.append((rendu, f"n_cles annonce {e.get('n_cles')} pour "
                                  f"{len(e['cles'])} chemins"))
        for fichier, chem in e["cles"]:
            n_cles += 1
            try:
                v = json.loads((results / fichier).read_text(encoding="utf-8"))
                for seg in chem:
                    v = v[int(seg)] if isinstance(v, list) else v[seg]
            except (KeyError, IndexError, TypeError, ValueError, FileNotFoundError) as x:
                echecs.append((rendu, f"cle illisible {fichier}:{chem} ({x})"))
                continue
            if provenance.cle_num(v) != provenance.cle_num(e["valeur_persistee"]):
                echecs.append((rendu, f"{fichier}:{chem} porte {v}, le manifeste annonce "
                                      f"{e['valeur_persistee']}"))
                continue
            obtenu = provenance.applique_les_deux(e["mise_en_forme"], v)
            if obtenu != rendu:
                echecs.append((rendu, f"{fichier}:{chem} redonne « {obtenu} »"))

    if echecs:
        print(f"ARRET : {len(echecs)} cle(s) declaree(s) ne reproduisent pas leur rendu. "
              f"Dans un manifeste declare, TOUTES doivent le reproduire :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    print(f"Provenance declaree : {len(man['rendus'])} rendus, {n_cles} chemins de cle, "
          f"tous reparcourus et tous reproduits.")
    return man


def chaines_declarees(results, nom_manifeste):
    """Les nombres que le generateur a lus DANS une chaine, sous la forme attendue par
    `provenance.citations_texte_recontrolees` : rendu -> (fichier, chemin).

    Ces couples etaient tenus A LA MAIN dans les verificateurs (CITATIONS_TEXTE). Les
    faire declarer par le generateur supprime la derive possible entre les deux : le
    verificateur controle la cle que le generateur a vraiment lue, et non celle qu'un
    auteur a recopiee.
    """
    man = json.loads((Path(results) / nom_manifeste).read_text(encoding="utf-8"))
    return {rendu: (fichier, chemin)
            for rendu, (fichier, chemin) in man.get("nombres_dans_une_chaine", {}).items()}


def exposants_recontroles(results, nom_manifeste):
    """Recontrole les rendus exponentiels du manifeste, avec une SECONDE implementation.

    `provenance.py` ne porte pas de mise en forme exponentielle, donc pas non plus sa
    seconde implementation : celle-ci est ecrite ici, et volontairement autrement —
    exposant et mantisse calcules par logarithme decimal et arrondi, au lieu d'une
    f-string. Les factoriser avec `_exp` annulerait l'effet recherche : une erreur
    commune aux deux cotes s'annulerait et resterait invisible.
    """
    results = Path(results)
    man = json.loads((results / nom_manifeste).read_text(encoding="utf-8"))
    surs, echecs = set(), []
    for rendu, e in sorted(man.get("rendus_exponentiels", {}).items()):
        chiffres = int(e["mise_en_forme"].partition(":")[2] or 0)
        for fichier, chemin in e["cles"]:
            try:
                v = json.loads((results / fichier).read_text(encoding="utf-8"))
                for seg in chemin:
                    v = v[int(seg)] if isinstance(v, list) else v[seg]
            except (KeyError, IndexError, TypeError, ValueError, FileNotFoundError) as x:
                echecs.append((rendu, f"cle illisible {fichier}:{chemin} ({x})"))
                continue
            if provenance.cle_num(v) != provenance.cle_num(e["valeur_persistee"]):
                echecs.append((rendu, f"{fichier}:{chemin} porte {v}, le manifeste "
                                      f"annonce {e['valeur_persistee']}"))
                continue
            obtenu = _exp_bis(v, chiffres)
            if obtenu != rendu:
                echecs.append((rendu, f"{fichier}:{chemin} redonne « {obtenu} »"))
                continue
            surs |= provenance.nombres_du_rapport(rendu)
            break
    if echecs:
        print(f"ARRET : {len(echecs)} rendu(s) exponentiel(s) ne se reproduisent pas "
              f"depuis leur cle :")
        for rendu, pourquoi in echecs[:20]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def _exp_bis(x, chiffres):
    """Comme `_exp`, ecrit autrement : exposant par logarithme, mantisse arrondie a la main.

    Le cas limite est l'arrondi qui fait franchir la decade — 9,96e-06 a une decimale
    devient 1,0e-05 et non 10,0e-06. On le traite explicitement, parce que c'est
    exactement le genre de detail qu'une f-string recopiee des deux cotes cacherait.
    """
    import decimal
    x = float(x)
    if x == 0:
        return "0e+00" if chiffres == 0 else "0." + "0" * chiffres + "e+00"
    signe = "-" if x < 0 else ""
    exact = decimal.Decimal(abs(x))
    exposant = exact.adjusted()
    mantisse = (exact.scaleb(-exposant)).quantize(
        decimal.Decimal(1).scaleb(-chiffres), rounding=decimal.ROUND_HALF_EVEN)
    if mantisse >= 10:
        mantisse = mantisse.scaleb(-1).quantize(
            decimal.Decimal(1).scaleb(-chiffres), rounding=decimal.ROUND_HALF_EVEN)
        exposant += 1
    return f"{signe}{mantisse}e{'+' if exposant >= 0 else '-'}{abs(exposant):02d}"
