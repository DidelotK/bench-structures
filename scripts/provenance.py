"""Provenance des nombres publies : chaque nombre affiche vient d'une CLE de results/.

POURQUOI CE MODULE EXISTE
=========================
Les verificateurs de ce depot demandaient, jusqu'au 2026-12-23, qu'un nombre du rapport
se retrouve QUELQUE PART dans results/*.json, sous une de ses mises en forme plausibles.
C'est un test d'APPARTENANCE, et il vaut bien moins qu'il n'en a l'air :

  - il fabrique toutes les formes arrondies de toutes les valeurs de tous les fichiers,
    ce qui donne des dizaines de milliers de chaines acceptees ; sur des resultats denses,
    un chiffre perturbe retombe souvent sur une autre valeur reelle ;
  - il ne dit rien de la cle : un nombre juste pour une grandeur, recopie a cote d'une
    autre grandeur, passe sans broncher ;
  - un nombre calcule a la main dans une f-string passe des que ses chiffres figurent
    ailleurs par coincidence. Verifie le 2026-12-22 sur un cas reel : d'une note qui
    contenait quatre facteurs calcules a la main, le verificateur n'en a refuse qu'UN.

Seule l'analyse 07 avait converti son controle en test de PROVENANCE. Ce module en est
l'extraction, generalisee, pour que les autres analyses tiennent la meme regle.

COMMENT CELA MARCHE
===================
Deux moities, et la seconde ne fait pas confiance a la premiere.

Cote generateur de tableaux :
  1. tout nombre affiche passe par un formateur du `Registre`, qui enregistre le rendu,
     la valeur source et la mise en forme appliquee ;
  2. a la fin, chaque rendu est rattache aux cles de results/*.json qui portent sa
     valeur. Un rendu qui ne se rattache a aucune cle est un ORPHELIN : le generateur
     s'arrete. Une grandeur derivee doit donc etre PERSISTEE, pas seulement calculee
     dans une f-string ;
  3. le manifeste est ecrit avec une empreinte du fichier de tableaux produit.

Cote verificateur :
  4. il refuse de travailler si le manifeste manque ou ne correspond plus au fichier de
     tableaux, parce qu'un manifeste perime accepterait n'importe quoi ;
  5. il NE FAIT PAS CONFIANCE au manifeste : pour chaque entree, il reparcourt le chemin
     de cle annonce dans results/*.json, relit la valeur, lui reapplique la mise en forme
     declaree, et exige de retomber exactement sur le rendu ;
  6. il n'accepte un nombre du rapport que s'il est l'un de ces rendus recontroles, ou
     une constante declaree avec sa raison ;
  7. il refait son controle negatif contre ce seul ensemble.

UNE DIFFERENCE AVEC L'ANALYSE 07, ET C'EST UN RESSERREMENT
==========================================================
L'analyse 07 ecrit le facteur cent dans la f-string (`n(100 * part, 1)`), si bien que la
valeur enregistree n'est plus celle du fichier : son verificateur doit alors ESSAYER des
transformations pour retrouver la cle. Ici, `pc()` prend la fraction telle qu'elle est
persistee et porte le facteur cent lui-meme. La valeur enregistree est donc exactement
celle de la cle, aucune transformation n'est devinee, et la verification est une egalite
et non une recherche.

CE QUE CE MODULE NE FAIT PAS
============================
Il controle qu'un nombre vient de la cle annoncee. Il ne controle pas que cette cle est
la BONNE pour la phrase qui l'entoure : un rendu du manifeste reste utilisable ailleurs
dans le rapport sans que rien ne s'en apercoive. Il ne dit rien de la grandeur designee,
rien des nombres ecrits en toutes lettres, et rien d'une phrase qui compte mal des
chiffres pourtant exacts. **Ce n'est pas une garantie que le rapport dit vrai.** C'est
une garantie que ses chiffres ne sont pas inventes.

CE QUE CE MODULE N'ETABLIT PAS, ET QUI EST PLUS FAIBLE QU'IL N'EN A L'AIR
=========================================================================
`ecris_manifeste` ne sait pas quelle cle le generateur a lue : il CHERCHE, apres coup, les
cles dont la valeur correspond au nombre affiche. La « provenance » d'un rendu est donc un
ENSEMBLE DE CANDIDATS, et une cle listee peut tres bien ne pas designer ce nombre.

Mesure le 2026-12-24 sur les cinq analyses de `bench-structures` : 187 rendus sur 652,
soit 29 %, portaient plusieurs cles candidates, et le rendu « 0 » de l'analyse 04 en
portait 237. Treize rendus etaient rattaches a une cle SANS AUCUN RAPPORT avec celle que
le generateur lisait -- dont le « 0 » du resultat central de l'analyse 04, attribue a
`contrainte.json:seed`, c'est-a-dire A LA GRAINE DU TIRAGE ALEATOIRE. Voila ce que
« provenance cherchee » veut dire en pratique.

Un exemple anterieur de cette section etait FAUX et a ete retire le 2026-12-24 : il
disait que le rendu « 12 » se rattachait a deux cles, l'entier 12 et le flottant 12,0,
« dont seule la premiere le reproduit ». Verifie : `cle_num` ramene les deux a 12,0, c'est
donc la MEME entree d'index, et `n:0` comme `mil:0` rendent « 12 » dans les deux cas.
L'exemple n'illustrait pas la faiblesse qu'il pretendait montrer. Il est remplace ci-dessus
par une mesure, et non par une autre intuition.

LA SORTIE, et elle est en cours : le generateur DECLARE la cle qu'il lit, au lieu de la
faire chercher. C'est ce que fait `audit-scoring` depuis le depart
(`v("cycle", "n_cellules")`), et ce que font depuis le 2026-12-24 les cinq
`analyse-0X/scripts/provenance_declaree.py` de `bench-structures`. Le seul generateur
encore sur la cle cherchee est `horloges-vieillissement/scripts/tables04.py`. En l'etat,
pour celui-la seulement, ce module etablit « ce nombre est la mise en forme d'une valeur
qui existe sous au moins une cle plausible », et non « ce nombre vient de cette cle ».
"""
import decimal
import hashlib
import json
import random
import re
import sys


# --------------------------------------------------------------- mises en forme
# Les quatre mises en forme du depot, reunies ici pour que le generateur et le
# verificateur appliquent LA MEME, et non deux copies qui peuvent deriver. Chacune prend
# la valeur TELLE QU'ELLE EST PERSISTEE : le facteur cent d'un pourcentage appartient a
# la mise en forme, pas a la f-string de l'appelant.
def _n(x, d=4):
    """Nombre en convention francaise : espace pour les milliers, virgule decimale."""
    return f"{float(x):,.{d}f}".replace(",", " ").replace(".", ",")


def _pc(x, d=2):
    """Une FRACTION, affichee en pourcentage. Prend 0,0653 et rend « 6,53 % »."""
    return f"{float(x) * 100:.{d}f}".replace(".", ",") + " %"


def _mil(v, d=0):
    """Entier, separateur de milliers par espace."""
    return f"{float(v):,.{d}f}".replace(",", " ").replace(".", ",")


MISES_EN_FORME = {"n": _n, "pc": _pc, "mil": _mil}

# ---------------------------------------------------------------------------
# SECONDE IMPLEMENTATION, VOLONTAIREMENT ECRITE AUTREMENT
# ---------------------------------------------------------------------------
# Les mises en forme ci-dessus servent au GENERATEUR. Si le verificateur rejoue
# la mise en forme avec le MEME code, une erreur dans ce code est identique des
# deux cotes et s'annule : la comparaison passe, et le defaut reste invisible.
# Ce n'est pas une crainte abstraite. Le 2026-12-23, `sans_signe` ne retirait
# pas le signe pour cent ; le defaut n'a ete vu que parce qu'il faisait echouer
# le controle, pas parce qu'un second calcul l'a contredit. Un defaut qui se
# contente de decaler les deux cotes de la meme facon ne serait jamais apparu.
#
# `audit-scoring` fait cela depuis le depart, dans deux verificateurs, et c'est
# en cherchant quoi y convertir qu'on s'est apercu que la dette etait ici. Les
# fonctions qui suivent sont donc construites AUTREMENT a dessein : decoupage
# manuel des milliers au lieu d'une f-string, pourcentage assemble par morceaux.
# Elles ne sont pas un doublon a factoriser : les factoriser annulerait l'effet.

def _groupe_milliers(chiffres: str, separateur: str) -> str:
    """Insere un separateur tous les trois chiffres, en partant de la droite."""
    morceaux = []
    while len(chiffres) > 3:
        morceaux.insert(0, chiffres[-3:])
        chiffres = chiffres[:-3]
    morceaux.insert(0, chiffres)
    return separateur.join(morceaux)


def _decimales(x, d: int) -> tuple:
    """Partie entiere et decimales d'un nombre arrondi a d decimales, sans
    f-string : arithmetique decimale exacte, puis decoupage de la chaine.

    Premiere version de cette fonction, le 2026-12-23 : multiplier par 10**d
    puis arrondir en entier. Elle etait FAUSSE, et la confrontation des deux
    implementations l'a montree au premier essai, sur « n:1 » applique a 0,05 :
    la f-string rend « 0,1 » parce que le flottant 0,05 vaut en realite un peu
    PLUS que cinq centiemes, tandis que 0,05 * 10 vaut exactement 0,5 en
    flottant, et round(0,5) arrondit au pair, donc 0. Multiplier d'abord efface
    l'exces binaire qui decide de l'arrondi.

    Decimal(float) donne la valeur binaire EXACTE, sans la relire en base dix ;
    quantize avec ROUND_HALF_EVEN applique la meme regle que format(). Le
    chemin reste different de celui du generateur : arithmetique decimale ici,
    formatage flottant du C la-bas.
    """
    negatif = float(x) < 0
    exact = decimal.Decimal(abs(float(x)))
    pas = decimal.Decimal(1).scaleb(-d)
    arrondi = exact.quantize(pas, rounding=decimal.ROUND_HALF_EVEN)
    brut = str(arrondi).replace(".", "").lstrip("-")
    brut = brut.rjust(d + 1, "0")
    return negatif, (brut[:-d] if d else brut), (brut[-d:] if d else "")


def _n_bis(x, d=4):
    """Comme _n, ecrit autrement : pas de f-string, milliers decoupes a la main."""
    negatif, ent, dec = _decimales(x, d)
    sortie = _groupe_milliers(ent, " ")
    if d:
        sortie = sortie + "," + dec
    return ("-" if negatif else "") + sortie


def _pc_bis(x, d=2):
    """Comme _pc, ecrit autrement : le facteur 100 est applique a l'echelle."""
    negatif, ent, dec = _decimales(float(x) * 100, d)
    sortie = ent + ("," + dec if d else "")
    return ("-" if negatif else "") + sortie + " %"


def _mil_bis(v, d=0):
    """Comme _mil, ecrit autrement."""
    return _n_bis(v, d)


MISES_EN_FORME_BIS = {"n": _n_bis, "pc": _pc_bis, "mil": _mil_bis}


def applique_bis(spec, valeur):
    """Rejoue une mise en forme avec la SECONDE implementation."""
    nom, _, arg = spec.partition(":")
    if nom not in MISES_EN_FORME_BIS:
        raise KeyError(f"mise en forme inconnue : {spec}")
    f = MISES_EN_FORME_BIS[nom]
    return f(valeur, int(arg)) if arg else f(valeur)


def applique_les_deux(spec, valeur):
    """Applique les deux implementations et ARRETE si elles divergent.

    C'est le point du dispositif : le verificateur n'accepte un rendu que si
    deux codes ecrits separement rendent la meme chaine. Une divergence est un
    defaut dans l'une des deux, jamais quelque chose a contourner.
    """
    a = applique(spec, valeur)
    b = applique_bis(spec, valeur)
    if a != b:
        sys.exit(f"ARRET : les deux mises en forme de « {spec} » divergent sur "
                 f"{valeur!r} : « {a} » contre « {b} ». L'une des deux est fausse ; "
                 f"tant qu'on ne sait pas laquelle, aucun chiffre n'est verifiable.")
    return a



def applique(spec, valeur):
    """Rejoue une mise en forme depuis sa declaration textuelle, p. ex. « n:4 »."""
    nom, _, arg = spec.partition(":")
    if nom not in MISES_EN_FORME:
        raise KeyError(f"mise en forme inconnue : {spec}")
    return MISES_EN_FORME[nom](valeur, int(arg)) if arg else MISES_EN_FORME[nom](valeur)


def sans_signe(rendu):
    """Forme canonique d'un nombre : sans separateur de milliers et SANS SIGNE.

    DEUX LIMITES DECLAREES, et elles sont reelles.

    Le signe, d'abord. L'extracteur ne capture pas le moins qui precede un nombre, parce
    qu'un tiret dans un rapport est le plus souvent de la ponctuation : dans
    « [-0,0697 ; 0,0290] » il lit deux jetons positifs. La comparaison porte donc sur la
    GRANDEUR, des deux cotes, et **une erreur de signe n'est pas attrapee par ce
    controle**. Distinguer un moins arithmetique d'un tiret de liste demanderait un
    extracteur qui, en se trompant, refuserait des nombres justes : c'est pire qu'une
    limite declaree.

    Le separateur de milliers, ensuite. « 1 967 » et « 1967 » se comparent egaux, parce
    que les rapports de ce depot ecrivent les deux. Une coquille qui n'affecterait que
    l'espacement passerait donc, ce qui est sans consequence sur la grandeur.

    Le signe pourcent, enfin. `pc()` rend « 6,53 % », mais l'extracteur de nombres
    s'arrete au premier caractere non numerique et ne lit que « 6,53 » : sans retirer le
    pourcent des deux cotes, AUCUN pourcentage verifie ne pouvait se rattacher au nombre
    que le rapport affiche, et toute analyse employant `pc()` voyait tous ses
    pourcentages declares orphelins. Defaut introduit le 2026-12-23 avec ce module et
    corrige le jour meme, apres que deux relectures l'ont signale independamment. Il
    poussait vers le mauvais correctif : mettre des grandeurs mesurees dans la liste des
    constantes autorisees.

    L'analyse 07 fait les memes choix de signe et de separateur, pour les memes raisons.
    """
    return (rendu.strip().rstrip("%").strip()
            .replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
            .lstrip("+-\u2212").rstrip(".").rstrip(","))


def cle_num(v):
    """Normalise a 12 chiffres significatifs, des deux cotes de la comparaison.

    Un flottant relu d'un JSON et le meme flottant recalcule ne coincident pas toujours
    au bit pres. Comparer les valeurs brutes faisait echouer la resolution de nombres
    pourtant persistes.
    """
    return float(f"{float(v):.12g}")


# --------------------------------------------------------------- cote generateur
class Registre:
    """Enregistre chaque nombre affiche, avec sa valeur source et sa mise en forme."""

    def __init__(self):
        self.rendus = {}

    def _note(self, rendu, valeur, spec):
        self.rendus.setdefault(rendu, set()).add((float(valeur), spec))
        return rendu

    def n(self, x, d=4):
        return self._note(_n(x, d), x, f"n:{d}")

    def pc(self, x, d=2):
        return self._note(_pc(x, d), x, f"pc:{d}")

    def mil(self, v, d=0):
        return self._note(_mil(v, d), v, f"mil:{d}")

    def brut(self, rendu):
        """Un rendu deja constitue, a ne pas rattacher : titres, libelles, verdicts.

        A n'employer que pour du texte SANS chiffre de resultat. Y faire passer un
        nombre reviendrait a le soustraire au controle.
        """
        assert not re.search(r"\d", rendu), (
            f"brut() a recu un nombre : « {rendu} ». Un chiffre affiche doit passer par "
            f"n(), pc() ou mil(), sinon il echappe au controle de provenance.")
        return rendu


def index_resultats(results, exclure=()):
    """Toutes les valeurs numeriques de results/*.json, avec le chemin de leur cle."""
    idx = {}

    def visite(o, fichier, chemin):
        if isinstance(o, bool):
            return
        if isinstance(o, (int, float)) or (isinstance(o, str) and o.isdigit()):
            # Le chemin est une LISTE de segments, jamais une chaine jointe par des
            # points : certaines cles contiennent elles-memes des points, et un chemin
            # joint serait alors impossible a reparcourir.
            idx.setdefault(cle_num(o), []).append([fichier, list(chemin)])
        elif isinstance(o, dict):
            for k, v in o.items():
                visite(v, fichier, chemin + [str(k)])
        elif isinstance(o, list):
            for i, v in enumerate(o):
                visite(v, fichier, chemin + [str(i)])

    for f in sorted(results.glob("*.json")):
        # Le manifeste est EXCLU de son propre index. L'y laisser rendrait l'ensemble
        # accepte auto-referentiel : un rendu deja enregistre se retrouverait « sous une
        # cle » — la sienne — et se justifierait tout seul au tour suivant. Un garde-fou
        # qui se nourrit de sa propre sortie ne verifie plus rien.
        if f.name in exclure:
            continue
        visite(json.loads(f.read_text(encoding="utf-8")), f.name, [])
    return idx


def ecris_manifeste(registre, results, fichier_tables, nom_manifeste, analyse):
    """Rattache chaque rendu a ses cles et ecrit le manifeste. S'arrete sur un orphelin.

    Rend le manifeste ecrit. A appeler APRES l'ecriture du fichier de tableaux, dont
    l'empreinte est enregistree.
    """
    idx = index_resultats(results, exclure={nom_manifeste})
    manifeste, orphelins = {}, []
    for rendu, entrees in sorted(registre.rendus.items()):
        trouve = None
        for valeur, spec in sorted(entrees):
            k = cle_num(valeur)
            if k in idx:
                # `n_cles` annonçait len(idx[k]) alors que `cles` n'en porte que
                # quatre : jusqu'a 237 cles annoncees pour 4 listees, et rien ne
                # confrontait les deux. Les deux comptes sont desormais distincts,
                # nommes, et `rendus_recontroles` s'arrete si le premier ne
                # correspond pas a la liste. Le second est la MESURE DE LA FAIBLESSE
                # de ce module : plus il est grand, moins « la » cle veut dire
                # quelque chose.
                trouve = {"valeur_persistee": k, "mise_en_forme": spec,
                          "cles": idx[k][:4], "n_cles_listees": len(idx[k][:4]),
                          "n_cles_trouvees": len(idx[k])}
                break
        if trouve:
            manifeste[rendu] = trouve
        else:
            orphelins.append((rendu, sorted(v for v, _ in entrees)))

    if orphelins:
        print(f"ARRET : {len(orphelins)} nombre(s) affiche(s) ne se retrouvent sous "
              f"AUCUNE cle de results/*.json. Une grandeur derivee affichee doit etre "
              f"persistee, pas seulement calculee dans une f-string :")
        for rendu, valeurs in orphelins[:40]:
            print(f"  « {rendu} »  (valeur {valeurs})")
        sys.exit(1)

    empreinte = hashlib.sha256(fichier_tables.read_bytes()).hexdigest()
    (results / nom_manifeste).write_text(json.dumps({
        "a_quoi_ca_sert":
            "Registre des nombres affiches par les tableaux, chacun rattache a la cle "
            "de results/*.json dont il est la mise en forme. Le verificateur ne fait "
            "pas confiance a ce fichier : il reparcourt chaque chemin de cle, relit la "
            "valeur et reapplique la mise en forme declaree.",
        "analyse": analyse,
        "fichier_tables": fichier_tables.name,
        "empreinte_sha256_du_fichier_tables": empreinte,
        "n_rendus": len(manifeste),
        "rendus": manifeste,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    pire = max(((e["n_cles_trouvees"], r) for r, e in manifeste.items()),
               default=(0, None))
    plusieurs = sum(1 for e in manifeste.values() if e["n_cles_trouvees"] > 1)
    print(f"{results.name}/{nom_manifeste} ({len(manifeste)} nombres affiches, tous "
          f"rattaches a une cle)")
    print(f"  FAIBLESSE MESUREE, et c'est le point a lire : {plusieurs} rendu(s) sur "
          f"{len(manifeste)} portent PLUSIEURS cles candidates ; le pire est "
          f"« {pire[1]} » avec {pire[0]}. Une cle cherchee n'est pas une cle declaree.")
    return manifeste


# ------------------------------------------------------------ cote verificateur
def _lis_a_la_cle(results, fichier, chemin):
    """Reparcourt un chemin de cle et rend la valeur, ou leve."""
    o = json.loads((results / fichier).read_text(encoding="utf-8"))
    for seg in chemin:
        o = o[int(seg)] if isinstance(o, list) else o[seg]
    return o


def rendus_recontroles(results, fichier_tables, nom_manifeste):
    """Charge le manifeste, le recontrole cle par cle, rend l'ensemble des rendus surs.

    S'arrete si le manifeste manque, s'il ne correspond plus au fichier de tableaux, ou
    si une seule entree ne se reproduit pas depuis sa cle. Un garde-fou qui ne peut pas
    verifier doit echouer, pas passer.

    TOUTES les cles listees pour un rendu doivent le reproduire. Lister une cle, c'est
    affirmer qu'elle porte ce nombre ; une seule qui ne le porte pas fait echouer
    l'entree. Verifie le 2026-12-24 sur les cinq analyses de ce depot, dont des entrees
    portent jusqu'a onze cles declarees : toutes reproduisent.
    """
    chemin_manifeste = results / nom_manifeste
    if not chemin_manifeste.exists():
        sys.exit(f"ARRET : {nom_manifeste} manque. Relancez le generateur de tableaux : "
                 f"sans manifeste, ce controle n'a aucune provenance a verifier et "
                 f"accepterait n'importe quoi.")
    man = json.loads(chemin_manifeste.read_text(encoding="utf-8"))

    if not fichier_tables.exists():
        sys.exit(f"ARRET : {fichier_tables.name} manque.")
    empreinte = hashlib.sha256(fichier_tables.read_bytes()).hexdigest()
    if empreinte != man.get("empreinte_sha256_du_fichier_tables"):
        sys.exit(f"ARRET : {nom_manifeste} ne correspond plus a "
                 f"{fichier_tables.name} (empreintes differentes). Le manifeste est "
                 f"perime, et un manifeste perime accepte n'importe quoi. Relancez le "
                 f"generateur de tableaux.")

    surs, echecs = set(), []
    for rendu, e in man["rendus"].items():
        # TOUTES les cles listees doivent reproduire le rendu, pas seulement une.
        # Avant le 2026-12-24, la boucle s'arretait a la premiere qui reussissait
        # (`break`) tout en ayant deja consigne en echec celles qui avaient echoue
        # avant elle : le controle n'etait donc ni « une suffit » ni « toutes »,
        # mais « toutes jusqu'a la premiere qui marche », ce qui ne veut rien dire.
        # La docstring, elle, annonçait « une suffit ». On garde la regle la plus
        # stricte : un manifeste qui LISTE une cle affirme qu'elle porte ce nombre,
        # donc elle doit le porter. Un garde-fou se resserre, il ne s'aligne pas sur
        # son commentaire.
        if not e["cles"]:
            echecs.append((rendu, "le manifeste ne lui liste aucune cle"))
            continue
        n_listees = e.get("n_cles_listees")
        if n_listees is not None and n_listees != len(e["cles"]):
            echecs.append((rendu, f"le manifeste annonce {n_listees} cle(s) listee(s) "
                                  f"et en porte {len(e['cles'])}"))
            continue
        reproduisent = 0
        for fichier, chemin in e["cles"]:
            try:
                v = _lis_a_la_cle(results, fichier, chemin)
            except (KeyError, IndexError, TypeError, ValueError, FileNotFoundError) as x:
                echecs.append((rendu, f"cle illisible {fichier}:{chemin} ({x})"))
                continue
            if cle_num(v) != cle_num(e["valeur_persistee"]):
                echecs.append((rendu, f"{fichier}:{chemin} porte {v}, le manifeste "
                                      f"annonce {e['valeur_persistee']}"))
                continue
            if applique_les_deux(e["mise_en_forme"], v) != rendu:
                echecs.append((rendu, f"{fichier}:{chemin} redonne "
                                      f"« {applique_les_deux(e['mise_en_forme'], v)} » et non "
                                      f"« {rendu} »"))
                continue
            reproduisent += 1
        if reproduisent == len(e["cles"]):
            surs.add(sans_signe(rendu))
        else:
            echecs.append((rendu, f"{reproduisent} cle(s) sur {len(e['cles'])} "
                                  f"listee(s) reproduisent ce rendu"))

    if echecs:
        print(f"ARRET : {len(echecs)} entree(s) du manifeste ne se reproduisent pas "
              f"depuis leur cle :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def citations_recontrolees(results, citations):
    """Recontrole des nombres de PROSE, dont la cle est declaree a la main.

    Les nombres des tableaux sont enregistres par le generateur ; ceux que la prose cite
    hors tableau, eux, doivent nommer leur cle explicitement. `citations` associe chaque
    rendu a (fichier, chemin_de_cle, mise_en_forme). Chacun est verifie comme une entree
    de manifeste : on reparcourt le chemin, on relit la valeur, on reapplique la mise en
    forme, et on exige de retomber sur le rendu. Declarer une cle fausse ne passe donc
    pas : c'est une declaration verifiee, pas une dispense.
    """
    surs, echecs = set(), []
    for rendu, (fichier, chemin, spec) in sorted(citations.items()):
        try:
            v = _lis_a_la_cle(results, fichier, chemin)
        except (KeyError, IndexError, TypeError, ValueError, FileNotFoundError) as x:
            echecs.append((rendu, f"cle illisible {fichier}:{chemin} ({x})"))
            continue
        obtenu = sans_signe(applique_les_deux(spec, v))
        if obtenu != sans_signe(rendu):
            echecs.append((rendu, f"{fichier}:{chemin} redonne « {obtenu} »"))
            continue
        surs.add(sans_signe(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} citation(s) de prose ne se reproduisent pas depuis "
              f"la cle declaree :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def citations_texte_recontrolees(results, citations):
    """Recontrole des nombres qui vivent DANS une chaine de caracteres de results/.

    Certains fichiers de resultats portent un message declaratif plutot qu'une valeur :
    le motif d'exclusion d'un gene, par exemple, est une phrase du genre « sequence
    Ensembl != UniProt (188 vs 189 aa) ». Les nombres qu'elle contient sont bien dans
    results/, mais sous aucune cle numerique : ni le manifeste ni les citations de prose
    ne peuvent les rattacher, et l'un d'eux passait jusqu'ici par COINCIDENCE, en
    tombant sur une mediane sans rapport.

    `citations` associe chaque rendu a (fichier, chemin_de_cle). On reparcourt le chemin,
    on exige que la valeur soit une CHAINE et qu'elle contienne le rendu. C'est plus
    faible qu'une egalite sur une valeur numerique — le nombre n'est pas recalculable —
    mais c'est une verification, pas une dispense : declarer une cle qui ne contient pas
    le nombre echoue.

    Le bon correctif de fond serait que ces fichiers persistent aussi les deux longueurs
    comme nombres. Cela demande de rejouer le script qui les ecrit, donc de retelecharger
    les donnees ; tant que ce n'est pas fait, la provenance est declaree et verifiee ici.
    """
    surs, echecs = set(), []
    for rendu, (fichier, chemin) in sorted(citations.items()):
        try:
            v = _lis_a_la_cle(results, fichier, chemin)
        except (KeyError, IndexError, TypeError, ValueError, FileNotFoundError) as x:
            echecs.append((rendu, f"cle illisible {fichier}:{chemin} ({x})"))
            continue
        if not isinstance(v, str):
            echecs.append((rendu, f"{fichier}:{chemin} n'est pas une chaine"))
            continue
        if rendu not in v:
            echecs.append((rendu, f"{fichier}:{chemin} ne contient pas « {rendu} »"))
            continue
        surs.add(sans_signe(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} citation(s) de texte ne se verifient pas :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def cherche_cles(results, rendus, specs=("n:4", "n:3", "n:2", "n:1", "n:0",
                                         "pc:2", "pc:1", "pc:0", "mil:0"), exclure=()):
    """Aide au cablage : pour chaque RENDU, les cles qui le reproduisent, et comment.

    Cherche par rendu et non par valeur : un nombre de prose est presque toujours
    l'ARRONDI d'une valeur plus precise, si bien que chercher la valeur affichee dans
    results/ ne trouve rien. On applique donc chaque mise en forme a chaque valeur
    persistee et on retient celles qui redonnent exactement le rendu.

    N'est pas un controle, et ne doit pas en tenir lieu : cela propose des candidats, y
    compris des coincidences. C'est a l'auteur de retenir la cle qui designe vraiment la
    grandeur dont la phrase parle, puis de la declarer dans CITATIONS_PROSE, ou
    citations_recontrolees la verifiera.
    """
    idx = index_resultats(results, exclure=exclure)
    trouve = {r: [] for r in rendus}
    for valeur, cles in idx.items():
        for spec in specs:
            try:
                rendu = applique(spec, valeur)
            except (ValueError, OverflowError):
                continue
            cle_rendu = sans_signe(rendu)
            if cle_rendu in trouve:
                for fichier, chemin in cles:
                    trouve[cle_rendu].append((fichier, chemin, spec, valeur))
    return trouve


# Un chiffre colle a des lettres fait partie d'un identifiant — TP53, BLOSUM62, GRCh37,
# l'empreinte de commit 7cfc166, la bande B1 — et n'est pas un resultat : les deux
# ancrages de non-mot l'ecartent. Sans eux, l'extracteur coupait les empreintes en
# morceaux et lisait « 2 650 » dans « ESM-2 650M », c'est-a-dire qu'il inventait des
# nombres a verifier. Motif repris de l'analyse 07, eprouve sur le plus long rapport.
JETON = re.compile(
    r"(?<![0-9A-Za-z])\d[\d \u202f\u00a0]*(?:[.,]\d+)?(?![0-9A-Za-z])")


def nombres_du_rapport(texte):
    """Les jetons numeriques d'un rapport, sous leur forme canonique."""
    return {c for c in (sans_signe(t) for t in JETON.findall(texte)) if c}


def controle(rapport, surs, autorises, seuil_autotest=0.75, graine=20261223):
    """Compare les nombres du rapport a l'ensemble sur, puis refait un controle negatif.

    Rend 0 si tout va bien, 1 sinon, pour servir de code de sortie.
    """
    texte = rapport.read_text(encoding="utf-8")
    acceptes = {sans_signe(x) for x in surs} | {sans_signe(x) for x in autorises}
    trouves = nombres_du_rapport(texte)
    orphelins = sorted(trouves - acceptes)

    if orphelins:
        print(f"ECHEC : {len(orphelins)} nombre(s) du rapport ne viennent d'aucune cle "
              f"de results/*.json ni de la liste des constantes declarees :")
        for o in orphelins[:40]:
            print(f"  {o}")
        return 1

    # Controle negatif : un verificateur qui accepte tout ne verifie rien. On perturbe un
    # chiffre de chaque nombre du rapport et on exige que la plupart des coquilles soient
    # refusees. Si elles passent, c'est que l'ensemble accepte est trop large.
    rng = random.Random(graine)
    essais = rejetees = 0
    for v in sorted(trouves):
        chiffres = [i for i, c in enumerate(v) if c.isdigit()]
        if not chiffres:
            continue
        i = rng.choice(chiffres)
        for delta in (1, -1, 2):
            nouveau = str((int(v[i]) + delta) % 10)
            if nouveau == v[i]:
                continue
            coquille = v[:i] + nouveau + v[i + 1:]
            essais += 1
            if coquille not in acceptes:
                rejetees += 1
            break
    part = rejetees / essais if essais else 0.0
    if part < seuil_autotest:
        print(f"ECHEC du controle negatif : seules {part:.1%} des coquilles d'un chiffre "
              f"sont rejetees, il en faut {seuil_autotest:.0%}. L'ensemble accepte est "
              f"trop large pour que « ce nombre vient d'une cle » veuille dire quelque "
              f"chose.")
        return 1

    print(f"OK : les {len(trouves)} nombres du rapport viennent tous d'une cle de "
          f"results/*.json ({len(surs)} rendus distincts, chacun recontrole contre sa "
          f"cle) ou de la liste des constantes declarees.")
    print(f"Controle negatif : {part:.1%} des coquilles d'un chiffre sont rejetees.")
    return 0
