"""Defaut : `03_score_esm.py` ne revalidait jamais la concordance residu sauvage/sequence.

`02_build_dataset.py` la verifiait, mais `03` ne la revalidait pas : sa garantie reposait
uniquement sur le fait que `02` avait utilise la MEME source de sequences. Des qu'on change
de fichier (et le seul fichier couvrant tout le genome est l'autre), un decalage d'isoforme
ferait scorer la mauvaise position **sans rien signaler** : le modele rendrait un log-odds
parfaitement plausible pour un variant qui n'existe pas.

CE QUE CE TEST COUVRE.

Partie 1, test unitaire de `verifie_residu` : un residu faux, une position hors sequence,
un gene absent, et un decalage d'isoforme de 1 residu detecte sur 180 des 198 positions
essayees. Cette partie s'execute vraiment.

Partie 2, le CABLAGE du garde-fou dans la boucle de scoring. La premiere version etait une
REGEX SUR LE SOURCE, qui serait passee si l'appel avait ete commente ou place sous un
`if False:`. Elle est remplacee par le protocole de la session voisine :

  1. l'ancien `03_score_esm.py` est relu DANS GIT (commit 9503dfc) ;
  2. on verifie d'abord qu'il porte bien les marqueurs du defaut - une boucle de scoring
     qui lit une sequence et scorre des positions SANS jamais revalider le residu
     sauvage - pour qu'on ne puisse pas l'accuser d'avoir ete caricature ;
  3. LA MEME assertion est appliquee aux deux : existe-t-il un appel a `verifie_residu`
     reellement ATTEIGNABLE dans la boucle de scoring ? L'analyse porte sur l'arbre
     syntaxique, pas sur le texte : un appel commente disparait de l'arbre, un appel sous
     `if False:` ou `if 0:` est rejete explicitement, et l'appel doit etre a l'interieur
     d'une boucle `for`, pas ailleurs dans le fichier ;
  4. on exige l'echec d'un cote et le succes de l'autre.

CE QUE LA PARTIE 2 NE FAIT TOUJOURS PAS, et il faut le dire : elle n'EXECUTE PAS le
scorer. Le garde-fou est appele apres le chargement du modele (`03_score_esm.py:86`),
donc une epreuve de bout en bout demanderait de charger ESM-2 650M deux fois, une fois
par version. C'est de l'analyse statique, plus forte qu'une regex mais pas une execution :
elle prouve que l'appel est present, dans la boucle, et non neutralise ; elle ne prouve
pas qu'il se declenche a l'execution.

Ce qu'il NE couvre PAS DU TOUT : `analyse-06/scripts/02_score06.py`, le scorer qui tourne
sur 62 000 variants, n'appelle pas `verifie_residu` et n'est pas teste ici.
"""
import ast
import re
import subprocess
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "scripts"))
from sequences import charge, verifie_residu  # noqa: E402

PROTEOME = RACINE / "data" / "analyse02" / "proteome" / "sequences.json.gz"


BASE = "9503dfc"          # le commit d'avant les correctifs
CIBLE = "scripts/03_score_esm.py"


def _parents(arbre):
    p = {}
    for n in ast.walk(arbre):
        for e in ast.iter_child_nodes(n):
            p[e] = n
    return p


def appel_atteignable(src):
    """Un appel a verifie_residu, dans une boucle, et non neutralise.

    Un appel commente n'est pas dans l'arbre. Un appel sous `if False:` ou `if 0:` est
    rejete. Un appel hors de toute boucle `for` ne compte pas comme cable dans la boucle
    de scoring.
    """
    arbre = ast.parse(src)
    par = _parents(arbre)
    for n in ast.walk(arbre):
        if not (isinstance(n, ast.Call) and getattr(n.func, "id", None) == "verifie_residu"):
            continue
        cur, dans_boucle, neutralise = n, False, False
        while cur in par:
            p = par[cur]
            if isinstance(p, ast.For):
                dans_boucle = True
            if isinstance(p, ast.If) and cur in p.body:
                t = p.test
                if isinstance(t, ast.Constant) and not t.value:
                    neutralise = True
            cur = p
        if dans_boucle and not neutralise:
            return True
    return False


def marqueurs_du_defaut(src):
    """L'ancien code scorait-il VRAIMENT des positions sans revalider le residu ?"""
    arbre = ast.parse(src)
    a_boucle = any(isinstance(n, ast.For) for n in ast.walk(arbre))
    lit_sequence = ("sequences.json" in src) or ("align_seq" in src) or ("seqs[" in src)
    scorre = ("logits" in src) or ("log_softmax" in src) or ("mask_token_id" in src)
    return a_boucle and lit_sequence and scorre


def verifie_cablage():
    r = subprocess.run(["git", "show", f"{BASE}:{CIBLE}"], cwd=RACINE,
                       capture_output=True, text=True)
    assert r.returncode == 0, f"impossible de relire {CIBLE} a {BASE} : {r.stderr}"
    avant = r.stdout
    apres = (RACINE / CIBLE).read_text(encoding="utf-8")

    # 2. anti-caricature : l'ancien code portait-il bien le defaut ?
    assert marqueurs_du_defaut(avant), (
        f"{CIBLE} a {BASE} ne scorre pas de positions a partir d'une sequence : le defaut "
        f"decrit par ce test n'existait pas, l'epreuve serait un decor")
    print(f"  marqueurs du defaut dans {BASE} : boucle de scoring lisant une sequence, "
          f"sans revalidation")

    # 3-4. meme assertion des deux cotes
    av, ap = appel_atteignable(avant), appel_atteignable(apres)
    print(f"  avant : appel verifie_residu atteignable dans une boucle = {av}")
    print(f"  apres : appel verifie_residu atteignable dans une boucle = {ap}")
    assert not av, (
        f"[avant] {CIBLE} a {BASE} contient deja un appel atteignable a verifie_residu : "
        f"le defaut ne se reproduit pas, cette epreuve ne prouve rien")
    assert ap, (
        f"[apres] aucun appel ATTEIGNABLE a verifie_residu dans une boucle de "
        f"{CIBLE} : commente, neutralise par un `if False:`, ou hors boucle")
    print("  l'ancien code n'a pas le garde-fou, le nouveau l'a et il est atteignable")


def main():
    seqs = charge(PROTEOME)

    # --- un wt correct passe ---
    verifie_residu(seqs, "TP53", 175, "R")       # R175H, le point chaud de TP53
    verifie_residu(seqs, "KRAS", 12, "G")        # G12D
    print("wt corrects (TP53:175 R, KRAS:12 G) : acceptes")

    # --- un wt faux leve ---
    cas = [("TP53", 175, "A", "residu faux"),
           ("TP53", 999999, "R", "position hors sequence"),
           ("CE_GENE_N_EXISTE_PAS", 1, "M", "gene absent")]
    for gene, pos, wt, libelle in cas:
        try:
            verifie_residu(seqs, gene, pos, wt)
            raise AssertionError(f"{libelle} : le garde-fou n'a PAS leve")
        except AssertionError as e:
            if "n'a PAS leve" in str(e):
                raise
            print(f"{libelle:28s} -> leve : {str(e)[:60]}")

    # --- decalage d'isoforme simule : un off-by-one systematique ---
    # c'est exactement la forme que prend une erreur de transcrit
    seq = seqs["TP53"]
    decalages = 0
    for pos in range(2, 200):
        try:
            verifie_residu(seqs, "TP53", pos, seq[pos])   # wt de la position pos+1
        except AssertionError:
            decalages += 1
    assert decalages > 150, (
        f"seulement {decalages}/198 positions detectees sur un decalage de 1 : "
        f"le garde-fou ne detecterait pas un mauvais choix d'isoforme")
    print(f"decalage d'isoforme de 1 residu : {decalages}/198 positions detectees")

    # --- le garde-fou est-il CABLE et ATTEIGNABLE ? arbre syntaxique, deux cotes ---
    verifie_cablage()

    print("\nTEST 4 : PASSE")


if __name__ == "__main__":
    main()
