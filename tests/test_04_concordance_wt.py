"""Defaut : `03_score_esm.py` ne revalidait jamais la concordance residu sauvage/sequence.

`02_build_dataset.py` la verifiait, mais `03` ne la revalidait pas : sa garantie reposait
uniquement sur le fait que `02` avait utilise la MEME source de sequences. Des qu'on change
de fichier (et le seul fichier couvrant tout le genome est l'autre), un decalage d'isoforme
ferait scorer la mauvaise position **sans rien signaler** : le modele rendrait un log-odds
parfaitement plausible pour un variant qui n'existe pas.

CE QUE CE TEST COUVRE VRAIMENT. Sa partie solide est un test unitaire de
`verifie_residu` : un residu faux, une position hors sequence, un gene absent, et surtout
un decalage d'isoforme de 1 residu detecte sur 180 des 198 positions essayees.

Sa partie faible, qu'il faut connaitre : la verification que le garde-fou est bien CABLE
dans la boucle de scoring n'est qu'une REGEX SUR LE SOURCE. Elle passerait si l'appel
etait commente ou place sous un `if False:`. Il n'y a aucune couverture de bout en bout.

Ce qu'il NE couvre PAS DU TOUT : `analyse-06/scripts/02_score06.py`, le scorer qui tourne
sur 62 000 variants, n'appelle pas `verifie_residu` et n'est pas teste ici.
"""
import re
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "scripts"))
from sequences import charge, verifie_residu  # noqa: E402

PROTEOME = RACINE / "data" / "analyse02" / "proteome" / "sequences.json.gz"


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

    # --- le garde-fou est appele DANS la boucle de scoring, pas seulement importe ---
    src = (RACINE / "scripts" / "03_score_esm.py").read_text(encoding="utf-8")
    m = re.search(r"for bstart in range\(0, len\(restantes\)", src)
    assert m, "la boucle de scoring a change de forme, test a revoir"
    corps = src[m.start():m.start() + 2500]
    assert "verifie_residu(" in corps, \
        "verifie_residu n'est pas appele dans la boucle de scoring"
    assert "wt_attendu" in corps, "le residu attendu n'est pas consulte dans la boucle"
    print("03_score_esm.py : verifie_residu appele dans la boucle de scoring")

    print("\nTEST 4 : PASSE")


if __name__ == "__main__":
    main()
