"""Regression introduite PAR un correctif : la boucle elargie levait KeyError.

En elargissant la boucle de `composition` a `set(df.gene.unique()) | set(GENES)` sans
toucher son corps, j'ai cree un chemin `PANEL[gene]` -> KeyError qui n'existait pas avant :
avant, la boucle ne voyait que des genes du panel. Le correctif creait donc le defaut qu'il
pretendait fermer, et il restait invisible tant que le perimetre restait etroit.

La relecture adverse de la phase C l'a trouve ; aucun de mes cinq premiers tests ne l'a vu,
parce qu'aucun n'executait ni n'inspectait `02_build_dataset.py`.
"""
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "scripts"))
from genes import PANEL, mecanisme_de, role_de            # noqa: E402
from sequences import accession_de, charge, longueur_de, sequence_de  # noqa: E402

PROTEOME = RACINE / "data" / "analyse02" / "proteome" / "sequences.json.gz"
HORS = "GCK"


def main():
    assert HORS not in PANEL, f"{HORS} est dans le panel, test a revoir"
    seqs = charge(PROTEOME)

    # --- AVANT : les quatre acces que faisait le corps de la boucle ---
    for expr, acces in (("PANEL[g][1]", lambda: PANEL[HORS][1]),
                        ("PANEL[g][2]", lambda: PANEL[HORS][2]),
                        ("PANEL[g][0]", lambda: PANEL[HORS][0])):
        try:
            acces()
            raise AssertionError(f"{expr} aurait du lever KeyError")
        except KeyError:
            print(f"AVANT : {expr} leve KeyError sur un gene hors panel")
    try:
        _ = seqs[HORS]["length"]
        raise AssertionError('SEQS[g]["length"] aurait du lever TypeError')
    except TypeError:
        print('AVANT : SEQS[g]["length"] leve TypeError sur le proteome a chaines nues')

    # --- APRES : les quatre accesseurs rendent une valeur exploitable ---
    assert role_de(HORS) == "hors panel"
    assert mecanisme_de(HORS) == "non declare"
    assert accession_de(seqs, HORS) is None, "pas d'accession dans le schema a chaines nues"
    lg = longueur_de(seqs, HORS)
    assert isinstance(lg, int) and lg > 100, lg
    assert lg == len(sequence_de(seqs, HORS)), "longueur mesuree incoherente"
    print(f"APRES : role='{role_de(HORS)}', accession=None, longueur={lg} aa (mesuree)")

    # les accesseurs marchent AUSSI sur le schema a dicts
    etroit = charge(RACINE / "data" / "uniprot" / "sequences.json")
    assert accession_de(etroit, "TP53") == "P04637", accession_de(etroit, "TP53")
    assert longueur_de(etroit, "TP53") == 393
    print("APRES : sur le schema a dicts, accession='P04637', longueur=393")

    # --- plus aucune indexation directe dans le corps de la boucle ---
    src = (RACINE / "scripts" / "02_build_dataset.py").read_text(encoding="utf-8")
    for motif in ("PANEL[gene]", 'SEQS[gene]["length"]', 'SEQS[gene]["accession"]'):
        assert motif not in src, f"02_build_dataset.py contient encore {motif}"
    src3 = (RACINE / "scripts" / "03_score_esm.py").read_text(encoding="utf-8")
    assert 'seqs[g]["sequence"]' not in src3, "03_score_esm.py indexe encore directement"
    print("APRES : plus aucune indexation directe dans 02 ni 03")

    print("\nTEST 6 : PASSE")


if __name__ == "__main__":
    main()
