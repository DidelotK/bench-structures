"""Defaut 3 : deux fichiers `sequences.json` de schemas incompatibles.

`data/uniprot/sequences.json` (analyse 01, 14 genes) porte des dicts ;
`data/analyse02/proteome/sequences.json.gz` (20 211 genes) porte des chaines nues.
`03_score_esm.py` et `02_build_dataset.py` faisaient `seqs[gene]["sequence"]`, correct
pour le premier - c'est celui qu'ils lisent - mais le seul fichier couvrant tout le genome
est le second, et l'y pointer leverait TypeError des la premiere position.

Ce test ECHOUE sur l'ancien motif d'acces et PASSE sur l'accesseur partage.
"""
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "scripts"))
from sequences import charge, sequence_de  # noqa: E402

PROTEOME = RACINE / "data" / "analyse02" / "proteome" / "sequences.json.gz"
UNIPROT = RACINE / "data" / "uniprot" / "sequences.json"


def main():
    if not PROTEOME.exists():
        raise SystemExit(f"fichier protéome absent : {PROTEOME}")
    large = charge(PROTEOME)
    etroit = charge(UNIPROT)
    print(f"protéome genome-wide : {len(large)} genes, "
          f"valeurs de type {type(next(iter(large.values()))).__name__}")
    print(f"uniprot analyse 01   : {len(etroit)} genes, "
          f"valeurs de type {type(next(iter(etroit.values()))).__name__}")
    assert len(large) > 20000, "le fichier genome-wide devrait porter >20 000 genes"
    assert all(isinstance(v, str) for v in large.values()), \
        "le fichier genome-wide devrait porter des chaines nues"

    # --- AVANT : l'ancien motif d'acces sur le fichier genome-wide ---
    gene = "TP53"
    leve = False
    try:
        _ = large[gene]["sequence"]
    except TypeError as e:
        leve = True
        print(f"\nAVANT : large['{gene}']['sequence'] leve TypeError -> {e}")
    assert leve, ("le defaut ne se reproduit pas : l'ancien motif d'acces aurait du "
                  "lever TypeError sur un fichier de chaines nues")

    # --- APRES : l'accesseur partage marche sur les DEUX schemas ---
    s_large = sequence_de(large, gene)
    s_etroit = sequence_de(etroit, gene)
    assert isinstance(s_large, str) and len(s_large) > 100, "sequence genome-wide invalide"
    assert s_large == s_etroit, \
        "les deux fichiers ne s'accordent pas sur TP53 : probleme d'isoforme"
    print(f"APRES : les deux schemas rendent la meme sequence ({len(s_large)} aa)")

    # un gene absent rend None, il ne leve pas
    assert sequence_de(large, "CE_GENE_N_EXISTE_PAS") is None
    # un schema inconnu leve explicitement
    try:
        sequence_de({"X": 42}, "X")
        raise AssertionError("un schema inconnu aurait du lever")
    except TypeError as e:
        print(f"APRES : schema inconnu -> {str(e)[:70]}")

    # --- le scorer utilise bien l'accesseur, plus l'indexation directe ---
    src = (RACINE / "scripts" / "03_score_esm.py").read_text(encoding="utf-8")
    assert 'seqs[gene]["sequence"]' not in src, \
        "03_score_esm.py indexe encore directement"
    assert "sequence_de(" in src, "03_score_esm.py n'utilise pas l'accesseur"
    src2 = (RACINE / "scripts" / "02_build_dataset.py").read_text(encoding="utf-8")
    assert 'SEQS[gene]["sequence"]' not in src2, \
        "02_build_dataset.py indexe encore directement"
    print("APRES : 03 et 02 passent par l'accesseur")

    print("\nTEST 2 : PASSE")


if __name__ == "__main__":
    main()
