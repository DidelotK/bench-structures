"""Acces aux sequences proteiques, quelle que soit la forme du fichier.

Le depot contient DEUX fichiers nommes `sequences.json` de schemas incompatibles :

  * `data/uniprot/sequences.json` (analyse 01, 14 genes) : `{gene: {"accession", "length",
    "sequence"}}` — un dict par gene ;
  * `data/analyse02/proteome/sequences.json.gz` (20 211 genes) : `{gene: "SEQ"}` — une
    chaine nue, ecrite par `analyse-02-.../scripts/01_download_proteome.py`.

`03_score_esm.py` et `02_build_dataset.py` faisaient `seqs[gene]["sequence"]`, ce qui est
correct pour le premier fichier — c'est celui qu'ils lisent, et c'est pourquoi l'analyse 01
a tourne. Mais le seul fichier qui couvre tout le genome est le second, et l'y pointer
leverait `TypeError: string indices must be integers` des la premiere position.

Ce module ferme la classe de defaut pour de bon : un seul accesseur, tolerant aux deux
schemas, et qui echoue clairement sur un troisieme.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path


def charge(chemin: str | Path) -> dict:
    """Charge un fichier de sequences, gzip ou non."""
    chemin = Path(chemin)
    if chemin.suffix == ".gz":
        with gzip.open(chemin, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(chemin.read_text(encoding="utf-8"))


def sequence_de(seqs: dict, gene: str) -> str | None:
    """Rend la sequence du gene, ou None s'il est absent.

    Accepte les deux schemas du depot. Tout autre schema leve une erreur explicite
    plutot que de produire une sequence fausse.
    """
    v = seqs.get(gene)
    if v is None:
        return None
    if isinstance(v, str):
        return v
    if isinstance(v, dict):
        s = v.get("sequence")
        if isinstance(s, str):
            return s
        raise TypeError(
            f"{gene} : entree dict sans cle 'sequence' exploitable ({sorted(v)})")
    raise TypeError(
        f"{gene} : schema de sequence inconnu ({type(v).__name__}). Les seuls schemas "
        f"acceptes sont la chaine nue et le dict porteur de 'sequence'.")


def verifie_residu(seqs: dict, gene: str, pos: int, wt: str) -> None:
    """Echoue si le residu sauvage attendu ne correspond pas a la sequence.

    Garde-fou de la classe de defaut la plus dangereuse du depot : un decalage d'isoforme
    fait scorer la mauvaise position sans rien signaler. `02_build_dataset.py` le
    verifiait deja, mais `03_score_esm.py` ne le revalidait jamais — sa garantie reposait
    uniquement sur le fait que `02` avait utilise la meme source, ce qui cesse d'etre vrai
    des qu'on change de fichier de sequences.
    """
    s = sequence_de(seqs, gene)
    if s is None:
        raise AssertionError(f"{gene} absent du fichier de sequences")
    if not 1 <= pos <= len(s):
        raise AssertionError(
            f"{gene}:{pos} hors sequence (longueur {len(s)})")
    if s[pos - 1] != wt:
        raise AssertionError(
            f"{gene}:{pos} residu sauvage attendu {wt}, sequence porte {s[pos - 1]}. "
            f"Choix d'isoforme ou source de sequences incoherent avec le jeu de variants.")


def accession_de(seqs: dict, gene: str):
    """Accession UniProt si le schema la porte, sinon None.

    Le fichier genome-wide ne porte que des chaines nues : il n'a pas d'accession. Un
    appelant qui en a besoin doit traiter None, pas lever TypeError.
    """
    v = seqs.get(gene)
    return v.get("accession") if isinstance(v, dict) else None


def longueur_de(seqs: dict, gene: str):
    """Longueur de la sequence, mesuree et non lue : vraie pour les deux schemas."""
    sq = sequence_de(seqs, gene)
    return None if sq is None else len(sq)
