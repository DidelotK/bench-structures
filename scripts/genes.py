"""Panel de genes du cancer et accessions UniProt figees.

Les accessions sont ecrites en dur volontairement : c'est une decision de
reproductibilite. Resoudre « symbole de gene -> proteine » a la volee donnerait
un jeu de donnees different selon le jour ou tourne le script, parce que les
mappings UniProt evoluent. Les longueurs ne sont PAS ecrites en dur : elles sont
verifiees au telechargement et enregistrees dans data/uniprot/sequences.json.

Panel choisi avant tout calcul (voir QUESTION.md section 5).
"""

# symbole ClinVar -> (accession UniProt canonique, role, mecanisme attendu)
PANEL = {
    "TP53":   ("P04637", "suppresseur", "perte de fonction / effet dominant negatif"),
    "BRCA1":  ("P38398", "suppresseur", "perte de fonction (reparation HR)"),
    "BRCA2":  ("P51587", "suppresseur", "perte de fonction (reparation HR)"),
    "PTEN":   ("P60484", "suppresseur", "perte de fonction (phosphatase)"),
    "RB1":    ("P06400", "suppresseur", "perte de fonction (cycle cellulaire)"),
    "VHL":    ("P40337", "suppresseur", "perte de fonction (degradation HIF)"),
    "APC":    ("P25054", "suppresseur", "perte de fonction (voie Wnt)"),
    "ATM":    ("Q13315", "suppresseur", "perte de fonction (reponse aux cassures)"),
    "CDH1":   ("P12830", "suppresseur", "perte de fonction (adhesion)"),
    "STK11":  ("Q15831", "suppresseur", "perte de fonction (kinase LKB1)"),
    "MLH1":   ("P40692", "reparation MMR", "perte de fonction (mesappariements)"),
    "MSH2":   ("P43246", "reparation MMR", "perte de fonction (mesappariements)"),
    "KRAS":   ("P01116", "oncogene", "gain de fonction (GTPase bloquee active)"),
    "PIK3CA": ("P42336", "oncogene", "gain de fonction (kinase hyperactive)"),
}

GENES = sorted(PANEL)
ACCESSIONS = {g: PANEL[g][0] for g in PANEL}

# Niveaux de preuve ClinVar retenus (>= 2 etoiles). Fige dans QUESTION.md.
REVIEW_STATUS_OK = {
    "criteria provided, multiple submitters, no conflicts",  # 2 etoiles
    "reviewed by expert panel",                              # 3 etoiles
    "practice guideline",                                    # 4 etoiles
}

REVIEW_STARS = {
    "criteria provided, multiple submitters, no conflicts": 2,
    "reviewed by expert panel": 3,
    "practice guideline": 4,
}

# Code a 3 lettres -> 1 lettre, pour parser les HGVS proteiques de ClinVar.
AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def role_de(gene: str) -> str:
    """Role du gene, ou 'hors panel' s'il n'y est pas.

    Les scripts indexaient PANEL directement, ce qui leve KeyError des qu'un gene du jeu
    n'appartient pas au panel de 14 — exactement ce qui arrive quand le perimetre
    s'elargit.
    """
    e = PANEL.get(gene)
    return e[1] if e else "hors panel"


def mecanisme_de(gene: str) -> str:
    e = PANEL.get(gene)
    return e[2] if e else "non declare"
