"""Telecharge les dumps Compara de la release 116, de facon atomique et verifiable.

Deux fichiers, aucune requete REST :
  - Compara.116.protein_default.homologies.tsv.gz  (~10,7 Gio) : la relation d'orthologie
  - Compara.116.protein_default.aln.emf.gz         (~1,2 Gio)  : les MSA des arbres

Pourquoi le fichier COMPLET et non le fichier humain, qui fait 104 Mio : le fichier par
genome ne contient qu'un sous-ensemble arbitraire des homologies, et la paire
humain-souris est rangee du cote souris. Mesure faite avant le pre-enregistrement : un
orthologue de moins pour 12 genes du panel sur 14, et l'espece manquante est
`mus_musculus` et elle seule. La souris etant l'un des comparateurs les plus informatifs
pour la contrainte fonctionnelle humaine, son omission systematique biaiserait le score.
Les 10,7 Gio sont justifies par cela. Voir QUESTION-07.md section 2.

ATOMICITE. Un dump de plusieurs Gio interrompu ne doit jamais etre relu comme valide :
  - telechargement vers `<nom>.partiel`, repris par plage si le fichier existe deja ;
  - verification de la taille annoncee par le serveur ET de la somme MD5 publiee par
    Ensembl ;
  - renommage atomique seulement apres les deux ;
  - une marque `<nom>.valide` porte la somme verifiee ; sans elle, le fichier est
    reconsidere comme absent.

Le garde-fou ECHOUE quand il ne peut pas verifier. Si la somme publiee est introuvable,
le script s'arrete : il ne declare pas valide ce qu'il n'a pas pu controler.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/01_telecharge_dumps.py
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import AGENT, BASE_FTP, DUMPS, RELEASE, RESULTS  # noqa: E402

SOUS_DOSSIERS = {
    f"Compara.{RELEASE}.protein_default.homologies.tsv.gz": "tsv/ensembl-compara/homologies",
    f"Compara.{RELEASE}.protein_default.aln.emf.gz": "emf/ensembl-compara/homologies",
}


def curl(args, timeout):
    return subprocess.run(["curl", "-sS", "-A", AGENT, *args],
                          capture_output=True, text=True, timeout=timeout)


def taille_annoncee(url):
    r = curl(["-I", "--max-time", "60", url], 120)
    for l in r.stdout.splitlines():
        if l.lower().startswith("content-length:"):
            return int(l.split(":", 1)[1].strip())
    return None


def sommes_publiees(dossier):
    """Lit le fichier MD5SUM publie par Ensembl. Introuvable -> on s'arrete."""
    r = curl(["--max-time", "120", f"{BASE_FTP}/{dossier}/MD5SUM"], 180)
    if r.returncode != 0 or not r.stdout.strip():
        sys.exit(f"ARRET : MD5SUM introuvable pour {dossier}. Sans somme publiee on ne "
                 f"peut pas verifier le dump, et on ne declare pas valide ce qu'on n'a "
                 f"pas controle.")
    d = {}
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) >= 2:
            d[p[-1].lstrip("*")] = p[0].lower()
    return d


def md5(chemin, taille_totale):
    h = hashlib.md5()
    lus = 0
    t0 = time.time()
    with open(chemin, "rb") as fh:
        while True:
            bloc = fh.read(8 << 20)
            if not bloc:
                break
            h.update(bloc)
            lus += len(bloc)
            if taille_totale and lus % (512 << 20) < (8 << 20):
                print(f"      md5 {100 * lus / taille_totale:5.1f} %", flush=True)
    print(f"      md5 calcule en {time.time() - t0:.0f} s", flush=True)
    return h.hexdigest()


def telecharge(nom, dossier, attendue, somme_publiee):
    cible = DUMPS / nom
    marque = DUMPS / f"{nom}.valide"
    partiel = DUMPS / f"{nom}.partiel"
    url = f"{BASE_FTP}/{dossier}/{nom}"

    if cible.exists() and marque.exists():
        m = json.loads(marque.read_text(encoding="utf-8"))
        if m.get("md5") == somme_publiee and cible.stat().st_size == attendue:
            print(f"  {nom} : deja present et verifie")
            return m
        print(f"  {nom} : marque obsolete, on recommence")
        marque.unlink()
    if cible.exists() and not marque.exists():
        # Un fichier sans marque n'est PAS considere comme valide : il peut etre le
        # resultat d'un telechargement interrompu d'une execution precedente.
        print(f"  {nom} : present mais SANS marque de validation, repris comme partiel")
        cible.replace(partiel)

    t0 = time.time()
    deja = partiel.stat().st_size if partiel.exists() else 0
    if deja:
        print(f"  {nom} : reprise a {deja / 2**30:.2f} Gio")
    print(f"  {nom} : telechargement de {attendue / 2**30:.2f} Gio ...", flush=True)
    r = subprocess.run(["curl", "-sS", "-A", AGENT, "-C", "-", "--retry", "5",
                        "--retry-delay", "5", "--retry-all-errors",
                        "--max-time", "14400", "-o", str(partiel), url],
                       capture_output=True, text=True, timeout=14700)
    duree = time.time() - t0
    if r.returncode != 0:
        sys.exit(f"ARRET : curl a echoue sur {nom} (code {r.returncode}) {r.stderr[:300]}")

    obtenue = partiel.stat().st_size
    if obtenue != attendue:
        sys.exit(f"ARRET : {nom} fait {obtenue} octets, le serveur en annonce {attendue}. "
                 f"Telechargement incomplet, le fichier partiel est conserve pour reprise.")
    print(f"    taille conforme ; verification de la somme MD5 publiee ...", flush=True)
    calculee = md5(partiel, attendue)
    if calculee != somme_publiee:
        partiel.unlink()
        sys.exit(f"ARRET : somme MD5 de {nom} = {calculee}, Ensembl publie "
                 f"{somme_publiee}. Fichier corrompu, supprime.")

    os.replace(partiel, cible)
    info = {"url": url, "taille_annoncee": attendue, "taille_obtenue": obtenue,
            "md5_publie": somme_publiee, "md5_calcule": calculee,
            "duree_s": round(duree, 1),
            "debit_Mio_s": round(obtenue / 2**20 / max(duree, 1e-9), 2),
            "horodatage_utc": datetime.now(timezone.utc).isoformat()}
    marque.write_text(json.dumps(info, indent=2), encoding="utf-8")
    print(f"    VALIDE : {obtenue / 2**30:.2f} Gio en {duree / 60:.1f} min "
          f"({info['debit_Mio_s']} Mio/s), md5 conforme")
    return info


def main():
    print(f"Dumps Compara release {RELEASE} -> {DUMPS}")
    print("Aucune requete REST. Identifiant client generique, sans donnee personnelle.\n")
    prov = {"release": RELEASE, "agent": AGENT, "fichiers": {}}
    for nom, dossier in SOUS_DOSSIERS.items():
        attendue = taille_annoncee(f"{BASE_FTP}/{dossier}/{nom}")
        if attendue is None:
            sys.exit(f"ARRET : le serveur n'annonce pas de taille pour {nom}. "
                     f"Sans taille annoncee, une interruption serait indetectable.")
        sommes = sommes_publiees(dossier)
        if nom not in sommes:
            sys.exit(f"ARRET : {nom} absent du MD5SUM de {dossier}.")
        prov["fichiers"][nom] = telecharge(nom, dossier, attendue, sommes[nom])

    (RESULTS / "provenance07_dumps.json").write_text(
        json.dumps(prov, indent=2), encoding="utf-8")
    print(f"\n{RESULTS / 'provenance07_dumps.json'}")


if __name__ == "__main__":
    main()
