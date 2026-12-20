"""Verrou avant lancement : rejoue la phase B SUR LE CODE CORRIGE DE LA PHASE C.

Trois passes de relecture ont chacune trouve des defauts dans les correctifs de la
precedente. Plutot qu'une quatrieme lecture, ce script re-execute la chaine et verifie
quatre points par EXECUTION :

  1. les valeurs publiees de l'analyse 01 se reproduisent a 0 difference ;
  2. un run interrompu puis repris est IDENTIQUE a un run continu ;
  3. aucun variant ne termine sans score ;
  4. un cache de lots PERIMES est declare perime et rescore, et non saute en silence.

Le point 4 est le cas ou le defaut A1 etait arme : les lots etaient nommes par index de
position, et le repertoire contenait ceux d'un scoring avorte d'avant l'exclusion
d'isoforme. Les frontieres de lots ayant glisse, les fichiers existaient toujours et
auraient ete declares « deja en cache ».

Rejouer :
    .venv\\Scripts\\python.exe -I -u tests\\verrou_phase_b.py

Il n'ecrit que dans un dossier d'essai et dans data/analyse06_verrou/ ; ni le cache ni les
resultats du run complet ne sont touches.
"""
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
PY = str(RACINE / ".venv" / "Scripts" / "python.exe")
A06 = RACINE / "analyse-06-clinvar-complet"
SOUS = "analyse06_verrou"
CACHE = RACINE / "data" / SOUS / "scores" / "esm2_t33_650M_UR50D"
ESSAI = Path(os.environ.get("TEMP", "/tmp")) / "verrou_phase_b"
N_GENES = 300
LOT = 300

ECHECS = []


def titre(t):
    print("\n" + "=" * 72)
    print(f"  {t}")
    print("=" * 72)


def env():
    return dict(os.environ,
                BENCH_A06_SOUS_DOSSIER=SOUS,
                BENCH_A06_RESULTS=str(ESSAI / "results"),
                BENCH_DATA_DIR=str(RACINE / "data"),
                HF_HOME=str(RACINE / "data" / "hf_cache"))


def lance(script, *args, attendre=True):
    r = subprocess.run([PY, "-I", "-u", str(A06 / "scripts" / script), *args],
                       cwd=A06, env=env(), capture_output=True, text=True, timeout=3600)
    if attendre and r.returncode != 0:
        print(r.stdout[-3000:])
        print(r.stderr[-3000:])
        raise SystemExit(f"{script} a echoue (code {r.returncode})")
    return r


def charge_cache():
    """Lit le cache PAR LE MANIFESTE, comme le fait l'evaluateur.

    La premiere version de ce verrou globait `lot_*.json.gz`, donc sa « reference »
    incluait les lots perimes qu'elle venait elle-meme de deposer : elle comparait un run
    continu contamine a une reprise propre, et declarait un echec qui n'en etait pas un.
    """
    man = CACHE / "manifeste.json"
    if not man.exists():
        return {}
    d = {}
    for nom in json.loads(man.read_text(encoding="utf-8"))["lots"]:
        f = CACHE / nom
        if f.exists():
            with gzip.open(f, "rt", encoding="utf-8") as fh:
                d.update(json.load(fh))
    return d


def verifie(nom, condition, detail=""):
    print(f"  [{'OK ' if condition else 'ECHEC'}] {nom}" + (f" — {detail}" if detail else ""))
    if not condition:
        ECHECS.append(nom)


# ----------------------------------------------------------------- point 1
def point1_valeurs_publiees():
    titre("POINT 1 — les valeurs publiees de l'analyse 01 se reproduisent-elles ?")
    ignorees = {"n_genes_variance_nulle_ecartes", "genes_variance_nulle_ecartes",
                "n_genes_retenus_pour_Q", "n_genes_a_variance_non_nulle"}

    def diff(a, b, c=""):
        d = []
        if isinstance(a, dict):
            for k in set(a) | set(b):
                if k in ignorees:
                    continue
                if k not in a or k not in b:
                    d.append(f"{c}/{k} absent d'un cote")
                else:
                    d += diff(a[k], b[k], f"{c}/{k}")
        elif isinstance(a, list):
            if len(a) != len(b):
                d.append(f"{c} longueur {len(a)} -> {len(b)}")
            else:
                for i, (u, v) in enumerate(zip(a, b)):
                    d += diff(u, v, f"{c}[{i}]")
        elif a != b:
            d.append(f"{c} : {a} -> {b}")
        return d

    for script, sortie in (("08_heterogeneite.py", "heterogeneite.json"),
                           ("09_bootstrap_grappe.py", "bootstrap_grappe.json")):
        f = RACINE / "results" / sortie
        avant = json.loads(f.read_text(encoding="utf-8"))
        r = subprocess.run([PY, "-I", "-u", str(RACINE / "scripts" / script)],
                           cwd=RACINE, env=env(), capture_output=True, text=True,
                           timeout=3600)
        if r.returncode != 0:
            print(r.stdout[-2000:], r.stderr[-2000:])
            verifie(f"{script} tourne", False)
            continue
        apres = json.loads(f.read_text(encoding="utf-8"))
        d = diff(avant, apres)
        verifie(f"{sortie} a 0 difference", not d,
                "identique" if not d else f"{len(d)} difference(s) : {d[:3]}")


# ----------------------------------------------------------------- jeu reduit
def construis_jeu():
    titre("Jeu a echelle reduite")
    if ESSAI.exists():
        shutil.rmtree(ESSAI)
    (ESSAI / "results").mkdir(parents=True)
    shutil.copy(A06 / "results" / "diagnostic_isoforme.json", ESSAI / "results")
    r = lance("01_dataset06.py", "--genes", str(N_GENES))
    for l in r.stdout.splitlines():
        if "ECHELLE REDUITE" in l or "isoforme douteuse" in l or "retenus" in l:
            print("  " + l.strip())


# ----------------------------------------------------------------- point 4
def point4_cache_perime():
    titre("POINT 4 — un cache de lots PERIMES est-il declare perime et rescore ?")
    if CACHE.exists():
        shutil.rmtree(CACHE)
    CACHE.mkdir(parents=True)
    # fabrique exactement la situation de A1 : des lots nommes a l'ancienne, au contenu
    # correspondant a un AUTRE jeu de positions
    for k in range(4):
        faux = {f"GENE_BIDON_{k}:{i}": {"lp": [0.0] * 20, "entropy": 1.0}
                for i in range(5)}
        with gzip.open(CACHE / f"lot_{k:04d}.json.gz", "wt", encoding="utf-8") as fh:
            json.dump(faux, fh)
    print(f"  {len(list(CACHE.glob('lot_*.json.gz')))} lot(s) perime(s) deposes "
          f"(nommage par index, contenu d'un autre jeu)")

    r = lance("02_score06.py", "--lot", str(LOT))
    signale = "perime" in r.stdout
    verifie("les lots perimes sont signales", signale,
            next((l.strip()[:90] for l in r.stdout.splitlines() if "perime" in l), ""))
    saute = [l for l in r.stdout.splitlines() if "deja en cache" in l]
    verifie("aucun lot perime n'est compte comme deja en cache",
            bool(saute) and " 0 deja en cache" in saute[0], saute[0].strip() if saute else "")

    # les faux lots ne doivent pas avoir ete relus
    cache = charge_cache()
    verifie("le contenu bidon n'entre pas dans le cache que l'evaluateur lira",
            bool(cache) and not any(k.startswith("GENE_BIDON") for k in cache),
            f"{len(cache)} positions au manifeste")
    verifie("les fichiers perimes sont toujours sur le disque mais hors manifeste",
            (CACHE / "lot_0000.json.gz").exists()
            and "lot_0000.json.gz" not in json.loads(
                (CACHE / "manifeste.json").read_text(encoding="utf-8"))["lots"],
            "ils ne sont ni relus ni supprimes")
    return r


# ----------------------------------------------------------------- points 2 et 3
def points2et3():
    titre("POINT 2 — un run interrompu puis repris est-il identique a un run continu ?")
    reference = charge_cache()
    ref_dir = ESSAI / "cache_reference"
    if ref_dir.exists():
        shutil.rmtree(ref_dir)
    shutil.copytree(CACHE, ref_dir)
    print(f"  reference : {len(reference)} positions, "
          f"{len(list(ref_dir.glob('lot_*.json.gz')))} lots")

    # repart de zero et tue en cours de route
    shutil.rmtree(CACHE)
    CACHE.mkdir(parents=True)
    proc = subprocess.Popen(
        [PY, "-I", "-u", str(A06 / "scripts" / "02_score06.py"), "--lot", str(LOT)],
        cwd=A06, env=env(), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(14)
    proc.kill()
    proc.wait(timeout=60)
    survivants = len(list(CACHE.glob("lot_*.json.gz")))
    print(f"  processus tue apres 14 s ; {survivants} lot(s) survivant(s)")
    verifie("l'interruption est bien survenue en cours de route",
            0 < survivants < len(list(ref_dir.glob('lot_*.json.gz'))),
            f"{survivants} lots sur {len(list(ref_dir.glob('lot_*.json.gz')))}")

    lance("02_score06.py", "--lot", str(LOT))
    repris = charge_cache()

    verifie("meme nombre de positions", len(repris) == len(reference),
            f"{len(repris)} contre {len(reference)}")
    memes_cles = set(repris) == set(reference)
    verifie("memes positions", memes_cles)
    ecart = 0.0
    n_diff = 0
    if memes_cles:
        for k in reference:
            a, b = reference[k], repris[k]
            if json.dumps(a, sort_keys=True) != json.dumps(b, sort_keys=True):
                n_diff += 1
                la, lb = a.get("lp", []), b.get("lp", [])
                if len(la) == len(lb):
                    ecart = max([ecart] + [abs(x - y) for x, y in zip(la, lb)])
    # Exiger memes_cles : sinon ce controle passait SANS avoir rien compare, la boucle
    # etant sautee et n_diff restant a 0. Un verrou qui passe a vide est pire qu'absent.
    verifie("reprise identique au run continu, bit a bit",
            memes_cles and n_diff == 0,
            f"{len(reference) if memes_cles else 0} positions reellement comparees, "
            f"{n_diff} differente(s), ecart numerique maximal {ecart:.3e}")

    titre("POINT 3 — un variant peut-il terminer sans score ?")
    r = lance("03_evaluate06.py")
    ligne = next((l for l in r.stdout.splitlines() if "variants scores sur" in l), "")
    print("  " + ligne.strip())
    n1, n2 = (ligne.split()[0], ligne.split()[-1]) if ligne else ("", "")
    verifie("tous les variants ont un score", bool(ligne) and n1 == n2,
            f"{n1} sur {n2}")
    verifie("l'evaluation va jusqu'au bout sans planter", r.returncode == 0)
    r4 = lance("04_tables06.py")
    verifie("les tableaux sont produits",
            (ESSAI / "results" / "tables06.md").exists())
    return r


def main():
    print(__doc__.split("Rejouer")[0].strip())
    point1_valeurs_publiees()
    construis_jeu()
    point4_cache_perime()
    points2et3()

    titre("RESULTAT")
    if ECHECS:
        print(f"{len(ECHECS)} point(s) EN ECHEC :")
        for e in ECHECS:
            print(f"  - {e}")
        sys.exit(1)
    print("Les quatre points sont verts.")


if __name__ == "__main__":
    main()
