"""Defaut : run_all.ps1 ne testait $LASTEXITCODE qu'apres l'etape 0.

$ErrorActionPreference = "Stop" n'arrete PAS sur le code de retour d'un executable natif.
Si le scoring du 650M mourait, la chaine enchainait et produisait un benchmark a un seul
modele, sans rien signaler.

CE QUE CE TEST COUVRE, apres reecriture. La premiere version etait du theatre : elle
comparait deux extraits PowerShell ECRITS DANS LE TEST, dont aucun ne venait de
`run_all.ps1`, et ne touchait le vrai fichier que par deux regex. Elle demontrait une
semantique PowerShell qui n'etait pas en doute.

Cette version applique le protocole de la session voisine, strictement plus fort que
« rouge avant, vert apres » :

  1. elle relit le VRAI `run_all.ps1` d'avant le correctif DANS GIT (commit 9503dfc) ;
  2. elle verifie d'abord que ce fichier porte bien les marqueurs du defaut - un appel
     `& $py` nu suivi d'aucun test de $LASTEXITCODE - pour qu'on ne puisse pas
     l'accuser d'avoir caricature l'ancien code afin de le faire echouer ;
  3. elle applique LA MEME transformation et LA MEME assertion aux deux versions :
     l'interpreteur est remplace par un bouchon qui echoue a l'etape 01, et on regarde
     si une etape POSTERIEURE est atteinte ;
  4. elle exige l'echec d'un cote et le succes de l'autre.

Cela prouve en meme temps que le defaut etait reel, que l'assertion le detecte, et que
l'ancien code n'a pas ete truque pour la demonstration. Les deux fichiers executes sont
les vrais, a une ligne pres : celle qui fixe `$py`.

A noter : le defaut ne concernait que Windows. `run_all.sh` avait deja
`set -euo pipefail`, donc la version Linux etait protegee depuis le debut. Ce test ne
couvre pas `run_all.sh`, et ne couvre pas non plus `run_all.ps1` de l'analyse 06, qui
n'a aucune etape d'analyse 06 - c'est un defaut connu, declare, non corrige.
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
BASE = "9503dfc"                       # le commit d'avant les correctifs
ETAPE_QUI_ECHOUE = "01_download"       # non gardee par l'ancien code
ETAPE_SUIVANTE = "02_build_dataset"    # ne doit pas etre atteinte apres l'echec

BOUCHON = """@echo off
echo %*>>"%VERROU_LOG%"
echo %*|findstr /C:"{etape}" >nul
if %errorlevel%==0 exit /b 3
exit /b 0
""".replace("{etape}", ETAPE_QUI_ECHOUE)


def source_avant():
    r = subprocess.run(["git", "show", f"{BASE}:run_all.ps1"], cwd=RACINE,
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise AssertionError(f"impossible de relire run_all.ps1 a {BASE} : {r.stderr}")
    return r.stdout


def marqueurs_du_defaut(src):
    """Les marqueurs qui etablissent que l'ancien code portait VRAIMENT le defaut.

    On ne se contente pas de « le correctif est absent » : on montre qu'il existe un
    appel natif nu, non suivi d'un test de code de retour.
    """
    lignes = src.splitlines()
    nus = []
    for i, l in enumerate(lignes):
        if re.match(r"^& \$py ", l.strip()):
            suite = " ".join(lignes[i + 1:i + 3])
            if "LASTEXITCODE" not in suite:
                nus.append(l.strip()[:60])
    return nus


def prepare(src, dossier):
    """Meme transformation des deux cotes : seul l'interpreteur est remplace."""
    bouchon = dossier / "faux_py.cmd"
    bouchon.write_text(BOUCHON, encoding="ascii")
    remplace, n = re.subn(r'^\$py = ".*"$', f'$py = "{bouchon}"'.replace("\\", "\\\\"),
                          src, count=1, flags=re.M)
    if n != 1:
        raise AssertionError("la ligne $py = ... n'a pas ete trouvee une fois et une seule")
    ps1 = dossier / "run_all.ps1"
    ps1.write_text(remplace, encoding="utf-8")
    return ps1


def etapes_atteintes(ps1, dossier):
    """L'assertion, identique des deux cotes : quelles etapes le bouchon a-t-il vues ?"""
    log = dossier / "etapes.log"
    env = dict(os.environ, VERROU_LOG=str(log))
    subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass",
                    "-File", str(ps1)],
                   cwd=dossier, env=env, capture_output=True, text=True, timeout=300)
    return log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""


def main():
    avant = source_avant()
    apres = (RACINE / "run_all.ps1").read_text(encoding="utf-8")

    # 2. l'ancien code porte-t-il bien le defaut ? (anti-caricature)
    nus = marqueurs_du_defaut(avant)
    assert nus, (f"run_all.ps1 a {BASE} ne contient aucun appel natif nu : le defaut "
                 f"decrit par ce test n'existait pas, l'epreuve serait un decor")
    assert '$ErrorActionPreference = "Stop"' in avant, (
        "l'ancien code n'a meme pas ErrorActionPreference : ce ne serait pas le defaut "
        "decrit, qui est que Stop NE SUFFIT PAS sur un executable natif")
    print(f"  marqueurs du defaut dans {BASE} : {len(nus)} appel(s) natif(s) nu(s), "
          f"dont {nus[0]}")
    assert not marqueurs_du_defaut(apres), (
        "le code actuel contient encore un appel natif nu non suivi de $LASTEXITCODE")

    # 3-4. meme transformation, meme assertion, des deux cotes
    resultats = {}
    with tempfile.TemporaryDirectory() as t:
        for nom, src in (("avant", avant), ("apres", apres)):
            d = Path(t) / nom
            d.mkdir()
            vues = etapes_atteintes(prepare(src, d), d)
            a_echoue = ETAPE_QUI_ECHOUE in vues
            a_continue = ETAPE_SUIVANTE in vues
            resultats[nom] = (a_echoue, a_continue)
            print(f"  {nom:5s} : etape {ETAPE_QUI_ECHOUE} atteinte={a_echoue}, "
                  f"etape suivante {ETAPE_SUIVANTE} atteinte={a_continue}")

    for nom in ("avant", "apres"):
        assert resultats[nom][0], (
            f"[{nom}] l'etape {ETAPE_QUI_ECHOUE} n'a jamais ete appelee : le bouchon n'a "
            f"pas ete pris, le test ne mesure rien")

    assert resultats["avant"][1], (
        f"[avant] la chaine s'est arretee alors que l'ancien code n'avait pas de garde : "
        f"le defaut ne se reproduit pas, donc cette epreuve ne prouve rien")
    assert not resultats["apres"][1], (
        f"[apres] la chaine a continue jusqu'a {ETAPE_SUIVANTE} apres l'echec de "
        f"{ETAPE_QUI_ECHOUE} : le garde-fou ne tient pas")
    print("  l'ancien code enchaine apres l'echec, le nouveau s'arrete : "
          "defaut reel, assertion valide, correctif effectif")


if __name__ == "__main__":
    main()
    print("test_05 OK")
