"""Defaut : run_all.ps1 ne testait $LASTEXITCODE qu'apres l'etape 0.

$ErrorActionPreference = "Stop" n'arrete PAS sur le code de retour d'un executable natif.
Si le scoring du 650M mourait, la chaine enchainait et produisait un benchmark a un seul
modele, sans rien signaler.

CE QUE CE TEST COUVRE VRAIMENT, et c'est peu. Les blocs AVANT et APRES ci-dessous sont
deux extraits PowerShell ECRITS ICI, ni l'un ni l'autre tire de `run_all.ps1`. Ils
demontrent une semantique PowerShell qui n'etait pas en doute. Le seul contact avec le
vrai fichier, ce sont deux regex : aucun `^& $py ` nu, et au moins 11 `^Invoke-Etape`. Un
appel indente, un `& $PY`, ou un `Start-Process` passerait au travers. `run_all.ps1` n'est
jamais execute.

A noter aussi : le defaut ne concernait que Windows. `run_all.sh` avait deja
`set -euo pipefail`, donc la version Linux etait protegee depuis le debut.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
PS1 = RACINE / "run_all.ps1"

AVANT = """$ErrorActionPreference = "Stop"
$py = "cmd.exe"
& $py /c "exit 3"
Write-Output "ETAPE SUIVANTE ATTEINTE"
"""

APRES = """$ErrorActionPreference = "Stop"
$py = "cmd.exe"
function Invoke-Etape {
    param([string]$Libelle, [string[]]$Arguments)
    & $py @Arguments
    if ($LASTEXITCODE -ne 0) { throw "ETAPE EN ECHEC (code $LASTEXITCODE) : $Libelle." }
}
Invoke-Etape 'etape-qui-echoue' @('/c', 'exit 3')
Write-Output "ETAPE SUIVANTE ATTEINTE"
"""


def joue(script: str):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "t.ps1"
        f.write_text(script, encoding="utf-8")
        r = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass",
                            "-File", str(f)],
                           capture_output=True, text=True, timeout=120)
        return r.returncode, r.stdout + r.stderr


def main():
    code, out = joue(AVANT)
    print(f"AVANT : code de retour {code}, etape suivante atteinte = "
          f"{'ETAPE SUIVANTE ATTEINTE' in out}")
    assert "ETAPE SUIVANTE ATTEINTE" in out, \
        "le defaut ne se reproduit pas : la chaine aurait du continuer"

    code, out = joue(APRES)
    print(f"APRES : code de retour {code}, etape suivante atteinte = "
          f"{'ETAPE SUIVANTE ATTEINTE' in out}")
    assert "ETAPE SUIVANTE ATTEINTE" not in out, "la chaine a continue malgre l'echec"
    assert code != 0, "le script devrait sortir en erreur"
    assert "ETAPE EN ECHEC" in out, "le message d'echec est absent"

    # --- le vrai run_all.ps1 verifie CHAQUE etape ---
    src = PS1.read_text(encoding="utf-8")
    appels_nus = re.findall(r"^& \$py .*$", src, flags=re.M)
    assert not appels_nus, f"appels non verifies dans run_all.ps1 : {appels_nus}"
    etapes = re.findall(r"^Invoke-Etape ", src, flags=re.M)
    assert len(etapes) >= 11, f"seulement {len(etapes)} etapes verifiees"
    print(f"run_all.ps1 : {len(etapes)} etapes passent par Invoke-Etape, 0 appel nu")

    print("\nTEST 5 : PASSE")


if __name__ == "__main__":
    main()
