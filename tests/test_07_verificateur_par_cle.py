"""Le verificateur de rapport 07 rattache-t-il vraiment chaque nombre a une CLE ?

CE QUE CE TEST PROUVE, ET SUR QUOI IL PORTE
===========================================
La version precedente du verificateur demandait qu'un nombre du rapport se retrouve
quelque part dans results/*.json, sous une de ses mises en forme. Son controle negatif
est tombe a 72,0 % pour un seuil de 75 % : les entiers de trois chiffres etaient
devenus assez denses pour qu'une coquille d'un chiffre tombe souvent sur un autre
resultat reel. Le critere a ete remplace par « ce nombre vient de cette cle-la »,
appuye sur results/manifeste_nombres07.json.

Le protocole du depot (voir run_tests.py) veut qu'un test echoue sur le code d'avant et
passe sur celui d'apres. Ici le code d'avant est accessible dans git, mais il ne PEUT
pas etre execute sur l'etat actuel du depot : il echouait precisement sur son propre
controle negatif. Le test porte donc sur les quatre proprietes du nouveau critere,
chacune exercee en mutant une copie de travail - jamais le depot :

  1. une coquille d'un chiffre sur un nombre de tableau est rejetee ;
  2. une coquille sur une decimale est rejetee ;
  3. un manifeste absent ARRETE le verificateur, au lieu de le faire retomber sur un
     critere plus faible ;
  4. un manifeste perime, qui ne correspond plus a tables07.md, ARRETE aussi.

CE QU'IL NE PROUVE PAS
======================
Que le rapport dit vrai. Que la cle annoncee est la BONNE pour la phrase qui entoure le
nombre - un rendu du manifeste reste reutilisable ailleurs sans que rien ne s'en
apercoive. Ni qu'une erreur de SIGNE est attrapee : la comparaison porte sur la
grandeur, le motif d'extraction ne capturant pas le moins.
"""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
A07 = RACINE / "analyse-07-conservation-genome"
VERIF = A07 / "scripts" / "07_verifie_rapport07.py"
RAPPORT = A07 / "rapport-07-conservation-genome.md"
MANIFESTE = A07 / "results" / "manifeste_nombres07.json"


def lance(racine_tmp):
    r = subprocess.run([sys.executable, "-I", str(racine_tmp / VERIF.relative_to(RACINE))],
                       cwd=racine_tmp, capture_output=True, text=True, timeout=600)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def copie_de_travail(tmp):
    """Copie le strict necessaire : scripts, resultats et rapport de l'analyse 07."""
    dst = Path(tmp) / "depot"
    (dst / A07.relative_to(RACINE)).mkdir(parents=True)
    shutil.copytree(A07 / "scripts", dst / A07.relative_to(RACINE) / "scripts")
    shutil.copytree(A07 / "results", dst / A07.relative_to(RACINE) / "results")
    shutil.copy2(RAPPORT, dst / RAPPORT.relative_to(RACINE))
    for autre in ("analyse-05-conservation-orthologues",):
        src = RACINE / autre / "results"
        if src.exists():
            shutil.copytree(src, dst / autre / "results")
    return dst


def main():
    if not MANIFESTE.exists():
        sys.exit("ARRET : manifeste absent, lancer 06_tables07.py avant ce test.")

    with tempfile.TemporaryDirectory() as tmp:
        d = copie_de_travail(tmp)
        rap = d / RAPPORT.relative_to(RACINE)
        man = d / MANIFESTE.relative_to(RACINE)
        texte_sain = rap.read_text(encoding="utf-8")

        code, sortie = lance(d)
        assert code == 0, f"la copie de travail saine devrait passer :\n{sortie}"
        assert "viennent tous d'une cle" in sortie, sortie
        print("  reference : la copie saine passe")

        # 1 et 2 : deux coquilles d'un chiffre, sur un entier puis sur une decimale.
        for avant, apres in (("58 160", "58 161"), ("0,9915", "0,9916")):
            assert avant in texte_sain, f"{avant} absent du rapport, test a reecrire"
            rap.write_text(texte_sain.replace(avant, apres, 1), encoding="utf-8")
            code, sortie = lance(d)
            assert code != 0, f"coquille {avant} -> {apres} NON detectee :\n{sortie}"
            assert apres in sortie, f"le rejet ne nomme pas {apres} :\n{sortie}"
            print(f"  coquille {avant} -> {apres} : rejetee")
        rap.write_text(texte_sain, encoding="utf-8")

        # 3 : manifeste absent -> arret, et surtout pas un repli sur un critere plus
        # faible. C'est la regle du depot : un garde-fou qui ne peut pas verifier echoue.
        garde = man.read_text(encoding="utf-8")
        man.unlink()
        code, sortie = lance(d)
        assert code != 0, f"manifeste absent : le verificateur a quand meme passe :\n{sortie}"
        assert "absent" in sortie, sortie
        print("  manifeste absent : arret")

        # 4 : manifeste perime. On modifie tables07.md sans regenerer le manifeste ;
        # l'empreinte ne correspond plus.
        man.write_text(garde, encoding="utf-8")
        tab = d / A07.relative_to(RACINE) / "results" / "tables07.md"
        tab.write_bytes(tab.read_bytes() + b"\n")
        code, sortie = lance(d)
        assert code != 0, f"manifeste perime : le verificateur a passe :\n{sortie}"
        assert "ne correspond plus" in sortie, sortie
        print("  manifeste perime : arret")

        # 5 : le manifeste n'est pas cru sur parole. On y declare un rendu dont la cle
        # ne redonne pas ce rendu ; le verificateur doit le refuser.
        tab.write_bytes(tab.read_bytes()[:-1])
        m = json.loads(garde)
        cle_exemple = next(iter(m["rendus"]))
        m["rendus"]["999 999"] = dict(m["rendus"][cle_exemple])
        man.write_text(json.dumps(m, indent=1), encoding="utf-8")
        code, sortie = lance(d)
        assert code != 0, f"rendu mensonger accepte :\n{sortie}"
        assert "pas cru sur parole" in sortie or "ne se reproduisent pas" in sortie, sortie
        print("  rendu non reproductible depuis sa cle : rejete")

    print("OK : le verificateur rattache les nombres a une cle, et echoue quand il ne "
          "peut pas verifier.")


if __name__ == "__main__":
    main()
