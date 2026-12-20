"""IC sur la DIFFERENCE entre tailles de modele, pour les comparaisons qui en dependent.

POURQUOI CE SCRIPT EXISTE. `04_evaluate07.py` rend un tableau d'accord entre 650M et 3B
qui se lit « H2 : verdicts differents ». Tel quel, c'est exactement la faute que l'analyse
06 a du retirer : deux estimations PONCTUELLES comparees a un seuil, sans quantification
de l'incertitude, presentees comme une inversion. Le commit f344c1f du depot dit comment
cela s'est passe la-bas ; ici le calcul est fait AVANT d'ecrire le rapport.

CE QUE LE SCRIPT CALCULE, et ce qu'il ne calcule pas. Il ne change aucun verdict
pre-enregistre et n'en cree aucun : l'amendement du 20 decembre fixe la regle de decision
sur les cinq comparaisons, et elle reste celle de `04_evaluate07.py`. Il repond a une
question distincte, posee apres coup et declaree comme telle : **la difference entre les
deux tailles est-elle etablie ?**

APPARIEMENT. Les genes sont reechantillonnes UNE SEULE FOIS par tirage et les deux
modeles recalcules sur LE MEME rechantillon. Les deux ecarts sont donc apparies par gene,
et la variance de leur difference n'est pas la somme de leurs variances. Les traiter
comme independants la surestimerait, et conclurait « difference non etablie » pour une
mauvaise raison - ce qui serait juste par accident, et faux en methode.

Seules les comparaisons dont les deux membres NE dependent PAS tous deux de la meme
quantite fixe sont concernees : H3 (deux scores de conservation) et H4b (conservation
contre null) ne font pas intervenir ESM-2, leur ecart est identique aux deux tailles par
construction, et le script le verifie au lieu de le supposer.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/05_ic_tailles07.py
"""
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI))
from paths07 import PROCESSED, RESULTS  # noqa: E402


def _charge_evaluate():
    """Importe 04_evaluate07.py pour en reprendre AurocPondere, construis et scores_esm.

    Les reecrire ici introduirait un ecart non declare entre le calcul de l'IC et celui
    des AUROC qu'il commente. Le nom du module commence par un chiffre, d'ou importlib.
    """
    spec = importlib.util.spec_from_file_location("ev07", ICI / "04_evaluate07.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EV = _charge_evaluate()

PROFONDEUR = EV.PROFONDEUR_PRIMAIRE
SEED, N_BOOT = EV.SEED, EV.N_BOOT
MARGE, ALPHA = EV.MARGE, EV.ALPHA

# Les comparaisons dont au moins un membre vient d'ESM-2 : les seules qui puissent
# differer d'une taille a l'autre.
DEPENDANTES = {cle: (a, b, restreint)
               for cle, _, a, b, restreint in EV.COMPARAISONS
               if a.startswith("score_") and a != "score_gene_null"}


def main():
    cons = json.loads(gzip.open(PROCESSED / "conservation_genome.json.gz",
                                "rt", encoding="utf-8").read())
    lignes = cons[PROFONDEUR]
    # Meme appariement que 04_evaluate07.py, et repris de lui : ce script portait le
    # MEME defaut de clef « gene:pos », donc le meme log-odds attribue a la mauvaise
    # substitution pour 5 741 variants.
    EV.apparie_variants(lignes)

    gene = np.array([x["gene"] for x in lignes])
    label = np.array([x["label"] for x in lignes], dtype=np.int64)
    gu, gi = np.unique(gene, return_inverse=True)
    K = len(gu)

    somme = np.bincount(gi, weights=label, minlength=K)
    total = np.bincount(gi, minlength=K).astype(np.float64)
    p_global = float(label.mean())
    null = (somme[gi] - label + ALPHA * p_global) / (total[gi] - 1 + ALPHA)
    deux_classes = (somme[gi] > 0) & (somme[gi] < total[gi])

    fixes = {
        "cons_jsd": np.array([x["cons_jsd"] for x in lignes]),
        "cons_entropie": np.array([x["cons_entropie"] for x in lignes]),
        "cons_freq_mutant": np.array([x["cons_freq_mutant"] for x in lignes]),
        "score_gene_null": null,
    }

    par_modele = {}
    for nom, court in EV.MODELES.items():
        print(f"  chargement des scores {nom}", flush=True)
        s = EV.construis(lignes, EV.scores_esm(court, None))
        manquants = int(np.isnan(s["score_esm"]).sum())
        if manquants:
            sys.exit(f"ARRET : {manquants} variant(s) sans score ESM-2 pour {nom}.")
        par_modele[nom] = s

    sortie = {
        "avertissement": "IC calcule APRES avoir vu les estimations ponctuelles de "
                         "04_evaluate07.py. Ne change aucun verdict pre-enregistre ; "
                         "repond a la seule question : la difference entre tailles "
                         "est-elle etablie ?",
        "profondeur": int(PROFONDEUR), "n_bootstrap": N_BOOT, "seed": SEED,
        "marge": MARGE, "n_genes": K,
        "appariement": "un seul rechantillon de genes par tirage, applique aux deux "
                       "modeles",
        "comparaisons": {},
    }

    for cle, (a, b, restreint) in DEPENDANTES.items():
        m = deux_classes if restreint else np.ones(len(lignes), bool)
        y, ga = label[m], gi[m]
        gum = np.unique(ga)
        carte = {g: i for i, g in enumerate(gum)}
        gl = np.array([carte[g] for g in ga])

        def f(col):
            return EV.AurocPondere(col[m], y)

        fa = {t: f(par_modele[t][a]) for t in EV.MODELES}
        fb = (f(fixes[b]) if b in fixes
              else {t: f(par_modele[t][b]) for t in EV.MODELES})
        un = np.ones(int(m.sum()))

        def ecart(t, w):
            second = fb(w) if callable(fb) else fb[t](w)
            return fa[t](w) - second

        point = {t: ecart(t, un) for t in EV.MODELES}
        rng = np.random.default_rng(SEED)
        tirages = {t: np.empty(N_BOOT) for t in EV.MODELES}
        for i in range(N_BOOT):
            # UN SEUL tirage de genes, applique aux deux tailles : c'est tout l'objet
            # du script.
            w = np.bincount(rng.integers(0, len(gum), len(gum)),
                            minlength=len(gum)).astype(np.float64)[gl]
            for t in EV.MODELES:
                tirages[t][i] = ecart(t, w)
        diff = tirages["3B"] - tirages["650M"]
        finis = np.isfinite(diff)
        part = float(finis.mean())

        bloc = {"libelle": f"{a} contre {b}",
                "ecart_650M": point["650M"], "ecart_3B": point["3B"],
                "difference_3B_moins_650M": point["3B"] - point["650M"],
                "part_tirages_finis": part}
        if part < 0.90:
            bloc["verdict_difference"] = "non evaluable"
        else:
            lo, hi = (float(np.percentile(diff[finis], 2.5)),
                      float(np.percentile(diff[finis], 97.5)))
            bloc["ic95_difference"] = [lo, hi]
            bloc["ic_contient_zero"] = bool(lo <= 0 <= hi)
            bloc["verdict_difference"] = ("difference NON etablie : l'IC contient zero"
                                          if lo <= 0 <= hi else
                                          "difference etablie : l'IC exclut zero")
            for t in EV.MODELES:
                q = tirages[t][np.isfinite(tirages[t])]
                ic = [float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]
                bloc[f"ic95_{t}"] = ic
                # La question qui a fait retirer H3 en analyse 06 : l'IC de CHAQUE
                # taille enjambe-t-il la bande d'equivalence ? Si oui, le verdict de
                # cette taille n'est pas etabli, independamment de l'autre.
                # Drapeau a TROIS etats, et non un booleen. La version booleenne
                # rendait False aussi bien pour un IC entierement DANS la bande
                # (equivalence etablie) que pour un IC entierement DEHORS (difference
                # etablie) : deux situations opposees sous la meme valeur. Defaut
                # latent releve par une relecture adverse ; aucun chiffre publie n'en
                # dependait, mais un garde-fou ambigu ne garde rien.
                enjambe = (ic[0] < -MARGE < ic[1]) or (ic[0] < MARGE < ic[1])
                bloc[f"etat_{t}"] = (
                    "non etabli : l'IC enjambe une borne de la bande" if enjambe else
                    "equivalence etablie : l'IC tient dans la bande"
                    if -MARGE <= ic[0] and ic[1] <= MARGE else
                    "difference etablie : l'IC est entierement hors de la bande")
                bloc[f"ic_{t}_enjambe_la_bande"] = bool(enjambe)
        sortie["comparaisons"][cle] = bloc
        print(f"  {cle:4s} 650M {point['650M']:+.4f}  3B {point['3B']:+.4f}  "
              f"diff {point['3B'] - point['650M']:+.4f}  "
              f"{bloc.get('ic95_difference')}  {bloc['verdict_difference']}", flush=True)

    # --- H4a MOINS H4b : l'asymetrie, testee au lieu d'etre deduite -----------------
    # DEFAUT CORRIGE ICI, trouve par une relecture adverse. H4a est « atteinte » et H4b
    # « indeterminee » ; en conclure que le null « separe les deux predicteurs » est le
    # raisonnement « un test significatif contre un test non significatif donc les deux
    # different », qui est faux et que ce depot a deja du retirer une fois (H3 de
    # l'analyse 06). Ce qu'il faut est l'IC de leur DIFFERENCE, appariee.
    #
    # Cette difference se simplifie : (ESM - null) - (conservation - null) = ESM -
    # conservation, sur le sous-ensemble a deux classes. C'est donc H1 restreint a ce
    # sous-ensemble, et la comparaison est parfaitement appariee - memes variants,
    # memes grappes, meme tirage.
    m = deux_classes
    y, ga = label[m], gi[m]
    gum = np.unique(ga)
    carte = {g: i for i, g in enumerate(gum)}
    gl = np.array([carte[g] for g in ga])
    un = np.ones(int(m.sum()))
    f_cons = EV.AurocPondere(fixes["cons_jsd"][m], y)
    sortie["H4a_moins_H4b"] = {
        "libelle": "(ESM-2 - null) - (conservation - null), soit ESM-2 - conservation "
                   "sur les genes a deux classes",
        "n_variants": int(m.sum()), "n_genes": int(len(gum)),
        "note": "H4a et H4b partagent le meme null : leur difference ne depend plus de "
                "lui. Un IC qui contient zero signifie que l'asymetrie entre les deux "
                "verdicts n'est PAS etablie.",
        "modeles": {},
    }
    for t in EV.MODELES:
        f_esm = EV.AurocPondere(par_modele[t]["score_esm"][m], y)
        point = f_esm(un) - f_cons(un)
        rng = np.random.default_rng(SEED)
        tir = np.empty(N_BOOT)
        for i in range(N_BOOT):
            w = np.bincount(rng.integers(0, len(gum), len(gum)),
                            minlength=len(gum)).astype(np.float64)[gl]
            tir[i] = f_esm(w) - f_cons(w)
        fin = np.isfinite(tir)
        lo, hi = (float(np.percentile(tir[fin], 2.5)),
                  float(np.percentile(tir[fin], 97.5)))
        sortie["H4a_moins_H4b"]["modeles"][t] = {
            "difference": point, "ic95": [lo, hi],
            "part_tirages_finis": float(fin.mean()),
            "ic_contient_zero": bool(lo <= 0 <= hi),
            "verdict": EV.verdict(lo, hi, MARGE),
        }
        print(f"  H4a-H4b {t:4s} {point:+.4f}  [{lo:+.4f} ; {hi:+.4f}]  "
              f"zero dans l'IC : {bool(lo <= 0 <= hi)}  -> {EV.verdict(lo, hi, MARGE)}",
              flush=True)

    # Les comparaisons sans ESM-2 : leur ecart DOIT etre identique aux deux tailles.
    # On le verifie au lieu de l'affirmer - un garde-fou qui ne peut pas verifier doit
    # echouer, pas passer (QUESTION-07, section 8).
    ev = json.loads((RESULTS / "evaluation07.json").read_text(encoding="utf-8"))
    acc = ev["profondeurs"][PROFONDEUR]["accord_tailles"]
    independantes = {c: acc[c]["ecart_des_deltas"] for c in acc if c not in DEPENDANTES}
    for c, e in independantes.items():
        if e != 0.0:
            sys.exit(f"ARRET : {c} ne fait pas intervenir ESM-2, son ecart devrait etre "
                     f"identique aux deux tailles, or il differe de {e}.")
    sortie["sans_esm2_ecart_nul_verifie"] = sorted(independantes)

    (RESULTS / "ic_tailles07.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{RESULTS / 'ic_tailles07.json'}")


if __name__ == "__main__":
    main()
