# bench-structures — benchmark independant de modeles proteiques ouverts

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25533577.svg)](https://doi.org/10.5281/zenodo.25533577)

Evaluation zero-shot de **ESM-2** sur la prediction de l'effet des variants faux-sens
dans des genes du cancer, a partir de **ClinVar** (donnees publiques uniquement), puis
analyse de la structure meme des etiquettes de ClinVar.

> **English summary.** A zero-shot benchmark of **ESM-2** on missense variant effect
> prediction, built from public **ClinVar** data only, plus an analysis of the structure
> of ClinVar's own labels. Every question is pre-registered with its thresholds before any
> computation, amendments are append-only and dated, and no threshold has been moved after
> seeing a result. Each report is machine-checked: every number in it must come from a
> **named key** in `results/*.json`, and a negative control measures how many corrupted
> digits the checker rejects. Two notable methodological results: two independent
> implementations of the same conservation computation **diverge as the available
> information thins out** (94.8 % identical scores on the best-sampled genes, 57.9 % at the
> ortholog floor), and one pre-registered question was shown **undecidable for a structural
> reason rather than for lack of data**. No clinical conclusion is drawn: this evaluates
> models and a database, not patients.

Sous-projet de [`recherche-bio`](../README.md). Machine : RTX 5090 (Blackwell sm_120),
32 Go de VRAM, Windows 11, Python 3.12.

## Ce que ce dépôt ne dit pas

- **Aucun avis médical sur un variant particulier**, et aucune conclusion clinique. Ce
  dépôt évalue des modèles et la structure d'une base de données.
- **Rien sur les variants hors périmètre.** Les règles d'inclusion sont écrites, les
  exclusions comptées motif par motif, et leur bilan doit boucler — un variant non évalué
  est un variant nommé, jamais un variant oublié.
- **Rien que le pré-enregistrement n'ait prévu.** Une question tranchée après coup n'est
  pas tranchée : elle est proposée comme travail distinct.

## Les analyses

| | Question | Resultat principal |
|---|---|---|
| **01** — [rapport](rapport-01-benchmark.md) | ESM-2 bat-il des baselines naives sur les variants faux-sens de 14 genes du cancer ? | AUROC 0,910, mais **une statistique derivee de la seule position recupere 95 % du pouvoir discriminant au-dessus du hasard** : l'entropie de la position seule atteint 0,890. Ce n'est pas une decomposition propre du signal — entropie et log-odds sortent de la meme distribution masquee et sont couplees par construction ; le rapport explique pourquoi la formulation « 95 % du signal est positionnel » n'est pas defendable. Le test qui isolerait l'effet de la substitution ne repose que sur 12 positions |
| **02** — [rapport](analyse-02-positions-mixtes/rapport-02-positions-mixtes.md) | Pourquoi seulement 12 ? Ces positions « mixtes » sont-elles rares par accident d'echantillonnage ? | **Non.** Sur ClinVar entier, elles sont 6 fois plus rares qu'un placement aleatoire et 20 fois plus rares qu'une permutation a profondeur d'annotation identique. Le regroupement des etiquettes persiste jusqu'a l'echelle du residu |
| **04** — [rapport](analyse-04-asymetrie-temporelle/rapport-04-asymetrie-temporelle.md) | Les etiquettes se propagent-elles dans le temps a l'interieur d'un residu, comme PM5 le predit et comme la contrainte ne le predit pas ? | **Non etabli, et le rapport demontre pourquoi** : le dispositif qui l'aurait etabli est structurellement impossible. Mais le controle de falsification tranche : a contrainte appariee, le benin depasse le pathogene, alors qu'il n'existe aucun PM5 du benin |
| **03** — [rapport](analyse-03-pm5-contre-frequence/rapport-03-pm5-contre-frequence.md) | Ce regroupement vient-il du critere ACMG **PM5** (la curation cree la structure) ou de la definition frequentielle du benin (la biologie la cree) ? | **ClinVar seul ne peut pas le dire, et le rapport montre pourquoi.** Toute statistique conditionnee a « la position porte un pathogene » est confondue : ce conditionnement est un proxy de « residu critique », et les deux explications passent par cette meme variable. Trois tentatives, trois impasses — dont une association de 39,3 qui est reelle, robuste, et inexploitable. Sa phase 2, sur les frequences alleliques, trouve la trace predite par la contrainte dans le bon sens mais sous le seuil fixe a l'aveugle |
| **05** — [rapport](analyse-05-conservation-orthologues/rapport-05-conservation-orthologues.md) | ESM-2 apporte-t-il quelque chose au-dela de la conservation evolutive classique, mesuree par alignement d'orthologues et entierement exterieure au modele ? | La conservation atteint **0,897** d'AUROC contre 0,909 pour ESM-2, et l'entropie de colonne (0,900) bat l'entropie de position du modele. Test d'equivalence : **indetermine**, l'intervalle deborde la marge des deux cotes. Un seul test tranche, et il corrobore le rapport 01 : la substitution n'apporte rien, sur un comparateur **non emboite** |
| **06** — [rapport](analyse-06-clinvar-complet/rapport-06-clinvar-complet.md) | Les resultats du panel de 14 genes tiennent-ils sur **tout** ClinVar a >= 2 etoiles ? | Sur **61 936 variants et 6 877 genes** : ESM-2 depasse de **0,0385** le null d'identite de gene, IC [0,0229 ; 0,0549] groupe par gene — H1 **atteinte**. L'heterogeneite entre genes est **etablie par le Q de Cochran** (I² = 0,884 sur 49 genes evaluables) mais **pas par la distribution nulle de l'etendue**, qui n'atteint le seuil pre-enregistre a aucune profondeur. En revanche **H3 ne decide rien** : l'IC de l'ecart entre le panel et l'ensemble enjambe son propre seuil, aux deux tailles de modele |
| **07** — [rapport](analyse-07-conservation-genome/rapport-07-conservation-genome.md) | La conservation evolutive, comparateur exterieur a ESM-2, etendue du panel a tout le perimetre | Sur **58 160 variants et 6 417 genes** : ESM-2 devance la conservation positionnelle d'un ecart **etabli non nul** (+0,0249, IC [0,0144 ; 0,0355]) dont on ne peut pas dire s'il depasse la marge de negligeabilite — le verdict est indetermine, et ce n'est plus faute de resolution. Tranchent en revanche : la **position l'emporte sur la substitution** (−0,0603) sur une distribution exterieure au modele, et **ESM-2 depasse le null d'identite de gene** la ou la conservation ne le depasse pas, difference testee et etablie (+0,0346, IC [0,0230 ; 0,0460]) sur les 1 738 genes a deux classes |

L'analyse 02 n'utilise **aucun modele et aucun GPU** : c'est du comptage et des
permutations sur un fichier tabulaire, donc aucun de ses resultats ne peut etre
l'artefact d'un predicteur. Elle valide au passage le pipeline de l'analyse 01, qu'elle
reproduit exactement par un autre chemin (2 002 variants, 1 425 positions, 12 mixtes).

L'analyse 03 a cherche a departager les deux explications laissees ouvertes par la 02, et
conclut que c'est **structurellement impossible avec ClinVar seul**. Deux choses y
echappent : le **temps** (PM5 exige que l'autre pathogene soit deja connu, la biologie est
indifferente a l'ordre d'arrivee) et la **frequence allelique** (la contrainte en predit
une, PM5 n'en predit aucune).

Sa **phase 2** teste la seconde, la frequence etant mesuree dans la population generale,
hors du circuit de curation. Verdict mitige et rapporte comme tel : la trace predite par la
contrainte **existe et va dans le bon sens** (58,25 % des comparaisons appariees sur la
profondeur, intervalle de confiance excluant 50 %) mais **n'atteint pas** le seuil de 60 %
fixe a l'aveugle. L'explication 2 gagne son premier appui reel, d'amplitude modeste ; PM5
n'est ni confirme ni exclu, puisque cette mesure ne peut pas l'etayer. L'**analyse 04** mene le test temporel.

L'analyse 04 a construit **trois temoins successifs** pour le test temporel. Le premier
donne un rapport de 25,634 mais ne controle pas la contrainte ; le deuxieme, apparie sur
elle, le ramene a 2,605 mais ne controle pas la duree d'observation ; le troisieme, qui
aurait controle les deux, est **structurellement impossible** — son temoin est defini comme
n'ayant pas encore recu son declencheur, or le declencheur est la premiere occurrence de la
classe meme qu'on mesure, et il n'y a donc aucun evenement temoin possible.

**L'asymetrie temporelle n'est donc pas etablie**, conformement a la regle d'arret ecrite
avant d'en connaitre le resultat. Et le controle de falsification tranche independamment :
a contrainte appariee, le bras **benin** (3,576) **depasse** le pathogene (2,605), alors
qu'il n'existe aucun « PM5 du benin ». La propagation d'etiquettes dans un residu est un
phenomene general, pas une signature de la regle.

## Ce que ce depot contient

| Fichier | Role |
|---|---|
| [`SETUP.md`](SETUP.md) | Procedure PyTorch CUDA 12.8 validee pour Blackwell **sm_120**, et comment verifier qu'un kernel tourne vraiment sur le GPU plutot que de se fier a `torch.cuda.is_available()` |
| [`QUESTION.md`](QUESTION.md) | **Pre-enregistrement** : hypothese falsifiable, seuils de decision et criteres d'inclusion, figes avant tout calcul. Les amendements sont horodates et justifies |
| [`rapport-01-benchmark.md`](rapport-01-benchmark.md) | Le rapport : metriques par gene, comparaison aux valeurs publiees, analyse de circularite, limites. Sa **section 8bis** corrige apres publication deux defauts trouves par une relecture adverse : le seuil de H2 n'etait pas calibre, et le bootstrap n'etait pas groupe par gene |
| `scripts/` | Le harnais, rejouable de bout en bout |
| `results/` | Tous les chiffres, en JSON, produits par les scripts |
| [`analyse-02-positions-mixtes/`](analyse-02-positions-mixtes/) | L'analyse 02, avec son propre pre-enregistrement, ses scripts et ses resultats. Elle reutilise le `variant_summary.txt.gz` de l'analyse 01 et **s'arrete** si son MD5 a change |
| [`analyse-04-asymetrie-temporelle/`](analyse-04-asymetrie-temporelle/) | L'analyse 04, le test temporel. Onze instantanes annuels de ClinVar, 2016 a 2026, 1,79 Go telecharges par script et jamais commites |
| [`analyse-03-pm5-contre-frequence/`](analyse-03-pm5-contre-frequence/) | L'analyse 03, meme discipline. Elle garde les VUS, que les analyses 01 et 02 ecartaient : 2 277 937 variants faux-sens au lieu de 187 049. Sa phase 2 ajoute une seule source, le VCF de ClinVar **de la meme version** que le fichier tabulaire, pour ses champs de frequence et rien d'autre |
| [`analyse-05-conservation-orthologues/`](analyse-05-conservation-orthologues/) | L'analyse 05 : la conservation par orthologues d'Ensembl Compara, construite par alignements par paires via l'API REST, comme comparateur **exterieur** a ESM-2 |
| [`analyse-06-clinvar-complet/`](analyse-06-clinvar-complet/) | L'analyse 06 : le perimetre ClinVar entier. Son pre-enregistrement porte trois amendements et une correction, tous horodates avant le calcul qu'ils concernent — dont celui qui retire une **fuite d'etiquette** du null d'identite de gene |
| [`analyse-07-conservation-genome/`](analyse-07-conservation-genome/) | L'analyse 07 : la conservation etendue a tout le perimetre par les **dumps en masse** de Compara. La voie en masse est une autre methode que celle de l'analyse 05, declaree comme telle, et validee sur le panel avant d'etre utilisee. L'accord mesure depuis, variant par variant, montre que **cette validation a ete faite la ou les deux voies coincident** : sur 12 des 13 genes du panel elles produisent le meme calcul, score et profondeur de colonne compris, et sur les 60 genes du perimetre aux orthologues les plus rares l'accord tombe a **57,9 %** de variants au meme score, contre 94,8 % sur les 60 les mieux fournis. Mesure ensuite sur six bandes d'orthologues, l'accord de rang monte **regulierement et sans rupture** (Spearman 0,75 a 0,9999) : les deux voies ne se rejoignent pas a un seuil, elles convergent. La regle d'equivalence pre-enregistree ne tranche qu'a partir de 200 orthologues, mais **les bandes inferieures ne pouvaient pas etre jugees**, leur intervalle etant plus large que la marge. Trois bandes intermediaires ont ensuite ete **recensees**, deux en entier : les parts lues sur 60 genes tires y etaient fausses de plus de dix points **dans les deux sens, au point d'inverser l'ordre de deux bandes**, et la precision s'achete bien en 1/racine(genes) — contrairement a ce qu'une sonde trop courte avait fait ecrire, erreur consignee et corrigee. La bande 138-199 est alors jugee **equivalente** sur une mesure assez fine pour cela, tandis que les deux bandes en dessous demanderaient **plus de genes qu'elles n'en contiennent** : leur indecidabilite est chiffree et definitive, pas budgetaire |

## Rejouer

Environnement de reference : **WSL2 / Ubuntu 24.04** (voir [`SETUP.md`](SETUP.md) pour
les raisons). Le depot reste cote Windows, les donnees et le venv vivent cote Linux.

```bash
mkdir -p ~/bench-structures && cd ~/bench-structures
python3 -m venv .venv
./.venv/bin/python -m pip install torch --index-url https://download.pytorch.org/whl/cu128
./.venv/bin/python -m pip install -r /mnt/c/.../bench-structures/requirements.txt
cd /mnt/c/.../bench-structures && ./run_all.sh
```

Windows natif fonctionne aussi et donne des resultats **identiques** (`.\run_all.ps1`) ;
voir SETUP.md section 5 pour la seule reserve.

Pour l'analyse 02, depuis `analyse-02-positions-mixtes/` : `./run_all.sh` ou
`.\run_all.ps1`. Environ 20 minutes, aucun GPU. Pour l'analyse 03, meme commande depuis
son dossier ; environ une heure, aucun GPU.

`data/` est dans `.gitignore` : aucune donnee n'est commitee, tout est retelecharge par
`scripts/01_download.py` (ClinVar 460 Mo, sequences UniProt, poids ESM-2 depuis
Hugging Face). Les MD5 sont enregistres dans `results/data_provenance.json`.
Le repertoire de donnees se deplace par `BENCH_DATA_DIR` (voir `scripts/paths.py`).

## Principes

- **Seeds fixes** (0 partout), versions figees dans `requirements.txt`.
- **Aucun chiffre ecrit a la main** : tout ce que le rapport cite sort d'un script et
  se retrouve dans `results/*.json`. Pour les analyses 02 et 03, un script le
  **verifie** : il relit le rapport, en extrait chaque nombre et echoue si l'un d'eux est
  absent des resultats. Son controle negatif perturbe le dernier chiffre de chaque nombre
  reel et exige qu'au moins 75 % des coquilles soient rejetees — un verificateur qui
  accepte tout ne verifie rien.
- **Un chiffre rapporte n'est pas un resultat tant qu'il n'a pas ete re-derive depuis les
  fichiers.** Un nombre qui arrive par une prose — le compte rendu d'un agent, d'une autre
  session, un message de commit, ou un message anterieur de l'auteur du rapport — est une
  *affirmation sur les fichiers*, pas une mesure. Il n'entre dans un rapport, un README ou
  un pre-enregistrement qu'apres avoir ete relu dans `results/*.json`, et recalcule depuis
  les donnees quand il est derive. S'il ne peut pas l'etre, il n'est pas ecrit ; si on
  l'ecrit quand meme, on ecrit a cote qu'il n'a pas ete re-derive et ce qui manque pour le
  faire. Cette regle vaut aussi pour les chiffres que l'on a produits soi-meme plus tot :
  la source d'un nombre est le fichier, jamais le souvenir qu'on en a.
  - Pourquoi elle est necessaire malgre le verificateur : celui-ci controle qu'un nombre
    **existe** dans les resultats, jamais que la phrase l'attache a la **bonne grandeur**.
    Une erreur d'ecart-type, de perimetre ou de branche passe sans alerte. Les deux
    controles sont complementaires, aucun ne remplace l'autre.
  - Ce qu'elle a deja attrape dans ce depot : l'affirmation du rapport 07 selon laquelle
    le bilan d'exclusion « apparaitrait au prochain recalcul » etait fausse — les
    compteurs existants en auraient manque 97 au seuil 10.
  - Et un cas ou elle s'applique a elle-meme. Le diagnostic qui a motive la refonte du
    verificateur (commit `b552566`) chiffrait les collisions de l'ancien critere. Ce
    chiffre **n'est plus re-derivable** : le code qui le produisait a ete remplace par le
    critere a cle, donc il reste un constat date dans un message de commit et n'est pas
    cite comme mesure. Ce qui est re-derivable aujourd'hui, et verifiable en relancant
    `scripts/07_verifie_rapport07.py`, c'est que les 529 nombres du rapport 07 viennent
    tous d'une cle de `results/*.json` ou de la liste des constantes declarees, avec
    **88,4 %** des coquilles d'un chiffre rejetees.
  - Une re-derivation qui **confirme** le chiffre n'est pas une depense inutile : c'est le
    seul etat dans lequel on sait qu'il est juste.
- Le chemin GPU des metriques est valide contre un chemin CPU en float64
  (`python -I scripts/metrics.py`) avant toute production de chiffres.
- **Reproduction croisee** : le harnais a ete rejoue sous Windows et sous WSL2. Jeu de
  donnees et verdicts sont identiques des deux cotes, et les **metriques calculees a partir
  de scores donnes** le sont a 0,00e+00 pres. Les **scores eux-memes** ne le sont pas : 3,9 %
  seulement des log-odds sont strictement identiques, pour un ecart maximal de 8,2e-02, et
  l'AUROC poolee se deplace de 6,8e-06. Voir la section « Reproduire » du rapport 01 : la
  troisieme decimale est stable, la sixieme ne l'est pas, et aucune conclusion ne repose sur
  la sixieme.
- **Hypotheses nulles explicites.** Une fraction n'est jamais rapportee seule : l'analyse
  02 donne systematiquement l'observe **et** l'attendu, et dit quel « hasard » elle
  teste.
- **Pas de conclusion clinique.** Ce depot evalue des modeles et la structure d'une base
  de donnees, pas des patients, et ne constitue en aucun cas un avis medical sur un
  variant particulier.

## Licence

Code sous licence MIT. Les donnees ClinVar et UniProt restent soumises a leurs conditions
d'utilisation respectives.
