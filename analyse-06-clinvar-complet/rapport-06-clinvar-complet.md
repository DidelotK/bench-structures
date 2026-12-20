# Analyse 06 — ESM-2 sur tout ClinVar : le perimetre tient-il hors des six genes ?

**Reponse courte : oui pour l'essentiel, mais la question que le rapport 01 posait sur son
propre panel reste sans reponse.** Sur 61 936 variants et 6 877 genes — contre 14 genes
dans le rapport 01 — ESM-2 bat l'adversaire qui comptait, celui qui ne connait que
l'identite du gene, et l'heterogeneite entre genes est cette fois etablie avec l'outillage
qui manquait. En revanche **H3, qui demandait si le panel de six genes se generalise, ne
decide rien** : son intervalle de confiance enjambe son propre seuil, aux deux tailles de
modele.

Pre-enregistrement : [`QUESTION-06.md`](QUESTION-06.md), commite avant la premiere ligne de
scoring, avec trois amendements et une correction, tous horodates avant le calcul qu'ils
concernent.

> **C'est un elargissement, pas une reparation.** Cette analyse ne corrige ni le bootstrap
> stratifie par etiquette, ni les seuils non calibres du rapport 01 : c'est la section 8bis
> du rapport 01 qui l'a fait, et elle reste la reference sur ces deux points. Aucun chiffre
> d'ici ne les annule.

---

## 1. Le perimetre, et ce qui en a ete retire

Rien n'a ete retelecharge : le perimetre sort du recensement de l'analyse 03, lui-meme tire
du dump ClinVar deja sur disque. Le niveau de preuve est le meme que celui du rapport 01,
au moins deux etoiles.

### Tableau 1 — perimetre, et ce qui en a ete retire

| | |
|---|---|
| Source | recensement de l'analyse 03 ; **rien de retelecharge** |
| Variants a >= 2 etoiles, classe P ou B | 62620 |
| Gene absent du proteome | 0 |
| Position hors sequence | 0 |
| **Residu sauvage discordant** (tautologique, voir plus bas) | 0 |
| **Gene a isoforme douteuse** (2e amendement) | 684 |
| Variants retenus | **61936** (24454 pathogenes, 37482 benins) |
| Genes | **6877** |
| Positions distinctes scorees | 55945 |

Le controle du residu sauvage vaut 0 sur tout le perimetre, mais **ce zero est tautologique** : le recensement de l'analyse 03 avait deja filtre sur ce meme proteome (`01_census03.py:142`), donc ce controle reteste une condition garantie vraie. Il ne demontre rien sur le choix d'isoforme.

Le vrai chiffre est en amont, mesure par `00_diagnostic_isoforme.py` : **160 117 faux-sens ecartes sur 2 452 580, soit 6.53 %**. Cette discordance est **concentree, pas systematique** : 15 644 genes (n >= 10) sont parfaitement concordants, tandis que 908 genes en portent 85.1 %. Les variants discordants sont **ecartes, pas mal scores**. Le risque residuel est ailleurs : chez les variants RETENUS vivant dans un gene casse, dont le residu sauvage peut correspondre par hasard a la mauvaise position (28 957 variants, soit 1.26 % des retenus a l'echelle de ClinVar entier).

Une exclusion merite d'etre lue avant tout resultat, parce qu'elle porte sur la
correspondance entre les positions de ClinVar et celles de la sequence scoree. Le compteur
de discordance du residu sauvage vaut zero, mais **ce zero ne prouve rien** : il reteste une
condition que le recensement amont garantissait deja. Le diagnostic qui mesure vraiment la
question est en amont, et il a conduit au second amendement du pre-enregistrement — les
genes dont l'isoforme retenue est vraisemblablement la mauvaise sont ecartes, au prix de
684 variants.

## 2. Pourquoi l'AUROC poolee ne peut pas etre le resultat principal

Une AUROC calculee sur 61 936 variants repartis sur 6 877 genes est flattee par la seule
structure des genes : les genes different en prevalence, et un score qui ne saurait **que**
de quel gene il s'agit obtient deja beaucoup. C'est pour cela que le pre-enregistrement a
designe le null d'identite de gene comme le vrai adversaire, et non le hasard.

### Tableau 2 — AUROC poolee sur le perimetre entier, et pourquoi le null y est un oracle

| Predicteur | AUROC poolee | IC 95 % groupe par gene |
|---|---:|---:|
| ESM-2 650M, log-odds masque | 0,9035 | [0,8942 ; 0,9127] |
| ESM-2, entropie de position (ablation **emboitee**) | 0,8665 | [0,8547 ; 0,8781] |
| null d'identite de gene (prevalence du gene seule) | 0,9184 | [0,9094 ; 0,9258] |

**Ces trois lignes portent sur le perimetre entier** : 61 936 variants, 6 877 genes. **La troisieme n'est pas l'adversaire de H1 et ne doit pas etre lue comme telle** : sur ce perimetre, 5 049 genes ne portent qu'une seule classe, et pour leurs variants la prevalence du gene **est** l'etiquette. C'est un oracle, pas un null. H1 est rendue plus bas, sur un perimetre restreint et un estimateur sans fuite.

## 3. H1 — ESM-2 contre le null d'identite de gene

Le chemin qui mene a ce tableau est la partie la plus instructive de l'analyse, et il est
entierement dans le pre-enregistrement : le null tel qu'il avait d'abord ete code mesurait
une **fuite d'etiquette**. Sur les genes ne portant qu'une seule classe, « la prevalence du
gene » n'est pas une prediction, c'est l'etiquette elle-meme. Avec cette version, H1 aurait
conclu qu'ESM-2 perd, et c'eut ete le titre du rapport.

Une relecture adverse a ensuite trouve un second defaut dans la correction elle-meme : le
laisser-un-dehors brut n'estime rien sur un gene a un seul variant, et le garde-fou cense
proteger la division fabriquait une valeur. Le lissage vers la prevalence globale repare ce
point, et **l'ecart entre estimateurs est du meme ordre que la marge** — autrement dit, le
verdict dependait d'un choix qui n'avait pas ete declare.

### Tableau 3 — H1 : le null d'identite de gene, ses sept estimateurs, et le verdict

| Estimateur du null d'identite de gene | Perimetre | AUROC |
|---|---|---:|
| prevalence en echantillon | tous genes | 0,9506 |
| prevalence en echantillon | genes a deux classes | 0,8905 |
| laisser-un-dehors brut | tous genes | 0,9229 |
| laisser-un-dehors brut | genes a deux classes | 0,8505 |
| laisser-un-dehors lisse, α = 1 | genes a deux classes | 0,8619 |
| laisser-un-dehors lisse, **α = 5 (retenu)** | genes a deux classes | **0,8684** |
| laisser-un-dehors lisse, α = 10 | genes a deux classes | 0,8688 |

Les sept sont rapportees parce que le verdict de H1 depend du choix : entre le plus bas et le plus haut des estimateurs a deux classes, l'ecart vaut 0,0400, soit l'ordre de grandeur de la marge (0,0180). 2 098 genes ne portent qu'un seul variant : pour eux le laisser-un-dehors brut ne divise plus rien et rend une valeur fabriquee par son propre garde-fou, d'ou le lissage vers la prevalence globale (0,3948).

**H1 : atteinte.** Sur **1 828 genes et 40 929 variants** (ceux qui portent les deux classes), ESM-2 atteint 0,9068 contre 0,8684 pour le null retenu, soit **0,0385**, IC [0,0229 ; 0,0549], marge ±0,0180. L'IC entier est au-dessus de la marge.

**Ce que H1 etablit** : au-dela de ce que l'identite du gene permet de deviner, ESM-2
apporte un signal propre, et l'intervalle de confiance — groupe par gene, 10 000 tirages —
est entierement au-dessus de la marge. **Ce qu'elle n'etablit pas** : rien sur la
conservation evolutive, qui n'est pas dans ce perimetre et que l'analyse 05 traite sur 13
genes seulement.

## 4. H2 — l'heterogeneite entre genes, cette fois correctement outillee

C'est la reparation la plus nette par rapport au rapport 01. Celui-ci comparait une etendue
max−min a un seuil de 0,15 que rien ne calibrait, et le tableau C1 de la section 8bis a montre que
trois des quatre predicteurs naifs le franchissaient sur les memes six genes — dont deux
des la taille 650M, et l'entropie de position a 3B. Personne ne soutiendrait que BLOSUM62
ou Grantham mesurent une performance homogene entre genes : le verdict etait
ininterpretable. Ici, l'etendue est comparee a **sa propre distribution nulle**, et le Q de
Cochran avec son I² repond a la question sous une forme qui a une loi.

### Tableau 4 — H2, l'heterogeneite entre genes, correctement outillee

| Minimum par classe | Genes evaluables | Mediane | Etendue | Etendue nulle | I² | p du Q | Verdict |
|---:|---:|---:|---:|---:|---:|---:|---|
| >= 20 | **49** | 0,9206 | 0,3082 | 0,1815 | 0,884 | 0,0000 | **heterogeneite etablie** |
| >= 10 | **146** | 0,9237 | 0,4887 | 0,3687 | 0,817 | 0,0000 | **heterogeneite etablie** |
| >= 5 | **351** | 0,9232 | 0,8481 | 0,6102 | 0,742 | 0,0000 | **heterogeneite etablie** |

Le rapport 01 ne disposait que de **6** genes evaluables ; il y en a **49** ici. Son H2 comparait une etendue a un seuil de 0,15 que rien ne calibrait ; cette version-ci donne le Q de Cochran, son I² et la distribution nulle de l'etendue.

La conclusion tient aux trois profondeurs, et elle tient dans le bon sens : **la performance
d'ESM-2 varie reellement d'un gene a l'autre**, de 0,6914 a 0,9996 chez les 49 genes les
mieux pourvus. Une AUROC globale resume donc mal ce que le modele fait sur un gene donne.

## 5. H3 — et la question du panel reste ouverte

### Tableau 5 — H3, le panel du rapport 01 se generalise-t-il ?

| | |
|---|---|
| Genes du panel retrouves | ATM, BRCA1, BRCA2, MLH1, MSH2, TP53 |
| Mediane intra-gene du panel | 0,9059 |
| Mediane sur les 49 genes evaluables | 0,9206 |
| Ecart | **0,0147** (marge ±0,0180) |
| Verdict pre-enregistre | **se generalise** |

**Ce verdict ne decide rien, et le tableau suivant dit pourquoi.** Il est conserve tel quel parce qu'on ne change pas une regle apres coup, mais il compare une estimation ponctuelle a un seuil sans quantifier son incertitude.

### Tableau 6 — H3 n'est pas etablie, a aucune des deux tailles

| Taille | Ecart panel / tous | IC 95 % | L'IC contient-il la marge ? |
|---|---:|---:|---|
| 650M | 0,0147 | [-0,0227 ; 0,0616] | **oui** |
| 3B | 0,0461 | [-0,0129 ; 0,0820] | **oui** |
| **difference 3B − 650M** | 0,0314 | [-0,0101 ; 0,0532] | contient zero : **oui** |

**IC calcule APRES avoir vu les estimations ponctuelles. Ne change aucun verdict pre-enregistre ; sert a dire si la difference entre tailles de modele est etablie.**

Les genes sont reechantillonnes **une seule fois par tirage** et les deux modeles recalcules sur le meme rechantillon : les ecarts sont apparies par gene. Les traiter independamment surestimerait la variance de leur difference.

Deux lectures, et la seconde est plus grave que la question posee. **(1)** La difference entre tailles n'est pas etablie : son IC contient zero. Il n'y a pas d'inversion, il y a deux estimations de part et d'autre d'une ligne. **(2)** Les deux IC contiennent la marge, donc le verdict de H3 n'est etabli **ni a 650M ni a 3B**. Ce n'est pas un defaut de la comparaison entre tailles, c'est un defaut de H3 : 6 genes de panel ne permettent pas de trancher un ecart de medianes contre un seuil de 0,0180.

**Multiplicite : Aucune correction pour multiplicite n'est appliquee : elle n'etait pas pre-enregistree et l'ajouter apres coup serait un choix post hoc. Le fait est rapporte pour que le lecteur en tienne compte : sur dix comparaisons rendues a deux tailles, observer au moins un franchissement de seuil n'est pas un evenement rare.**

Il faut dire ce qui s'est passe sans l'adoucir. **J'avais d'abord annonce que ce verdict
s'inversait avec la taille du modele.** C'etait faux, et la facon dont c'etait faux est
exactement celle que ces deux depots corrigent depuis deux jours : deux estimations
ponctuelles comparees a un seuil, sans quantification de l'incertitude, alors que la
relecture adverse avait deja signale que H3 n'avait aucun intervalle de confiance.

Un defaut de convention trouve en chemin aurait suffi a lui seul : la mediane ponderee
prenait la premiere valeur dont le cumul depasse la moitie, ce qui differe de la moyenne des
deux valeurs centrales pour un groupe de taille **paire**. Le panel compte six genes.
Sous l'ancienne convention, l'ecart du 650M ressortait plus grand que celui publie,
d'une quantite du meme ordre que le seuil lui-meme : une divergence de convention
suffisait a faire basculer le verdict. Le chiffre exact et sa verification sont dans le
message du commit `f344c1f`, et la mediane ponderee se reduit desormais exactement a la
mediane ordinaire a poids unitaires.

## 6. H4 et H5

### Tableau 7 — H4 et H5

| # | Mesure | Valeur | Lecture |
|---|---|---:|---|
| **H4** | entropie de position − log-odds, poolee | -0,0370 | IC [-0,0417 ; -0,0326]. **Ablation emboitee** : ne tranche pas seule. Version non emboitee dans l'analyse 05 |
| **H5** | Spearman prevalence du gene / AUROC intra-gene, sur 49 genes | 0,2002 | p = 0,1654 par permutation. Seuils 0,50 / 0,20 → **partiel** |

**H4 ne tranche pas, et c'est dit depuis le pre-enregistrement** : l'entropie de position
est tiree de la meme distribution masquee que le log-odds, donc l'ablation est **emboitee**.
La version non emboitee est dans l'[analyse 05](../analyse-05-conservation-orthologues/),
avec un comparateur exterieur a ESM-2, et c'est elle qui fait foi sur « position contre
substitution ».

**H5 est partielle** : le Spearman tombe entre les deux seuils pre-enregistres, et sa
p-value par permutation ne rejette pas l'absence de lien. La prevalence du gene n'explique
donc pas l'AUROC intra-gene, mais on ne peut pas non plus affirmer qu'elle n'y est pour
rien.

## 7. Le controle de taille, et ce qu'il a servi a trouver

### Tableau 8 — controle de taille : le 3B change-t-il un verdict ?

| # | 650M | 3B | Meme verdict ? |
|---|---|---|---|
| H1 | atteinte | atteinte | **oui** |
| H2 (>= 20) | heterogeneite etablie | heterogeneite etablie | **oui** |
| H3 | se generalise | le panel n'etait pas representatif | **NON** |
| H5 | partiel | partiel | **oui** |

Le 3B etait pre-enregistre comme simple controle de taille. **La ligne H3 ne doit pas se lire comme une inversion** : le tableau precedent montre que la difference entre les deux tailles n'est pas etablie, et que le verdict de H3 ne l'est a aucune des deux. C'est ce controle qui a conduit a decouvrir que H3 ne decide rien ; sans lui, « le panel se generalise » serait rendu comme un fait regle.

## 8. Ce que cette analyse etablit

1. **ESM-2 apporte un signal au-dela de l'identite du gene**, sur un perimetre de 1 828
   genes, avec un intervalle de confiance groupe par gene entierement au-dessus de la marge.
2. **Sa performance est heterogene entre genes**, etabli cette fois avec une statistique qui
   a une loi et une distribution nulle, aux trois profondeurs testees.
3. **Le perimetre du rapport 01 n'etait pas une limitation fatale** pour H1 et H2 : les deux
   resultats tiennent sur 6 877 genes au lieu de 14.

## 9. Ce qu'elle n'etablit pas

1. **H3 ne decide rien.** Le panel de six genes ne permet pas de trancher un ecart de
   medianes contre ce seuil, a aucune des deux tailles de modele. Le verdict pre-enregistre
   est conserve mais ne doit pas etre cite comme un fait.
2. **Aucune comparaison a la conservation evolutive** a cette echelle : le cout en appels
   Ensembl la met hors perimetre, et l'analyse 05 ne porte que sur 13 genes. L'analyse 07
   s'y attaque par une autre voie.
3. **Aucune correction pour multiplicite**, puisqu'elle n'etait pas pre-enregistree.
4. **Le biais de verification de ClinVar demeure** : les genes sequences en routine portent
   plus de benins que ceux sequences sur suspicion. Un perimetre plus large change l'ampleur
   du biais, pas sa nature.
5. **Le perimetre retenu est plus riche en pathogenes que ClinVar**, consequence declaree de
   l'exclusion d'isoforme : les variants ecartes pour discordance sont enrichis en benins.
6. **Aucune conclusion clinique.** C'est un banc d'essai de modeles.

## 10. Reproduction

Les chiffres de ce rapport sortent tous de `results/*.json`, ecrits par les scripts
ci-dessous, et sont controles par `05_verifie_rapport06.py`. **Ce controle verifie qu'un
nombre du rapport se retrouve dans les resultats, jamais qu'il designe la bonne grandeur** ;
son controle negatif mesure la part des coquilles d'un chiffre qu'il rejette.

```powershell
python -I scripts/00_diagnostic_isoforme.py   # discordance d'isoforme a l'echelle de ClinVar
python -I scripts/01_dataset06.py             # perimetre, exclusions
python -I scripts/02_score06.py               # scoring masque, points de reprise par lot
python -I scripts/03_evaluate06.py            # H1 a H5, bootstrap groupe par gene
python -I scripts/04_tables06.py              # tableaux de ce rapport
python -I scripts/06_ic_h3.py                 # IC de H3 et difference entre tailles
python -I scripts/05_verifie_rapport06.py     # controle des chiffres
```
