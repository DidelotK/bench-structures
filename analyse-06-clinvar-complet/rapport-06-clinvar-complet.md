# Analyse 06 — ESM-2 sur tout ClinVar : le perimetre tient-il hors des six genes ?

**Reponse courte : oui pour l'essentiel, mais la question que le rapport 01 posait sur son
propre panel reste sans reponse.** Le perimetre constitue compte 61 936 variants sur
6 877 genes, contre 14 genes dans le rapport 01. **Aucun resultat ne porte toutefois sur ce
perimetre entier**, et il faut le dire avant le reste : H1 est rendue sur les 1 828 genes
qui portent les deux classes, H2 sur les 49 genes assez pourvus pour une AUROC intra-gene.
Sur ces perimetres-la, ESM-2 bat l'adversaire qui comptait — celui qui ne connait que
l'identite du gene — et l'heterogeneite entre genes est etablie, mais par un seul des deux
instruments prevus. En revanche **H3, qui demandait si le panel de six genes se generalise, ne
decide rien** : son intervalle de confiance enjambe son propre seuil, aux deux tailles de
modele.

Pre-enregistrement : [`QUESTION-06.md`](QUESTION-06.md), avec **deux amendements et une
correction**, tous commites avant tout calcul **a l'echelle complete** — c'est le
qualificatif exact, et le pre-enregistrement l'emploie lui-meme. Un essai a echelle reduite,
sur 300 genes, avait tourne avant les amendements, et c'est lui qui a attrape une inversion
de signe d'ESM-2 puis montre que H1 basculait selon l'adversaire retenu. Ecrire « avant la
premiere ligne de scoring » serait donc faux.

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
| Variants a >= 2 etoiles, classe P ou B | 62 620 |
| Gene absent du proteome | 0 |
| Position hors sequence | 0 |
| **Residu sauvage discordant** (tautologique, voir plus bas) | 0 |
| **Gene a isoforme douteuse** (2e amendement) | 684 |
| Variants retenus | **61 936** (24 454 pathogenes, 37 482 benins) |
| Genes | **6 877** |
| Positions distinctes scorees | 55 945 |

Le controle du residu sauvage vaut 0 sur tout le perimetre, mais **ce zero est tautologique** : le recensement de l'analyse 03 avait deja filtre sur ce meme proteome (`01_census03.py:142`), donc ce controle reteste une condition garantie vraie. Il ne demontre rien sur le choix d'isoforme.

Le vrai chiffre est en amont, mesure par `00_diagnostic_isoforme.py` : **160 117 faux-sens ecartes sur 2 452 580, soit 6,53 %**. Cette discordance est **concentree, pas systematique** : 15 644 genes (n >= 10) sont parfaitement concordants, tandis que 908 genes en portent 85,1 %. Les variants discordants sont **ecartes, pas mal scores**. Le risque residuel est ailleurs : chez les variants RETENUS vivant dans un gene casse, dont le residu sauvage peut correspondre par hasard a la mauvaise position (28 957 variants, soit 1,26 % des retenus a l'echelle de ClinVar entier).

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
| null d'identite de gene, **laisser-un-dehors lisse (α = 5), tous genes** | 0,9184 | [0,9094 ; 0,9258] |

**Ces trois lignes portent sur le perimetre entier** : 61 936 variants, 6 877 genes. **La troisieme n'est pas l'adversaire de H1 et ne doit pas etre lue comme telle** : sur ce perimetre, 5 049 genes ne portent qu'une seule classe, et sur un gene mono-classe le laisser-un-dehors rend la classe du gene pour chacun de ses variants — l'etiquette, a l'arrondi du lissage pres. C'est un oracle, pas un null. H1 est rendue plus bas, sur les seuls genes a deux classes.

Pour fixer les ordres de grandeur sur ce meme perimetre entier : la prevalence **en echantillon** y vaut 0,9506 — celle-la inclut l'etiquette du variant qu'elle predit, et c'est la fuite que le 1er amendement a retiree — et le laisser-un-dehors **brut** 0,9229. Le tableau suivant les rapporte toutes.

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

| Estimateur du null d'identite de gene | Perimetre | AUROC | Ecart ponctuel d'ESM-2 | Au-dessus de la marge ? |
|---|---|---:|---:|---|
| prevalence en echantillon | tous genes | 0,9506 | — | perimetre non comparable |
| prevalence en echantillon | genes a deux classes | 0,8905 | 0,0163 | **NON** |
| laisser-un-dehors brut | tous genes | 0,9229 | — | perimetre non comparable |
| laisser-un-dehors brut | genes a deux classes | 0,8505 | 0,0564 | oui |
| laisser-un-dehors lisse, α = 1 | genes a deux classes | 0,8619 | 0,0449 | oui |
| laisser-un-dehors lisse, **α = 5 (retenu)** | genes a deux classes | **0,8684** | 0,0385 | oui |
| laisser-un-dehors lisse, α = 10 | genes a deux classes | 0,8688 | 0,0380 | oui |

Les sept sont rapportees parce que le verdict de H1 depend du choix : entre le plus bas et le plus haut des estimateurs a deux classes, l'ecart vaut 0,0400, soit l'ordre de grandeur de la marge (0,0180). 2 098 genes ne portent qu'un seul variant : pour eux le laisser-un-dehors brut ne divise plus rien et rend une valeur fabriquee par son propre garde-fou, d'ou le lissage vers la prevalence globale (0,3948).

**Et il faut nommer lequel fait basculer le verdict** : sous prevalence en echantillon, l'ecart ponctuel d'ESM-2 (0,0163) tombe **sous la marge**, et H1 ne serait pas atteinte. Les AUROC de ce tableau sont des estimations ponctuelles, sans IC : seul l'ecart au null retenu en recoit un. Comparer ces ecarts a la marge sans leur incertitude est exactement ce que ce rapport reproche a H3 ; la difference est que le null retenu, lui, a ete fixe avant le calcul, dans la correction du pre-enregistrement.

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

| Minimum par classe | Genes evaluables | dont ecartes (AUROC 1,0) | Retenus pour Q | Mediane | Etendue | Etendue nulle (mediane) | p de l'etendue | I² | p du Q | Verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| >= 20 | **49** | 0 | 49 | 0,9206 | 0,3082 | 0,1815 | 0,0127 | 0,884 | 0,0000 | **heterogeneite etablie** |
| >= 10 | **159** | 13 | 146 | 0,9237 | 0,4887 | 0,3687 | 0,0853 | 0,817 | 0,0000 | **heterogeneite etablie** |
| >= 5 | **435** | 84 | 351 | 0,9232 | 0,8481 | 0,6102 | 0,0209 | 0,742 | 0,0000 | **heterogeneite etablie** |

Le rapport 01 ne disposait que de **6** genes evaluables ; il y en a **49** ici. Son H2 comparait une etendue a un seuil de 0,15 que rien ne calibrait ; cette version-ci donne le Q de Cochran, son I² et la distribution nulle de l'etendue.

**Et cette distribution nulle ne soutient le verdict a aucune profondeur.** La p-valeur de l'etendue vaut 0,0127 a >= 20, 0,0853 a >= 10, 0,0209 a >= 5 : aucune n'atteint le seuil de 0,01 que le pre-enregistrement pose pour H2. **Le verdict « heterogeneite etablie » repose donc entierement sur le Q de Cochran**, dont la p-valeur par Monte-Carlo est, elle, sous le seuil aux trois profondeurs. Il faut le lire ainsi, et non comme deux instruments concordants. La colonne « etendue nulle » est une **mediane** : lire « 0,3082 contre 0,1815 » comme un ecart massif serait se passer du test qui chiffre cet ecart, et qui rend 0,0127.

Les genes ecartes sont les **parfaitement separes** (AUROC 1,0, donc variance bootstrap nulle et poids infini dans Q). La troncature est par le HAUT : les medianes des deux profondeurs de sensibilite sont tirees vers le bas. A la profondeur principale le compteur vaut 0, donc H3 et H5, qui lisent cette meme table, n'en sont pas affectees numeriquement.

**Un parametre de ce test n'est declare ni dans le pre-enregistrement ni ailleurs dans ce rapport** : les variances par gene sont bornees par un plancher relatif a leur mediane (`03_evaluate06.py`, facteur `1e-3`), sans quoi un gene presque parfaitement separe ecrase tous les autres par son poids. Ce plancher fixe a la fois les poids de Q et l'echelle du nul simule, donc il influence les deux p-valeurs. Aucune analyse de sensibilite a ce choix n'est rendue, et les variances par gene ne sont pas persistees : Q, I² et les p-valeurs ne sont pas recalculables depuis `results/` seuls. C'est la meme famille de defaut que le lissage non declare que la correction du pre-enregistrement reproche a sa propre version anterieure.

La conclusion tient aux trois profondeurs : **la performance d'ESM-2 varie reellement d'un
gene a l'autre**, de 0,6914 a 0,9996 chez les 49 genes les mieux pourvus. Une AUROC globale
resume donc mal ce que le modele fait sur un gene donne.

**Mais elle tient par un seul des deux instruments.** La distribution nulle de l'etendue —
celle que ce rapport presente comme la reparation du rapport 01 — n'atteint le seuil
pre-enregistre a aucune des trois profondeurs. C'est le Q de Cochran qui porte le verdict,
seul. Le tableau ci-dessus le dit ligne par ligne ; je l'avais d'abord omis, alors que le
script le calculait depuis le debut.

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

Trois choses que cet IC **n'inclut pas**, et qu'il faut savoir avant de s'en servir. **(1)** Il reechantillonne les genes en traitant chaque AUROC intra-gene comme fixe : l'erreur d'estimation de ces AUROC n'y est pas, donc c'est un **plancher** d'incertitude, pas son compte complet. **(2)** la part de tirages finis vaut 0,9987 : les autres sont non finis - ceux ou aucun des 6 genes du panel n'est retenu - et sont jetes ; ils ne sont pas aleatoires, puisque ce sont ceux ou le panel est le moins represente. **(3)** Les genes du panel sont un **sous-ensemble** des genes evaluables : les deux medianes partagent leurs donnees, ce qui retrecit mecaniquement l'ecart ponctuel, dans le sens du verdict « se generalise ». L'appariement par rechantillon commun en tient compte pour la variance, pas pour ce biais.

**Multiplicite : Aucune correction pour multiplicite n'est appliquee : elle n'etait pas pre-enregistree et l'ajouter apres coup serait un choix post hoc. Le fait est rapporte pour que le lecteur en tienne compte : sur dix comparaisons rendues a deux tailles, observer au moins un franchissement de seuil n'est pas un evenement rare.**

Le decompte « dix » de cette note melange deux familles : 5 hypotheses de l'analyse 06 et autant de l'analyse 07 font dix comparaisons **a une taille**, et les rendre aux 2 tailles en fait le double. S'y ajoutent les IC post hoc de ce tableau. La note est juste dans son principe - aucune correction n'est appliquee et le lecteur doit le savoir - mais son arithmetique ne doit pas etre prise pour la taille exacte de la famille.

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

**H5 est partielle, et il faut voir a quel point** : le Spearman vaut 0,2002 pour un seuil
« n'explique pas » fixe a 0,20. Deux dix-millemes separent le verdict rendu de son voisin,
et aucun intervalle de confiance n'accompagne ce coefficient. La regle de decision ne
discrimine donc rien ici — c'est le constat fait pour H3, et il vaut ici aussi. Sa p-value
par permutation ne rejette pas l'absence de lien. Ce qu'on peut dire : ces donnees ne
montrent pas que l'AUROC intra-gene suit la composition du gene, et elles ne permettent pas
davantage d'affirmer qu'elle en est independante.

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
2. **Sa performance est heterogene entre genes**, etabli par le Q de Cochran aux trois
   profondeurs — et par lui seul : la distribution nulle de l'etendue, l'autre instrument
   prevu, n'atteint le seuil pre-enregistre a aucune d'elles.
3. **Le perimetre du rapport 01 n'etait pas une limitation fatale** pour H1 et H2. Mais
   leurs perimetres sont de 1 828 et 49 genes, pas les 6 877 du jeu : la seule quantite
   calculee sur 6 877 genes est l'AUROC poolee, dont la section 2 explique qu'elle ne peut
   pas etre le resultat principal.

## 9. Ce qu'elle n'etablit pas

1. **H3 ne decide rien.** Le panel de six genes ne permet pas de trancher un ecart de
   medianes contre ce seuil, a aucune des deux tailles de modele. Le verdict pre-enregistre
   est conserve mais ne doit pas etre cite comme un fait.
2. **L'etendue de l'AUROC intra-gene n'est pas etablie au-dela de son nul**, a aucune
   profondeur : H2 ne tient que par le Q de Cochran. Et un parametre non declare, le
   plancher de variance, pilote a la fois les poids de ce Q et l'echelle de son nul.
3. **H5 ne discrimine pas** : son coefficient est a deux dix-millemes de son seuil.
4. **Aucune comparaison a la conservation evolutive** a cette echelle : le cout en appels
   Ensembl la met hors perimetre, et l'analyse 05 ne porte que sur 13 genes. L'analyse 07
   s'y attaque par une autre voie.
5. **Aucune correction pour multiplicite**, puisqu'elle n'etait pas pre-enregistree.
6. **Le biais de verification de ClinVar demeure** : les genes sequences en routine portent
   plus de benins que ceux sequences sur suspicion. Un perimetre plus large change l'ampleur
   du biais, pas sa nature.
7. **Le perimetre retenu est plus riche en pathogenes que ClinVar**, consequence declaree de
   l'exclusion d'isoforme : les variants ecartes pour discordance sont enrichis en benins.
8. **Aucune conclusion clinique.** C'est un banc d'essai de modeles.

## 10. Reproduction

Les chiffres de ce rapport sortent tous de `results/*.json`, ecrits par les scripts
ci-dessous, et sont controles par `05_verifie_rapport06.py`. Depuis le 2026-12-23 ce
controle exige la **provenance** et non plus la simple appartenance : chaque nombre publie
est rattache, par `04_tables06.py`, a la cle de `results/*.json` dont il est la mise en
forme, et le verificateur reparcourt cette cle, relit la valeur et refait la mise en forme
au lieu de croire le manifeste. **Il verifie donc qu'un nombre vient de cette cle-la,
jamais qu'elle designe la bonne grandeur pour la phrase qui l'entoure** ; son controle
negatif mesure la part des coquilles d'un chiffre qu'il rejette.

```powershell
python -I scripts/00_diagnostic_isoforme.py   # discordance d'isoforme a l'echelle de ClinVar
python -I scripts/01_dataset06.py             # perimetre, exclusions
python -I scripts/02_score06.py               # scoring masque, points de reprise par lot
python -I scripts/03_evaluate06.py            # H1 a H5, bootstrap groupe par gene
python -I scripts/04_tables06.py              # tableaux de ce rapport
python -I scripts/06_ic_h3.py                 # IC de H3 et difference entre tailles
python -I scripts/05_verifie_rapport06.py     # controle des chiffres
```
