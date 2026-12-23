<!-- Genere par scripts/04_tables06.py. Ne pas editer a la main. -->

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

### Tableau 2 — AUROC poolee sur le perimetre entier, et pourquoi le null y est un oracle

| Predicteur | AUROC poolee | IC 95 % groupe par gene |
|---|---:|---:|
| ESM-2 650M, log-odds masque | 0,9035 | [0,8942 ; 0,9127] |
| ESM-2, entropie de position (ablation **emboitee**) | 0,8665 | [0,8547 ; 0,8781] |
| null d'identite de gene, **laisser-un-dehors lisse (α = 5), tous genes** | 0,9184 | [0,9094 ; 0,9258] |

**Ces trois lignes portent sur le perimetre entier** : 61 936 variants, 6 877 genes. **La troisieme n'est pas l'adversaire de H1 et ne doit pas etre lue comme telle** : sur ce perimetre, 5 049 genes ne portent qu'une seule classe, et sur un gene mono-classe le laisser-un-dehors rend la classe du gene pour chacun de ses variants — l'etiquette, a l'arrondi du lissage pres. C'est un oracle, pas un null. H1 est rendue plus bas, sur les seuls genes a deux classes.

Pour fixer les ordres de grandeur sur ce meme perimetre entier : la prevalence **en echantillon** y vaut 0,9506 — celle-la inclut l'etiquette du variant qu'elle predit, et c'est la fuite que le 1er amendement a retiree — et le laisser-un-dehors **brut** 0,9229. Le tableau suivant les rapporte toutes.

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

### Tableau 7 — H4 et H5

| # | Mesure | Valeur | Lecture |
|---|---|---:|---|
| **H4** | entropie de position − log-odds, poolee | -0,0370 | IC [-0,0417 ; -0,0326]. **Ablation emboitee** : ne tranche pas seule. Version non emboitee dans l'analyse 05 |
| **H5** | Spearman prevalence du gene / AUROC intra-gene, sur 49 genes | 0,2002 | p = 0,1654 par permutation. Seuils 0,50 / 0,20 → **partiel** |

### Tableau 8 — controle de taille : le 3B change-t-il un verdict ?

| # | 650M | 3B | Meme verdict ? |
|---|---|---|---|
| H1 | atteinte | atteinte | **oui** |
| H2 (>= 20) | heterogeneite etablie | heterogeneite etablie | **oui** |
| H3 | se generalise | le panel n'etait pas representatif | **NON** |
| H5 | partiel | partiel | **oui** |

Le 3B etait pre-enregistre comme simple controle de taille. **La ligne H3 ne doit pas se lire comme une inversion** : le tableau precedent montre que la difference entre les deux tailles n'est pas etablie, et que le verdict de H3 ne l'est a aucune des deux. C'est ce controle qui a conduit a decouvrir que H3 ne decide rien ; sans lui, « le panel se generalise » serait rendu comme un fait regle.

