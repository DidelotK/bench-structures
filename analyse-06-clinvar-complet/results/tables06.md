<!-- Genere par scripts/04_tables06.py. Ne pas editer a la main. -->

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

### Tableau 2 — AUROC poolee et H1, la comparaison au vrai adversaire

| Predicteur | AUROC poolee | IC 95 % groupe par gene |
|---|---:|---:|
| ESM-2 650M, log-odds masque | 0,9035 | [0,8942 ; 0,9127] |
| ESM-2, entropie de position (ablation **emboitee**) | 0,8665 | [0,8547 ; 0,8781] |
| null d'identite de gene (prevalence du gene seule) | 0,9184 | [0,9094 ; 0,9258] |

**H1 : atteinte.** ESM-2 depasse le null d'identite de gene de **0,0385**, IC [0,0229 ; 0,0549], marge ±0,0180. 6877 grappes de gene reechantillonnees.

### Tableau 3 — H2, l'heterogeneite entre genes, correctement outillee

| Minimum par classe | Genes evaluables | Mediane | Etendue | Etendue nulle | I² | p du Q | Verdict |
|---:|---:|---:|---:|---:|---:|---:|---|
| >= 20 | **49** | 0,9206 | 0,3082 | 0,1815 | 0,884 | 0,0000 | **heterogeneite etablie** |
| >= 10 | **146** | 0,9237 | 0,4887 | 0,3687 | 0,817 | 0,0000 | **heterogeneite etablie** |
| >= 5 | **351** | 0,9232 | 0,8481 | 0,6102 | 0,742 | 0,0000 | **heterogeneite etablie** |

Le rapport 01 ne disposait que de **6** genes evaluables ; il y en a **49** ici. Son H2 comparait une etendue a un seuil de 0,15 que rien ne calibrait ; cette version-ci donne le Q de Cochran, son I² et la distribution nulle de l'etendue.

### Tableau 4 — H3, le panel du rapport 01 se generalise-t-il ?

| | |
|---|---|
| Genes du panel retrouves | ATM, BRCA1, BRCA2, MLH1, MSH2, TP53 |
| Mediane intra-gene du panel | 0,9059 |
| Mediane sur les 49 genes evaluables | 0,9206 |
| Ecart | **0,0147** (marge ±0,0180) |
| Verdict | **se generalise** |

### Tableau 5 — H4 et H5

| # | Mesure | Valeur | Lecture |
|---|---|---:|---|
| **H4** | entropie de position − log-odds, poolee | -0,0370 | IC [-0,0417 ; -0,0326]. **Ablation emboitee** : ne tranche pas seule. Version non emboitee dans l'analyse 05 |
| **H5** | Spearman prevalence du gene / AUROC intra-gene, sur 49 genes | 0,2002 | p = 0,1654 par permutation. Seuils 0,50 / 0,20 → **partiel** |

