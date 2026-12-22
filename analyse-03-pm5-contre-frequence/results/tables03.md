<!-- Genere par scripts/09_tables03.py. Ne pas editer a la main. -->

### Tableau 1 — recensement, VUS inclus

| Niveau | Genes | Variants | pathogene | benin | VUS incertain | VUS conflit | VUS sans classement |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus (primaire) | 18 224 | 2 277 937 | 57 864 | 128 475 | 1 978 822 | 112 775 | 1 |
| 2 etoiles et plus | 8 254 | 348 830 | 24 615 | 38 005 | 286 207 | 2 | 1 |

### Tableau 2 — journal de filtrage

| Etape | Lignes |
|---|---:|
| lignes lues | 9 364 263 |
| assemblage different de GRCh38 | 4 715 923 |
| type different de single nucleotide variant | 352 499 |
| pas de notation p.Xaa###Yaa | 1 618 668 |
| non-sens, synonyme ou codon stop | 101 459 |
| **faux-sens identifies** | 2 575 714 |
| aucun critere fourni (0 etoile) | 99 918 |
| assertion hors pathogenicite germinale (classe autre) | 143 |
| symbole de gene absent de Swiss-Prot | 11 675 |
| position au-dela de la sequence canonique | 11 540 |
| residu sauvage discordant avec UniProt | 160 116 |
| **retenus avant deduplication** | 2 292 322 |
| doublons fusionnes (meme substitution) | 14 385 |
| **variants faux-sens uniques retenus** | 2 277 937 |
| 15_sans_variation_id | 0 |

### Tableau 3 — composition brute des « autres » substitutions (1 etoile et plus)

| Classe | Aux positions portant un pathogene | Aux positions n'en portant aucun |
|---|---:|---:|
| pathogene | 15 720 (42,89 %) | 0 (0,00 %) |
| benin | 309 (0,84 %) | 40 090 (5,60 %) |
| VUS incertain | 14 739 (40,22 %) | 615 546 (85,92 %) |
| VUS conflit | 5 881 (16,05 %) | 60 786 (8,48 %) |
| VUS sans classement | 1 (0,00 %) | 0 (0,00 %) |

22 146 positions portent un pathogene et au moins deux variants, soit 36 650 « autres » substitutions apres retrait d'une ancre pathogene par position. 313 270 positions a deux variants ou plus n'en portent aucun.

### Tableau 4 — observe contre attendu sous permutation (1 etoile et plus)

| Classe | Observe | Attendu nul B | obs/att | p unilaterale (queue) | Attendu nul C (25 residus) | obs/att | p unilaterale (queue) |
|---|---:|---:|---:|---:|---:|---:|---:|
| pathogene | 42,89 % | 12,15 % | **3,530** | 0,0001 (sur) | 19,58 % | **2,191** | 0,0001 (sur) |
| benin | 0,84 % | 4,11 % | **0,205** | 0,0001 (sous) | 2,67 % | **0,316** | 0,0001 (sous) |
| VUS incertain | 40,22 % | 70,78 % | **0,568** | 0,0001 (sous) | 64,79 % | **0,621** | 0,0001 (sous) |
| VUS conflit | 16,05 % | 12,96 % | **1,238** | 0,0001 (sur) | 12,96 % | **1,238** | 0,0001 (sur) |
| VUS sans classement | 0,00 % | 0,00 % | **11,814** | 0,0001 (sur) | 0,00 % | **2,565** | 0,0001 (sur) |
| **VUS, toutes nuances** | 56,26 % | 83,74 % | **0,672** | 0,0001 (sous) | 77,75 % | **0,724** | 0,0001 (sous) |

### Tableau 5 — controle a 2 etoiles et plus

| Classe | Observe | Attendu nul B | obs/att | Attendu nul C | obs/att |
|---|---:|---:|---:|---:|---:|
| pathogene | 71,72 % | 22,97 % | **3,123** | 37,86 % | **1,894** |
| benin | 0,71 % | 5,67 % | **0,126** | 2,96 % | **0,241** |
| VUS incertain | 27,54 % | 71,36 % | **0,386** | 59,17 % | **0,465** |
| VUS conflit | 0,01 % | 0,00 % | **19,594** | 0,00 % | **6,334** |
| VUS sans classement | 0,01 % | 0,00 % | **8,167** | 0,01 % | **2,295** |
| **VUS, toutes nuances** | 27,57 % | 71,36 % | **0,386** | 59,18 % | **0,466** |

### Tableau 6 — signatures PM5 : les pathogenes « seconds » reposent-ils sur moins de preuve ?

| Mesure | Pathogenes « seconds » | Pathogenes seuls | Rapport | IC 95 % | Seuil |
|---|---:|---:|---:|---:|---:|
| part de *Likely pathogenic* | 59,82 % | 73,93 % | **0,809** | [0,797 ; 0,821] | >= 1,20 |
| soumetteurs (mediane) | 2,0 | 1,0 | **2,000** | [2,000 ; 2,000] | <= 0,85 |
| part a >= 2 etoiles | 51,13 % | 35,45 % | **1,442** | [1,414 ; 1,471] | <= 0,90 |

Effectifs : 26 172 pathogenes « seconds » (un autre pathogene au meme residu) contre 31 692 pathogenes seuls.

### Tableau 7 — H7 — l'association survit-elle a l'appariement sur l'attention ?

| Variants a preuve minimale (1 soumetteur, 1 etoile) | n | classes pathogenes | part |
|---|---:|---:|---:|
| un **autre** variant du meme residu est pathogene | 21 378 | 11 079 | 51,8243 % |
| aucun autre variant pathogene au meme residu | 463 466 | 6 112 | 1,3188 % |
| **rapport** | | | **39,298** |

IC 95 % [37,98 ; 40,65], bootstrap groupe par position sur 289 214 grappes. 1 788 872 variants sont a preuve minimale, 484 844 sont testables.

### Tableau 8 — symetrie du regroupement — descriptif post-hoc

| Contraste | Avec voisin de la meme classe | Sans | Rapport | IC 95 % |
|---|---:|---:|---:|---:|
| etre pathogene, avec un pathogene au meme residu | 51,824 % | 1,319 % | **39,30** | [37,98 ; 40,65] |
| etre benin, avec un benin au meme residu | 11,339 % | 4,663 % | **2,43** | [2,33 ; 2,54] |

Asymetrie : le voisinage pathogene est **16,2 fois** plus predictif que le voisinage benin. Descriptif post-hoc, sans verdict (voir le rapport).

### Tableau 9 — verdicts pre-enregistres (niveau primaire : 1 etoile et plus)

| # | Hypothese | Seuil | Mesure | Verdict |
|---|---|---:|---:|---|
| **H1** | les autres substitutions restent VUS (contrainte) | >= 1,05 | **0,672** | **rejetee** |
| **H2** | enrichissement en pathogenes — *declare non discriminant* | >= 1,50 | **3,530** | atteinte |
| **H3** | PM5 : classement moins ferme | >= 1,20 | **0,809** | **rejetee** |
| **H4** | PM5 : moins de preuve propre | <= 0,85 | **2,000** | **rejetee** |
| **H5** | PM5 : niveau de preuve plus bas | <= 0,90 | **1,442** | **rejetee** |
| **H6** | H1 n'est pas un effet regional | >= 1,05 | **0,724** | **rejetee** |
| **H7** | l'association survit a l'appariement sur l'attention | >= 1,50 | **39,298** | atteinte |

### Tableau 10 — couverture de la source et taux d'absence (phase 2)

| Classe | Variants | Portent une frequence rapportee |
|---|---:|---:|
| pathogene | 57 864 | 11,38 % |
| benin | 128 475 | 53,50 % |
| VUS incertain | 1 978 822 | 20,36 % |
| VUS conflit | 112 775 | 59,51 % |
| VUS sans classement | 1 | 0,00 % |
| **ensemble** | 2 277 937 | **23,94 %** |

Sur les 630 285 VUS testables, **18,40 %** portent une frequence : H10 est atteinte, la source suffit.

| Taux d'absence, rapporte a part | Groupe A (residu porteur d'un pathogene) | Groupe B |
|---|---:|---:|
| sans frequence rapportee | 90,28 % | 81,39 % |

### Tableau 11 — frequences par strate de profondeur (phase 2)

| Profondeur de la position | n groupe A | mediane A | n groupe B | mediane B |
|---|---:|---:|---:|---:|
| 2 variants | 737 | 2e-05 | 90 564 | 6e-05 |
| 3 variants | 452 | 2e-05 | 18 519 | 4e-05 |
| 4 variants | 169 | 2e-05 | 4 286 | 2e-05 |
| 5-6 variants | 75 | 2e-05 | 1 181 | 2e-05 |

Strate ecartee : 7+ variants, aucun variant du groupe A n'y porte de frequence. 115 983 variants a frequence sont retenus sur 115 988.

### Tableau 12 — verdicts de la phase 2

| # | Mesure | Seuil | Valeur | IC 95 % | Verdict |
|---|---|---:|---:|---:|---|
| **H10** | part des VUS portant une frequence | >= 0,10 | **0,1840** | — | atteinte |
| **H8** | P(un VUS du groupe A est plus rare qu'un du groupe B), intra-strate | >= 0,60 | **0,5825** | [0,5650 ; 0,6003] | **non tranchee** (l'IC franchit le seuil) |
| **H9** | rapport des medianes A / B | <= 0,50 | **0,3760** | [0,3305 ; 0,5527] | **non tranchee** (l'IC depasse le seuil) |

