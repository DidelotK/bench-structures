<!-- Genere par scripts/06_tables.py. Ne pas editer a la main. -->

### Tableau 1 — recensement

| Niveau de preuve | Genes | Variants | Pathogenes | Benins | Positions etiquetees | Positions mixtes | Fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus | 14 762 | 187 049 | 58 188 | 128 861 | 167 622 | **302** | 0,180 % |
| 2 etoiles et plus | 7 068 | 62 666 | 24 655 | 38 011 | 56 623 | **52** | 0,092 % |
| 3 etoiles et plus | 127 | 4 703 | 3 319 | 1 384 | 3 782 | **15** | 0,397 % |

### Tableau 2 — journal de filtrage (toutes lignes de ClinVar)

| Etape | Lignes |
|---|---:|
| lignes lues dans variant_summary.txt.gz | 9 364 263 |
| assemblage different de GRCh38 | 4 715 923 |
| type different de single nucleotide variant | 352 499 |
| pas de notation p.Xaa###Yaa | 1 618 668 |
| non-sens, synonyme ou codon stop | 101 459 |
| **faux-sens identifies** | 2 575 714 |
| niveau de preuve exclu (0 etoile ou conflicting) | 222 550 |
| classification ambigue (P et B melanges) | 2 |
| ni pathogene ni benin (VUS, reponse au traitement...) | 2 149 409 |
| symbole de gene absent de Swiss-Prot | 1 414 |
| position au-dela de la sequence canonique | 844 |
| residu sauvage discordant avec UniProt | 12 931 |
| **retenus avant deduplication** | 188 564 |
| doublons fusionnes (meme substitution) | 1 515 |
| **variants faux-sens uniques retenus** | 187 049 |

### Tableau 3 — verification croisee contre l'analyse 01

| Grandeur, sur le panel de 14 genes a >= 2 etoiles | Analyse 01 | Analyse 02 |
|---|---:|---:|
| variants etiquetes | 2 002 | 2 002 |
| positions etiquetees | 1 425 | 1 425 |
| positions mixtes | 12 | 12 |

Les deux pipelines sont independants : l'analyse 01 part d'accessions UniProt figees gene par gene, l'analyse 02 du proteome Swiss-Prot entier (20 429 entrees, regle de la sequence la plus longue). Ils tombent sur les memes 12 positions mixtes.

### Tableau 4 — detail des genes du panel de l'analyse 01

| Gene | Longueur (aa) | Pathogenes | Benins | Positions etiquetees | Positions mixtes |
|---|---:|---:|---:|---:|---:|
| APC | 2 843 | 14 | 42 | 51 | 0 |
| ATM | 3 056 | 73 | 33 | 94 | 0 |
| BRCA1 | 1 863 | 158 | 185 | 246 | 3 |
| BRCA2 | 3 418 | 99 | 216 | 273 | 0 |
| CDH1 | 882 | 15 | 76 | 80 | 0 |
| KRAS | 189 | 35 | 0 | 21 | 0 |
| MLH1 | 756 | 138 | 32 | 113 | 2 |
| MSH2 | 934 | 116 | 59 | 129 | 0 |
| PIK3CA | 1 068 | 49 | 3 | 39 | 0 |
| PTEN | 403 | 187 | 6 | 102 | 0 |
| RB1 | 928 | 17 | 34 | 48 | 0 |
| STK11 | 433 | 21 | 2 | 17 | 0 |
| TP53 | 393 | 205 | 75 | 150 | 6 |
| VHL | 213 | 104 | 8 | 62 | 1 |
| **total** | — | — | — | **1 425** | **12** |

### Tableau 5 — observe contre attendu, nuls A et B

| Niveau | Observe | Attendu nul A | obs/att A | Attendu nul B | obs/att B | p (nul B) |
|---|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus | 302 | 1 548,6 | **0,195** | 3 566,2 | **0,085** | 0,0001 |
| 2 etoiles et plus | 52 | 311,2 | **0,167** | 1 086,6 | **0,048** | 0,0001 |
| 3 etoiles et plus | 15 | 58,2 | **0,258** | 171,4 | **0,087** | 0,0001 |

### Tableau 6 — nul C, echelle de permutation (niveau 2 etoiles et plus)

| Echelle W | Bins actifs | Variants permutes | Attendu | Ecart-type | obs/att | p |
|---|---:|---:|---:|---:|---:|---:|
| 5 residus | 167 | 635 | 117,3 | 5,64 | **0,443** | 0,0001 |
| 10 residus | 269 | 1 298 | 182,6 | 7,40 | **0,285** | 0,0001 |
| 25 residus | 504 | 3 281 | 323,8 | 10,74 | **0,161** | 0,0001 |
| 50 residus | 729 | 6 366 | 482,0 | 13,61 | **0,108** | 0,0001 |
| 100 residus | 936 | 11 137 | 673,9 | 16,69 | **0,077** | 0,0001 |
| 200 residus | 998 | 16 811 | 848,6 | 19,09 | **0,061** | 0,0001 |
| 500 residus | 959 | 24 630 | 1 019,5 | 21,50 | **0,051** | 0,0001 |
| gene entier (= nul B) | — | — | 1 086,6 | — | **0,048** | 0,0001 |

### Tableau 7 — nul C, verdict de l'amendement (QUESTION.md section 8)

| Critere declare a l'aveugle | Mesure | Issue |
|---|---:|---|
| rapport <= 0,50 a W = 25 -> deficit local au residu | 0,161 | **oui** |
| rapport > 0,80 des W = 200 -> segregation regionale | 0,061 | **non** |

### Tableau 8 — nul C aux trois niveaux de preuve, rapport obs/att

| Echelle W | 1 etoile et plus | 2 etoiles et plus | 3 etoiles et plus |
|---|---:|---:|---:|
| 5 residus | 0,468 | 0,443 | 0,499 |
| 10 residus | 0,316 | 0,285 | 0,380 |
| 25 residus | 0,192 | 0,161 | 0,232 |
| 50 residus | 0,145 | 0,108 | 0,172 |
| 100 residus | 0,113 | 0,077 | 0,128 |
| 200 residus | 0,097 | 0,061 | 0,108 |
| 500 residus | 0,087 | 0,051 | 0,091 |
| gene entier (= nul B) | 0,085 | 0,048 | 0,087 |

### Tableau 9 — H4, Spearman profondeur d'annotation / fraction mixte

| Niveau | Tous genes | n | Genes portant les deux classes | n |
|---|---:|---:|---:|---:|
| 1 etoile et plus | 0,181 | 14 762 | 0,285 | 3 197 |
| 2 etoiles et plus | 0,117 | 7 068 | 0,171 | 1 850 |
| 3 etoiles et plus | 0,273 | 127 | 0,271 | 108 |

### Tableau 10 — verdicts pre-enregistres (niveau primaire 2 etoiles et plus)

| # | Hypothese | Seuil pre-enregistre | Mesure | Verdict |
|---|---|---|---:|---|
| **H1** | La rarete est mecanique (nul A) | ratio obs/att >= 0,90 | **0,167** | **rejetee** |
| **H2** | Sous-representation active (nul B) | ratio obs/att <= 0,80 | **0,048** | atteint |
| **H3** | H2 statistiquement etablie | p < 0,01 | **0,0001** | atteint |
| **H4** | L'effet n'est pas qu'une affaire de profondeur | Spearman > 0,50 | **0,117** | **rejetee** |
| **H5** | Le resultat depend du niveau de preuve | rapport > 2,0 ou < 0,5 | **0,454** | atteint |

