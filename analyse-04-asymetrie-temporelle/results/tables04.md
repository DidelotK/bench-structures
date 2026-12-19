<!-- Genere par scripts/10_tables04.py. Ne pas editer a la main. -->

### Tableau 1 — les onze instantanes annuels

| Instantane | Taille | Faux-sens uniques | Dont >= 1 etoile | MD5 |
|---|---:|---:|---:|---|
| 2016-12 | 11,3 Mo | 63 709 | 41 725 | `1f48decdf7191c25…` |
| 2017-12 | 22,3 Mo | 109 948 | 87 176 | `4dc627d8a1bb741f…` |
| 2018-12 | 33,9 Mo | 168 312 | 146 095 | `875e94606aa46f04…` |
| 2019-12 | 40,7 Mo | 196 725 | 172 480 | `02e731b6ca811432…` |
| 2020-12 | 66,9 Mo | 305 384 | 278 957 | `b5514cf2cd04dbef…` |
| 2021-12 | 95,3 Mo | 392 150 | 362 036 | `3ee0fffdc759cc98…` |
| 2022-12 | 145,3 Mo | 591 162 | 562 311 | `a31399b9f6a9454d…` |
| 2023-12 | 218,0 Mo | 1 087 353 | 1 060 909 | `d3c5f786ef778115…` |
| 2024-12 | 287,3 Mo | 1 422 134 | 1 381 836 | `a6b2a4efaa501aff…` |
| 2025-12 | 412,1 Mo | 2 102 402 | 2 008 324 | `28b6e20193a582dc…` |
| 2026-12 | 458,6 Mo | 2 366 924 | 2 276 878 | `0df8dab38e3446f6…` |

Total telecharge : 1,79 Go. Le NCBI ne publie pas de `.md5` pour ces archives ; celui de chaque fichier est calcule et enregistre.

### Tableau 2 — stabilite du schema sur la plage retenue

| Instantane | Colonnes | Colonne `Oncogenicity` | Vocabulaire `ClinicalSignificance` |
|---|---:|---|---:|
| 2016-12 | 30 | non | 13 valeurs |
| 2017-12 | 30 | non | 73 valeurs |
| 2018-12 | 31 | non | 55 valeurs |
| 2019-12 | 31 | non | 48 valeurs |
| 2020-12 | 34 | non | 48 valeurs |
| 2021-12 | 34 | non | 53 valeurs |
| 2022-12 | 34 | non | 22 valeurs |
| 2023-12 | 34 | non | 26 valeurs |
| 2024-12 | 40 | oui | 28 valeurs |
| 2025-12 | 43 | oui | 32 valeurs |
| 2026-12 | 43 | oui | 40 valeurs |

Le recensement **s'arrete** sur toute valeur de `ReviewStatus` absente de sa table de correspondance. Il ne s'est arrete sur aucun des onze instantanes : le vocabulaire des niveaux de preuve est donc entierement couvert, renommage de 2024 compris.

### Tableau 3 — controle de la scission germinal / somatique de 2024 (H5)

| Mesure | Valeur |
|---|---:|
| pathogenes a >= 1 etoile en 2023 | 38 772 |
| absents du recensement 2024 | 18 |
| perdent leur etiquette germinale, toute cause | 3 (0,0077 %) |
| **dont `Oncogenicity` non vide — c'est H5** | **0** (0,0000 %) |
| dont `Oncogenicity` vide | 3 |

Seuil fixe a l'aveugle : < 2 %. **H5 est atteinte**, et tres largement : la scission de 2024 ne fabrique **aucune** perte d'etiquette parmi les pathogenes. La plage primaire reste **2016-2026**.

### Tableau 4 — le dispositif pathogene, par transition

| Transition | Residus cas | Temoins disponibles | Temoins retenus |
|---|---:|---:|---:|
| 2016->2017 | 135 | 30 719 | 2 700 |
| 2017->2018 | 264 | 67 665 | 5 280 |
| 2018->2019 | 264 | 112 079 | 5 280 |
| 2019->2020 | 576 | 131 284 | 11 520 |
| 2020->2021 | 611 | 212 649 | 12 220 |
| 2021->2022 | 1 209 | 273 397 | 24 180 |
| 2022->2023 | 1 544 | 415 833 | 30 880 |
| 2023->2024 | 1 908 | 844 896 | 38 160 |
| 2024->2025 | 1 824 | 1 097 237 | 36 467 |
| 2025->2026 | 1 916 | 1 601 334 | 38 320 |

46 strates (profondeur a T-1) x (transition) non vides. 186 433 residus sont reechantillonnes par le bootstrap. L'echantillonnage des temoins est plafonne a 20 par cas.

### Tableau 5 — le dispositif benin, par transition

| Transition | Residus cas | Temoins disponibles | Temoins retenus |
|---|---:|---:|---:|
| 2016->2017 | 211 | 27 682 | 4 220 |
| 2017->2018 | 554 | 63 244 | 11 080 |
| 2018->2019 | 187 | 107 579 | 3 740 |
| 2019->2020 | 2 393 | 125 887 | 47 860 |
| 2020->2021 | 1 195 | 191 884 | 23 900 |
| 2021->2022 | 1 526 | 249 125 | 30 520 |
| 2022->2023 | 5 615 | 384 575 | 112 300 |
| 2023->2024 | 5 125 | 788 896 | 102 500 |
| 2024->2025 | 5 038 | 1 026 557 | 100 760 |
| 2025->2026 | 4 169 | 1 509 498 | 83 380 |

44 strates (profondeur a T-1) x (transition) non vides. 400 650 residus sont reechantillonnes par le bootstrap. L'echantillonnage des temoins est plafonne a 20 par cas.

### Tableau 6 — resultat pathogene

| Statistique | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| reclassement (primaire) | 7,509 % | 0,308 % | **25,634** | [23,103 ; 28,501] |
| arrivee (secondaire) | 39,913 % | 2,244 % | **17,726** | [16,266 ; 19,353] |

Reclassement : 8 430 variants au denominateur cote cas, 268 950 cote temoin.

### Tableau 7 — resultat benin (controle de falsification)

| Statistique | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| reclassement (primaire) | 1,171 % | 0,505 % | **3,330** | [2,899 ; 3,796] |
| arrivee (secondaire) | 9,174 % | 3,471 % | **2,615** | [2,390 ; 2,859] |

Reclassement : 19 641 variants au denominateur cote cas, 684 391 cote temoin.

### Tableau 8 — cas contre temoin apparie sur la contrainte

| Bras | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| **pathogene (H6)** | 9,743 % | 6,486 % | **2,605** | [2,396 ; 2,852] |
| benin (post-hoc descriptif) | 1,578 % | 0,872 % | 3,576 | [3,058 ; 4,245] |

Pour memoire, avec le temoin large de la section 5 le bras pathogene valait **25,634**. Le temoin apparie sur la contrainte est constitue des residus dont le premier pathogene arrive **plus tard** : 20 335 variants au denominateur, contre 6 497 cote cas, sur 40 strates.

Garde-fou de code : ce script recalcule le temoin large et retrouve **25,6338**, identique a H1 — les deux implementations ne divergent pas.

### Tableau 9 — le bras a fenetre appariee est structurellement degenere

| Bras | Variants cas | Evenements cas | Variants temoin | Evenements temoin |
|---|---:|---:|---:|---:|
| pathogene (H8) | 4 959 | 206 | 13 895 | **0** |
| benin (post-hoc) | 9 657 | 150 | 27 892 | **0** |

**Zero evenement temoin, exactement**, et non « trop peu ». Un residu sans declencheur dans la fenetre n'a par definition aucun variant pathogene a T+1, or c'est precisement l'evenement mesure : le declencheur et l'evenement sont la meme sorte de chose. Le denominateur de Mantel-Haenszel est nul par construction et **H8 n'est pas rendu**.

### Tableau 10 — ce que chaque temoin controle, et ce qu'il laisse passer

| Temoin | Derive globale | Contrainte | Duree d'observation | Rapport MH |
|---|---|---|---|---:|
| large, section 5 (H1) | oui | **non** | non | 25,634 |
| apparie sur la contrainte, section 10 (H6) | oui | oui | **non** | 2,605 |
| **a fenetre appariee, section 12 (H8)** | oui | oui | oui | **non calculable** |

Chaque ligne ajoute un controle a la precedente. La derniere aurait ete la seule dont le rapport soit interpretable comme un effet de **date d'arrivee** — et elle est structurellement impossible. **L'asymetrie temporelle n'est donc pas etablie.**

### Tableau 11 — verdicts pre-enregistres

| # | Mesure | Seuil | Valeur | Verdict |
|---|---|---:|---:|---|
| **H1** | rapport MH du reclassement vers pathogene | >= 1,50 | **25,634** | atteinte |
| **H2** | borne basse de l'IC 95 % de H1 | > 1,00 | **23,103** | atteinte |
| **H3** | rapport MH des arrivees | >= 1,50 | **17,726** | atteinte |
| **H4** | meme rapport, controle benin | <= 1,25 | **3,330** | **rejetee** |
| **H5** | part des pathogenes 2023 perdus par la scission | < 0,02 | **0,0000** | atteinte |
| **H6** | **rapport MH, temoin apparie sur la contrainte** | >= 1,50 | **2,605** | atteinte |
| **H7** | borne basse de l'IC 95 % de H6 | > 1,00 | **2,396** | atteinte |
| **H8** | **rapport MH, fenetre appariee — resultat principal** | >= 1,50 | **—** | non rendu |
| **H9** | borne basse de l'IC 95 % de H8 | > 1,00 | **—** | non rendu |

