<!-- Genere par scripts/05_tables05.py. Ne pas editer a la main. -->

### Tableau 1 — provenance de l'ensemble d'orthologues

| | |
|---|---|
| Source | Ensembl Compara, release **116** (REST 116) |
| Genes interroges | 14 |
| Orthologues, mediane par gene interroge | 210 |
| Especes, mediane par gene interroge | 188 |
| Selection d'especes | **aucune** : tous les orthologues rendus sont retenus |
| Genes retenus apres la regle de concordance | **13** sur 14 |
| Genes exclus | **KRAS** (sequence Ensembl != UniProt (188 vs 189 aa)) |
| Variants scores (profondeur de colonne >= 20) | **1 967** (1 196 pathogenes, 771 benins) |

### Tableau 2 — AUROC poolee de chaque predicteur

| Predicteur | Exterieur a ESM-2 ? | AUROC poolee |
|---|---|---:|
| ESM-2 650M, log-odds masque | non | 0,9085 |
| entropie de colonne (orthologues) | **oui** | 0,9000 |
| conservation JSD (orthologues) | **oui** | 0,8972 |
| ESM-2, entropie de position (ablation emboitee) | non | 0,8881 |
| frequence du mutant dans la colonne (orthologues) | **oui** | 0,8149 |
| null d'identite de gene | — | 0,7939 |

### Tableau 3 — tests d'equivalence, profondeur de colonne >= 20

| # | Comparaison | Delta | IC 95 % groupe par gene | Marge | Verdict |
|---|---|---:|---:|---:|---|
| **H1** | ESM-2 log-odds contre conservation positionnelle (JSD) | 0,0113 | [-0,0369 ; 0,0588] | ±0,0180 | **indetermine** |
| **H2** | entropie de position ESM-2 contre entropie de colonne | -0,0119 | [-0,0697 ; 0,0290] | ±0,0180 | **indetermine** |
| **H3** | substitution contre position, sur comparateur NON emboite | -0,0823 | [-0,1065 ; -0,0510] | ±0,0180 | **le second apporte** |
| **H4a** | ESM-2 contre null d'identite de gene | 0,1145 | [0,0302 ; 0,2253] | ±0,0180 | **le premier apporte** |
| **H4b** | conservation contre null d'identite de gene | 0,1033 | [0,0143 ; 0,2132] | ±0,0180 | **indetermine** |

Marge d'equivalence **0,0180**, derivee avant tout calcul de 0,05 de taux de faux positifs a 0,90 de sensibilite.

### Tableau 4 — sensibilite au seuil de profondeur de colonne

| Profondeur minimale | Variants | # | Delta | IC 95 % groupe par gene | Verdict |
|---:|---:|---|---:|---:|---|
| 10 | 1 967 | **H1** | 0,0113 | [-0,0369 ; 0,0588] | **indetermine** |
|  |  | **H2** | -0,0119 | [-0,0697 ; 0,0290] | **indetermine** |
|  |  | **H3** | -0,0823 | [-0,1065 ; -0,0510] | **le second apporte** |
|  |  | **H4a** | 0,1145 | [0,0302 ; 0,2253] | **le premier apporte** |
|  |  | **H4b** | 0,1033 | [0,0143 ; 0,2132] | **indetermine** |
| 20 | 1 967 | **H1** | 0,0113 | [-0,0369 ; 0,0588] | **indetermine** |
|  |  | **H2** | -0,0119 | [-0,0697 ; 0,0290] | **indetermine** |
|  |  | **H3** | -0,0823 | [-0,1065 ; -0,0510] | **le second apporte** |
|  |  | **H4a** | 0,1145 | [0,0302 ; 0,2253] | **le premier apporte** |
|  |  | **H4b** | 0,1033 | [0,0143 ; 0,2132] | **indetermine** |
| 40 | 1 963 | **H1** | 0,0106 | [-0,0371 ; 0,0578] | **indetermine** |
|  |  | **H2** | -0,0118 | [-0,0697 ; 0,0293] | **indetermine** |
|  |  | **H3** | -0,0809 | [-0,1051 ; -0,0478] | **le second apporte** |
|  |  | **H4a** | 0,1124 | [0,0268 ; 0,2241] | **le premier apporte** |
|  |  | **H4b** | 0,1018 | [0,0101 ; 0,2128] | **indetermine** |

### Tableau 5 — H5, redondance entre le signal positionnel d'ESM-2 et la conservation

| | |
|---|---|
| Spearman poolee | **0,7539** |
| IC 95 % groupe par gene | [0,5997 ; 0,8135] |
| Seuils pre-enregistres | >= 0,70 redondance large ; <= 0,40 mesures differentes |
| Etendue entre genes | 0,7865 |
| Etendue mediane sous homogeneite | 0,3114 |
| p de l'etendue | **0,0015** |

### Tableau 6 — AUROC intra-gene sur les genes evaluables

| Predicteur | Mediane intra-gene | Etendue |
|---|---:|---:|
| ESM-2 650M, log-odds masque | 0,9059 | 0,0895 |
| entropie de colonne (orthologues) | 0,8966 | 0,1199 |
| conservation JSD (orthologues) | 0,8883 | 0,1888 |
| ESM-2, entropie de position (ablation emboitee) | 0,8698 | 0,1429 |
| frequence du mutant dans la colonne (orthologues) | 0,8437 | 0,1641 |

Sur les 6 genes evaluables : ATM, BRCA1, BRCA2, MLH1, MSH2, TP53.

