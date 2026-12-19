<!-- Genere par scripts/10_tables_correction.py. Ne pas editer a la main. -->

#### Tableau C1 — le seuil pre-enregistre de H2 n'etait pas calibre

| Predicteur | Etendue, 650M | Etendue, 3B | Franchit le seuil 0,15 ? |
|---|---:|---:|---|
| ESM-2 (log-odds masque) | 0,0895 | 0,1238 | non |
| entropie de position (ablation) | 0,1429 | 0,2363 | **oui**, a 3B |
| hydrophobicite | 0,1338 | 0,1338 | non |
| BLOSUM62 | 0,1627 | 0,1627 | **oui**, a 650M et 3B |
| Grantham | 0,1817 | 0,1817 | **oui**, a 650M et 3B |

**3 des 4 predicteurs naifs franchissent le seuil** sur le meme jeu de 6 genes (entropie de position, BLOSUM62, Grantham). Personne ne soutiendrait que BLOSUM62 ou Grantham mesurent une performance « homogene entre genes » : le seuil ne separait donc pas ce qu'il pretendait separer.

#### Tableau C2 — distribution nulle de l'etendue, et test d'heterogeneite

| Modele | Etendue observee | Etendue mediane sous homogeneite | IC 95 % du nul | p | I² | p du Q de Cochran |
|---|---:|---:|---:|---:|---:|---:|
| ESM-2 650M | 0,0895 | 0,0633 | [0,0259 ; 0,1257] | 0,1796 | 0,550 | 0,0512 |
| ESM-2 3B | 0,1238 | 0,0642 | [0,0257 ; 0,1294] | 0,0347 | 0,803 | 0,0001 |

Le nul simule des genes qui ne different **pas**, chacun avec sa propre variance d'echantillonnage. **L'etendue observee a 650M est superieure a la mediane du nul**, pas inferieure : 0,0895 est ce que l'homogeneite produit deja, et un peu plus. Le raisonnement « 0,089 < 0,15 donc homogene » etait donc faux dans son principe meme.

#### Tableau C3 — intervalles de confiance : par etiquette contre par grappe de gene

| Quantite | IC 95 % par etiquette (publie) | Largeur | IC 95 % par grappe de gene | Largeur |
|---|---:|---:|---:|---:|
| AUROC poolee ESM-2 650M | [0,8967 ; 0,9226] | 0,0259 | [0,8397 ; 0,9483] | **0,1087** |
| H3 : ESM − meilleure base naive | [0,2065 ; 0,2561] | 0,0496 | [0,1458 ; 0,2861] | **0,1403** |
| H4 : ESM − null d'identite | [0,0878 ; 0,1313] | 0,0434 | [0,0236 ; 0,2188] | **0,1952** |
| H5 : ESM − entropie de position | [0,0107 ; 0,0290] | 0,0182 | [-0,0026 ; 0,0481] | **0,0507** |

14 genes reechantillonnes avec remise. Les IC publies traitaient 2 002 variants comme independants ; ce travail etablit pourtant lui-meme que l'identite de gene porte 0,800 d'AUROC a elle seule.

#### Tableau C4 — ce que la correction change aux verdicts

| # | Verdict publie | Ce que la correction change |
|---|---|---|
| H1 | atteint | **inchange** : la borne basse par grappe reste au-dessus de 0,80 |
| **H2** | **rejetee** | **le verdict tient sur son seuil, mais sa lecture etait fausse.** Le seuil n'etait pas calibre, et les vrais tests ne soutiennent pas l'homogeneite : a 3B, I² = 0,803 et p = 0,0001 **soutiennent l'heterogeneite** |
| H3 | atteint | **inchange** : IC par grappe [0,1458 ; 0,2861], toujours au-dessus de 0,10 |
| **H4** | atteint | **fragilise** : la borne basse par grappe tombe a 0,0236, **sous le seuil de 0,03**. Le point reste au-dessus, l'intervalle non |
| **H5** | **rejetee** | verdict inchange, mais l'ecart n'est **plus distinguable de zero** a 650M : IC par grappe [-0,0026 ; 0,0481] |
| H6, H7 | rejetee / atteint | **inchanges** |

