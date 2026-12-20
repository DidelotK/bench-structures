<!-- Genere par scripts/06_tables07.py. Ne pas editer a la main. -->

### Tableau 1 — provenance des dumps Compara, et leur validation

| Fichier | Taille annoncee | Taille obtenue | Somme de controle | Release |
|---|---:|---:|---|---:|
| `Compara.116.protein_default.homologies.tsv.gz` | 10,46 Gio | 10,46 Gio | **concorde** | 116 |
| `Compara.116.protein_default.aln.emf.gz` | 1,21 Gio | 1,21 Gio | **concorde** | 116 |

Les deux dumps sont telecharges vers un fichier temporaire, verifies sur la taille annoncee **et** sur la somme de controle publiee par Ensembl, puis renommes atomiquement. Un fichier sans sa marque de validation est retelecharge : un dump de plusieurs Gio interrompu ne doit jamais etre relu comme valide.

Le client s'annonce `bench-structures/1.0 (research benchmark; automated client)` — identifiant **generique**, sans nom ni adresse. La voie en masse n'emet aucune requete a l'API REST.

### Tableau 2 — la voie en masse contre la methode publiee, sur le panel

| Score | AUROC publiee (analyse 05) | AUROC en masse | Ecart absolu | Dans la marge ? |
|---|---:|---:|---:|---|
| conservation, entropie de colonne | 0,9000 | 0,9011 | 0,0011 | **oui** |
| conservation, divergence de Jensen-Shannon de la colonne | 0,8972 | 0,8979 | 0,0007 | **oui** |
| conservation, frequence du residu mutant | 0,8149 | 0,8165 | 0,0016 | **oui** |

Critere pre-enregistre : les trois ecarts absolus <= marge pre-enregistree, marge 0,0180. Recalcul sur **exactement** les 1 967 memes variants et les 14 memes genes du panel, a la profondeur de colonne 10 de l'analyse 05.

**La voie en masse est jugee equivalente a la methode publiee au perimetre du panel**, et l'extension l'utilise. Les trois ecarts sont d'un ordre de grandeur sous la marge.

Le repli etait le defaut ecrit d'avance, non parce que la voie REST serait meilleure — rien ne le dit — mais parce qu'on ne remplace pas un instrument valide par un instrument non valide au milieu d'une extension de perimetre.

### Tableau 3 — ce que la conservation couvre, et ce qu'elle laisse dehors

| | |
|---|---:|
| Genes du perimetre de l'analyse 06 | 6 877 |
| Genes scores | **6 421** |
| Genes exclus | 456 |
| &nbsp;&nbsp;dont « sequence Ensembl != proteome » | 285 |
| &nbsp;&nbsp;dont « < 50 orthologues » | 169 |
| &nbsp;&nbsp;dont « aucun arbre proteique dans le dump » | 2 |
| Variants evalues a la profondeur 20 | **58 160** |
| Genes correspondants | 6 417 |
| Variants sur genes a deux classes (perimetre du null) | 38 762 |

Un gene sans arbre proteique, sans assez d'orthologues, ou dont la sequence Ensembl contredit le proteome est **exclu et compte, jamais impute**. L'exclusion pour sequence discordante est la meme regle qui avait attrape KRAS en analyse 05 : si la proteine d'Ensembl et celle scoree par ESM-2 different, les colonnes de l'alignement ne correspondent pas aux positions de ClinVar, et le score serait faux sans rien signaler.

### Tableau 4 — AUROC poolee de chaque predicteur

| Predicteur | AUROC poolee |
|---|---:|
| ESM-2, log-odds masque | 0,9022 |
| ESM-2, entropie de position | 0,8686 |
| conservation, divergence de Jensen-Shannon de la colonne | 0,8783 |
| conservation, entropie de colonne | 0,8921 |
| conservation, frequence du residu mutant | 0,8180 |
| null d'identite de gene (laisser-un-dehors lisse) | 0,9171 |

Modele primaire **650M**, profondeur de colonne 20, 58 160 variants. Les trois scores de conservation sont **exterieurs a ESM-2** : construits depuis les arbres Compara, jamais derives d'une distribution du modele. C'est ce qui donne sa valeur a la comparaison.

Comme en analyse 06, l'AUROC poolee du null d'identite de gene est calculee ici sur le perimetre entier et **n'est pas l'adversaire de H4a** : celle-ci est rendue sur les seuls genes a deux classes.

### Tableau 5 — les cinq comparaisons au perimetre etendu

| # | Comparaison | Ecart | IC 95 % groupe par gene | Verdict |
|---|---|---:|---:|---|
| **H1** | ESM-2 log-odds contre conservation positionnelle (JSD) | 0,0239 | [0,0133 ; 0,0347] | **indetermine** |
| **H2** | entropie de position ESM-2 contre entropie de colonne | -0,0235 | [-0,0358 ; -0,0114] | **indetermine** |
| **H3** | substitution contre position, comparateur NON emboite | -0,0603 | [-0,0663 ; -0,0544] | **le second apporte** |
| **H4a** | ESM-2 contre null d'identite de gene | 0,0371 | [0,0215 ; 0,0547] | **le premier apporte** |
| **H4b** | conservation contre null d'identite de gene | 0,0038 | [-0,0112 ; 0,0216] | **indetermine** |

Regle de decision pre-enregistree (amendement du 20 decembre) : **atteinte** si l'IC exclut entierement la bande [−marge ; +marge] par le haut, **rejetee** s'il l'exclut par le bas, **indeterminee** sinon. Marge 0,0180, 10 000 tirages, graine 0. La grappe est le **gene**, pas le variant.

Aucune hypothese nouvelle : ce sont les cinq comparaisons de l'analyse 05, transportees telles quelles au perimetre etendu.

### Tableau 6 — sensibilite au seuil de profondeur de colonne

| # | profondeur 10 | profondeur 40 | profondeur 20 (primaire) |
|---|---:|---:|---:|
| **H1** | 0,0240 | 0,0240 | 0,0239 |
| **H2** | -0,0238 | -0,0229 | -0,0235 |
| **H3** | -0,0605 | -0,0599 | -0,0603 |
| **H4a** | 0,0368 | 0,0381 | 0,0371 |
| **H4b** | 0,0034 | 0,0047 | 0,0038 |

Estimations **ponctuelles**, sans IC : l'amendement prevoit le bootstrap complet a la seule profondeur primaire. Elles servent a voir si un verdict tiendrait a un autre seuil de profondeur de colonne, pas a le trancher.

| Profondeur | Variants | Genes |
|---:|---:|---:|
| 10 | 58 243 | 6 418 |
| 20 | 58 160 | 6 417 |
| 40 | 57 939 | 6 405 |

### Tableau 7 — l'effet de la taille du modele, et s'il est etabli

| # | Ecart 650M | Ecart 3B | Difference 3B − 650M | IC 95 % de la difference | Etablie ? |
|---|---:|---:|---:|---:|---|
| **H1** | 0,0239 | 0,0256 | 0,0017 | [-0,0018 ; 0,0054] | non |
| **H2** | -0,0235 | -0,0319 | -0,0083 | [-0,0133 ; -0,0032] | **oui** |
| **H4a** | 0,0371 | 0,0394 | 0,0023 | [-0,0019 ; 0,0065] | non |

**IC calcule APRES avoir vu les estimations ponctuelles de 04_evaluate07.py. Ne change aucun verdict pre-enregistre ; repond a la seule question : la difference entre tailles est-elle etablie ?**

Les genes sont reechantillonnes **une seule fois par tirage** et les deux modeles recalcules sur le meme rechantillon : les deux ecarts sont apparies par gene. Les traiter comme independants surestimerait la variance de leur difference. H3, H4b ne font pas intervenir ESM-2 ; leur ecart est identique aux deux tailles, et le script le **verifie** au lieu de le supposer.

| # | IC 95 % a 650M | enjambe la bande ? | IC 95 % a 3B | enjambe la bande ? |
|---|---:|---|---:|---|
| **H1** | [0,0133 ; 0,0347] | **oui** | [0,0150 ; 0,0363] | **oui** |
| **H2** | [-0,0358 ; -0,0114] | **oui** | [-0,0450 ; -0,0190] | non |
| **H4a** | [0,0215 ; 0,0547] | non | [0,0231 ; 0,0574] | non |

Un IC qui enjambe la bande d'equivalence signale un verdict **non etabli a cette taille**, quel que soit le mot que la regle de decision y attache. C'est le controle qui manquait a H3 de l'analyse 06, et il est fait ici avant la redaction, non apres.

