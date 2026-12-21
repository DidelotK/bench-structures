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

Critere pre-enregistre : les trois ecarts absolus <= marge pre-enregistree, marge 0,0180. Recalcul sur **exactement** les 1 967 memes variants que l'analyse 05, aucun laisse de cote (1 967 recalcules), a la profondeur de colonne 10. Les 14 genes du panel ont tous un arbre proteique dans le dump (14 sur 14) ; le jeu de variants publie, lui, ne couvre pas KRAS, que l'analyse 05 avait exclu pour sequence discordante.

**La voie en masse est jugee equivalente a la methode publiee au perimetre du panel**, et l'extension l'utilise. Les trois ecarts sont d'un ordre de grandeur sous la marge.

Le repli etait le defaut ecrit d'avance, non parce que la voie REST serait meilleure — rien ne le dit — mais parce qu'on ne remplace pas un instrument valide par un instrument non valide au milieu d'une extension de perimetre.

**Trois limites de cette validation, qu'il faut lire avec elle.** **(1)** Le critere porte sur des estimations **ponctuelles** : aucun intervalle n'accompagne les trois ecarts. Un test d'equivalence en bonne et due forme exigerait que l'IC de l'ecart tienne dans la bande ; tel quel, le dispositif conclut des que le point y tombe, donc il peut declarer une equivalence alors que la vraie difference est a la marge. La comparaison etant parfaitement appariee, ce calcul aurait ete bon marche. **(2)** L'AUROC est un critere d'accord **faible** : deux instruments peuvent classer les variants differemment et rendre la meme AUROC. Aucune concordance de rangs variant par variant n'est calculee, alors que les scores publies de l'analyse 05 sont sur disque. Le pre-enregistrement annoncait que « les scores differeront d'un montant que je ne connais pas » : ce montant n'a jamais ete mesure, seulement son effet agrege. **(3)** Le domaine de validation ne couvre pas celui de l'extension, sur un axe quantifiable : voir le tableau suivant.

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
| Variants sur genes a deux classes (perimetre de H4a et H4b) | 38 762 |
| **Genes** a deux classes (grappes de H4a et H4b) | **1 738** |

**Le panel sur lequel la voie a ete validee n'echantillonne pas le domaine ou elle est appliquee.** Ses 14 genes ont entre 138 et 255 orthologues retenus. Le perimetre etendu descend jusqu'au plancher de 50 fixe par le script, et **1 057 genes (16,5 %) sont sous le minimum du panel** (mediane du perimetre : 202). La validation n'a donc teste l'instrument sur aucun gene proche de ce plancher. C'est un axe de generalisation distinct de celui que le pre-enregistrement declarait (« genes longs, bien annotes et tres etudies »), et il est mesurable, donc il est mesure ici.

Un gene sans arbre proteique, sans assez d'orthologues, ou dont la sequence Ensembl contredit le proteome est **exclu et compte, jamais impute**. L'exclusion pour sequence discordante est la meme regle qui avait attrape KRAS en analyse 05 : si la proteine d'Ensembl et celle scoree par ESM-2 different, les colonnes de l'alignement ne correspondent pas aux positions de ClinVar, et le score serait faux sans rien signaler.

### Tableau 4 — AUROC poolee de chaque predicteur

| Predicteur | AUROC poolee |
|---|---:|
| ESM-2, log-odds masque | 0,9032 |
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
| **H1** | ESM-2 log-odds contre conservation positionnelle (JSD) | 0,0249 | [0,0144 ; 0,0355] | **indetermine** |
| **H2** | entropie de position ESM-2 contre entropie de colonne | -0,0235 | [-0,0358 ; -0,0114] | **indetermine** |
| **H3** | substitution contre position, comparateur NON emboite | -0,0603 | [-0,0663 ; -0,0544] | **le second apporte** |
| **H4a** | ESM-2 contre null d'identite de gene | 0,0383 | [0,0231 ; 0,0558] | **le premier apporte** |
| **H4b** | conservation contre null d'identite de gene | 0,0038 | [-0,0112 ; 0,0216] | **indetermine** |

Regle de decision pre-enregistree (amendement du 20 decembre) : **atteinte** si l'IC exclut entierement la bande [−marge ; +marge] par le haut, **rejetee** s'il l'exclut par le bas, **indeterminee** sinon. Marge 0,0180, 10 000 tirages, graine 0. La grappe est le **gene**, pas le variant.

Aucune hypothese nouvelle : ce sont les cinq comparaisons de l'analyse 05, transportees telles quelles au perimetre etendu.

### Tableau 6 — sensibilite au seuil de profondeur de colonne

| # | profondeur 10 | profondeur 40 | profondeur 20 (primaire) |
|---|---:|---:|---:|
| **H1** | 0,0250 | 0,0250 | 0,0249 |
| **H2** | -0,0238 | -0,0229 | -0,0235 |
| **H3** | -0,0605 | -0,0599 | -0,0603 |
| **H4a** | 0,0381 | 0,0393 | 0,0383 |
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
| **H1** | 0,0249 | 0,0261 | 0,0012 | [-0,0023 ; 0,0049] | non |
| **H2** | -0,0235 | -0,0319 | -0,0083 | [-0,0133 ; -0,0032] | **oui** |
| **H4a** | 0,0383 | 0,0401 | 0,0017 | [-0,0024 ; 0,0059] | non |

**IC calcule APRES avoir vu les estimations ponctuelles de 04_evaluate07.py. Ne change aucun verdict pre-enregistre ; repond a la seule question : la difference entre tailles est-elle etablie ?**

Les genes sont reechantillonnes **une seule fois par tirage** et les deux modeles recalcules sur le meme rechantillon : les deux ecarts sont apparies par gene. Les traiter comme independants surestimerait la variance de leur difference. H3, H4b ne font pas intervenir ESM-2 ; leur ecart est identique aux deux tailles, et le script le **verifie** au lieu de le supposer.

| # | IC 95 % a 650M | enjambe la bande ? | IC 95 % a 3B | enjambe la bande ? |
|---|---:|---|---:|---|
| **H1** | [0,0144 ; 0,0355] | **oui** | [0,0156 ; 0,0368] | **oui** |
| **H2** | [-0,0358 ; -0,0114] | **oui** | [-0,0450 ; -0,0190] | non |
| **H4a** | [0,0231 ; 0,0558] | non | [0,0241 ; 0,0581] | non |

Un IC qui enjambe la bande d'equivalence signale un verdict **non etabli a cette taille**, quel que soit le mot que la regle de decision y attache. C'est le controle qui manquait a H3 de l'analyse 06, et il est fait ici avant la redaction, non apres.

### Tableau 8 — H4a moins H4b : l'asymetrie, testee

| Taille | Difference | IC 95 % | Zero dans l'IC ? | Verdict |
|---|---:|---:|---|---|
| 650M | 0,0346 | [0,0230 ; 0,0460] | **non** | **le premier apporte** |
| 3B | 0,0363 | [0,0247 ; 0,0480] | **non** | **le premier apporte** |

(ESM-2 - null) - (conservation - null), soit ESM-2 - conservation sur les genes a deux classes, sur 38 762 variants et 1 738 genes. **H4a et H4b partagent le meme null : leur difference ne depend plus de lui. Un IC qui contient zero signifie que l'asymetrie entre les deux verdicts n'est PAS etablie.**

**Resultat : l'asymetrie est etablie, et plus nettement que H1.** Sur ce sous-ensemble, l'intervalle est entierement au-dessus de la marge (0,0180), alors que celui de H1 sur le perimetre entier l'enjambe. Les deux ne se contredisent pas : ils portent sur des perimetres differents, et celui-ci est **selectionne sur les etiquettes** — il faut au moins un pathogene et un benin par gene. C'est une raison de plus de ne pas transporter ce verdict au perimetre entier.

### Tableau 9 — le bilan d'exclusion au niveau du variant, et sa cloture

| Etape | Variants |
|---|---:|
| perimetre analyse 06 | 61 936 |
| &nbsp;&nbsp;sur genes exclus | −3 596 |
| &nbsp;&nbsp;position hors sequence reconstruite | 0 |
| &nbsp;&nbsp;colonne vide (profondeur nulle) | 0 |
| &nbsp;&nbsp;profondeur de colonne < 20 | −180 |
| **Variants evalues a la profondeur 20** | **58 160** |

**La somme des etapes redonne exactement le nombre de variants evalues**, et ce n'est pas la prose qui l'affirme : `03_conservation_genome.py` compare les deux et **s'arrete** si l'egalite est fausse, a chacun des trois seuils de profondeur. Un bilan qui ne boucle pas signalerait qu'un variant quitte le perimetre par un chemin que le script ne compte pas.

Au total, 6,10 % des variants du perimetre de l'analyse 06 ne sont pas evalues ici. L'essentiel part avec les genes exclus, et non avec le filtre de profondeur.

| Motif d'exclusion du gene | Genes | Variants emportes |
|---|---:|---:|
| « sequence Ensembl != proteome » | 285 | 2 681 |
| « < 50 orthologues » | 169 | 902 |
| « aucun arbre proteique dans le dump » | 2 | 13 |

Le compte par gene et le compte par variant ne se deduisent pas l'un de l'autre : un motif qui ne frappe que deux genes peut emporter beaucoup de variants, ou presque aucun. C'est pourquoi les deux sont rendus.

| Seuil de profondeur | Variants ecartes par le seuil | Bilan boucle ? |
|---:|---:|---|
| 10 | 97 | **oui** |
| 20 | 180 | **oui** |
| 40 | 401 | **oui** |

Les deux autres rejets du script — position hors de la sequence reconstruite, colonne vide — sont **nuls sur ces donnees**. Ils sont comptes quand meme : la regle « exclu et compte, jamais impute » doit etre tenue par le code, pas constatee apres coup, et un compteur a zero est une mesure, pas une absence.

