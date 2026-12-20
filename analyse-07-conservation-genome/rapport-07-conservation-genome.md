# Analyse 07 — la conservation evolutive contre ESM-2, sur tout le perimetre

**Reponse courte : a cette echelle, ESM-2 et la conservation evolutive ne se departagent
pas.** L'ecart entre eux est trop petit pour etre declare, dans un sens comme dans l'autre.
Deux resultats se tranchent en revanche, et le second est le plus utile des deux :
**la position l'emporte largement sur la substitution**, mesure sur un comparateur
exterieur a ESM-2 ; et **ESM-2 bat le null d'identite de gene alors que la conservation ne
le bat pas**.

Ce que cette analyse ajoute a l'[analyse 05](../analyse-05-conservation-orthologues/) :
celle-ci posait les memes cinq questions sur 13 genes et 1 967 variants, et rendait un
verdict indetermine faute de resolution. Ici le perimetre est de 58 160 variants sur
6 417 genes, les intervalles sont bien plus serres — et **H1 reste indeterminee quand
meme**. Ce n'est donc plus un manque de puissance : les deux predicteurs sont reellement
proches.

Pre-enregistrement : [`QUESTION-07.md`](QUESTION-07.md), commite avant le premier
telechargement, et son amendement du 20 decembre commite avant la premiere comparaison.

---

## 1. Un changement de methode, declare comme tel

L'analyse 05 interrogeait l'API REST d'Ensembl gene par gene et alignait **par paires**,
chaque alignement ancre sur la proteine humaine. A 6 877 genes, cette voie couterait des
heures d'appels a une infrastructure publique de tiers. L'analyse 07 lit donc les **dumps
en masse** de la release 116 et prend les colonnes directement dans les **alignements
d'arbres entiers**.

Le pre-enregistrement dit sans detour que **ce n'est pas une acceleration de la methode
publiee, c'est une autre methode** : ni le meme placement de gaps, ni le meme contexte
d'alignement, et des arbres qui contiennent aussi des paralogues. Publier les deux sous le
meme nom aurait ete une faute.

Un detail de la section 2 du pre-enregistrement merite d'etre rappele, parce qu'il a decide
de 10 Gio de telechargement : le fichier d'homologies **humain seul** omet exactement une
espece, `mus_musculus`, rangee du cote souris par la regle de deduplication du depot. La
souris etant l'un des comparateurs les plus informatifs de la contrainte fonctionnelle
humaine, son omission systematique aurait biaise le score dans une direction imprevisible.
D'ou le fichier complet.

### Tableau 1 — provenance des dumps Compara, et leur validation

| Fichier | Taille annoncee | Taille obtenue | Somme de controle | Release |
|---|---:|---:|---|---:|
| `Compara.116.protein_default.homologies.tsv.gz` | 10,46 Gio | 10,46 Gio | **concorde** | 116 |
| `Compara.116.protein_default.aln.emf.gz` | 1,21 Gio | 1,21 Gio | **concorde** | 116 |

Les deux dumps sont telecharges vers un fichier temporaire, verifies sur la taille annoncee **et** sur la somme de controle publiee par Ensembl, puis renommes atomiquement. Un fichier sans sa marque de validation est retelecharge : un dump de plusieurs Gio interrompu ne doit jamais etre relu comme valide.

Le client s'annonce `bench-structures/1.0 (research benchmark; automated client)` — identifiant **generique**, sans nom ni adresse. La voie en masse n'emet aucune requete a l'API REST.

## 2. La voie en masse est validee avant d'etre utilisee

C'est le point de methode le plus important de cette analyse, et il etait ecrit avant la
mesure : la nouvelle voie ne remplace l'ancienne que si elle **reproduit ses chiffres
publies** sur le perimetre ou l'ancienne a ete validee. Le critere, la marge et la regle de
repli sont dans le pre-enregistrement ; aucun des trois n'a ete touche depuis.

### Tableau 2 — la voie en masse contre la methode publiee, sur le panel

| Score | AUROC publiee (analyse 05) | AUROC en masse | Ecart absolu | Dans la marge ? |
|---|---:|---:|---:|---|
| conservation, entropie de colonne | 0,9000 | 0,9011 | 0,0011 | **oui** |
| conservation, divergence de Jensen-Shannon de la colonne | 0,8972 | 0,8979 | 0,0007 | **oui** |
| conservation, frequence du residu mutant | 0,8149 | 0,8165 | 0,0016 | **oui** |

Critere pre-enregistre : les trois ecarts absolus <= marge pre-enregistree, marge 0,0180. Recalcul sur **exactement** les 1 967 memes variants et les 14 memes genes du panel, a la profondeur de colonne 10 de l'analyse 05.

**La voie en masse est jugee equivalente a la methode publiee au perimetre du panel**, et l'extension l'utilise. Les trois ecarts sont d'un ordre de grandeur sous la marge.

Le repli etait le defaut ecrit d'avance, non parce que la voie REST serait meilleure — rien ne le dit — mais parce qu'on ne remplace pas un instrument valide par un instrument non valide au milieu d'une extension de perimetre.

## 3. Le perimetre reellement couvert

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

Les genes exclus ne le sont pas au hasard, et le pre-enregistrement le declare comme une
limite : ceux dont la sequence Ensembl contredit le proteome sont enrichis en genes a
annotation instable. Rien ne garantit qu'ESM-2 et la conservation s'y comportent comme sur
les genes retenus.

## 4. Les six predicteurs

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

## 5. Les cinq comparaisons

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

### H1 — ESM-2 contre la conservation positionnelle : indetermine, et c'est un resultat

ESM-2 devance la divergence de Jensen-Shannon de la colonne, mais son intervalle de
confiance enjambe la bande d'equivalence : la regle pre-enregistree ne permet ni de
conclure a un avantage, ni a une equivalence.

**Ce que cela vaut est different de l'indetermination de l'analyse 05.** La, l'intervalle
etait large parce que 13 genes ne suffisaient pas. Ici l'intervalle est serre, et il tombe
quand meme a cheval sur la frontiere. Autrement dit : **l'ecart entre un modele de langage
proteique de 650 millions de parametres et un comptage de colonnes d'alignement est, sur
cette tache, du meme ordre que ce que la marge juge negligeable.** C'est la lecture la plus
honnete, et elle ne flatte pas ESM-2.

### H2 — l'entropie de position contre l'entropie de colonne

Meme situation a 650M, et c'est la seule comparaison ou la taille du modele change quelque
chose (section 7).

### H3 — la position l'emporte sur la substitution, et cette fois sans emboitement

C'est le verdict le plus net de l'analyse. La frequence du residu mutant dans la colonne —
le seul des trois scores de conservation qui sache *quelle* substitution est en jeu — est
nettement battue par la divergence de la colonne, qui n'en sait rien.

Ce resultat importe parce qu'il **corrobore la these centrale du rapport 01 sur un
dispositif que le rapport 01 n'avait pas**. Son H4, l'entropie de position contre le
log-odds, est une **ablation emboitee** : les deux quantites sortent de la meme
distribution masquee, et la section 8bis a montre que leur ecart n'est plus distinguable de
zero sous un bootstrap groupe par gene. Ici les deux comparateurs sont exterieurs a ESM-2 et
independants l'un de l'autre, et le verdict tient sur 58 160 variants.

### H4a et H4b — le null d'identite de gene separe les deux predicteurs

Voici le seul endroit ou ESM-2 et la conservation ne font pas jeu egal. Contre l'adversaire
qui ne connait que la prevalence du gene — celui que l'analyse 06 a du redefinir deux fois
pour en retirer une fuite d'etiquette — **ESM-2 apporte quelque chose, la conservation
non** : son intervalle contient zero.

Cette asymetrie est le resultat le plus exploitable de l'analyse, et il faut la lire pour ce
qu'elle est. Elle ne dit pas qu'ESM-2 « comprend » mieux la contrainte fonctionnelle. Elle
dit que, une fois retire ce que la seule identite du gene permet de deviner, il reste du
signal dans ESM-2 et pas assez dans ce score de conservation pour etre declare.

## 6. Sensibilite au seuil de profondeur de colonne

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

Aucun ecart ne change de signe ni d'ordre de grandeur entre les trois profondeurs. Le choix
de 20, repris de l'analyse 05 et non rechoisi ici, ne porte donc aucun des verdicts.

## 7. L'effet de la taille du modele, et le piege evite

Le 3B est pre-enregistre comme **simple controle** : il ne remplace pas le 650M et ne sert
qu'a verifier qu'un verdict ne depend pas de la taille. Le tableau d'accord brut montrait
H2 « indetermine » a 650M et « le second apporte » a 3B.

**Telle quelle, cette ligne aurait reproduit exactement l'erreur que l'analyse 06 a du
retirer** : deux estimations ponctuelles de part et d'autre d'une frontiere, presentees
comme une inversion, sans qu'on sache si la difference entre les deux est reelle. Le
calcul manquait, il a donc ete fait avant d'ecrire ce rapport, et non apres.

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

Trois lectures, dans l'ordre d'importance :

1. **Pour H2, la difference entre tailles est reellement etablie** : son intervalle exclut
   zero. Ce n'est donc pas un artefact de franchissement, contrairement a H3 de l'analyse
   06. Le 3B separe mieux l'entropie de position de l'entropie de colonne que le 650M.
2. **Mais le verdict de H2 n'est etabli qu'a 3B**, et le modele primaire est le 650M, ou
   l'intervalle enjambe la bande. Le verdict rendu reste donc « indetermine », et le
   desaccord est rapporte sans qu'on choisisse apres coup la taille qui arrange.
3. **Pour H1 et H4a, la taille ne change rien** d'etabli, et H1 reste indeterminee aux
   deux tailles.

## 8. Ce que cette analyse etablit

1. **La position l'emporte sur la substitution**, sur un dispositif entierement exterieur a
   ESM-2 et non emboite, a l'echelle de 58 160 variants.
2. **ESM-2 conserve un signal au-dela de l'identite du gene ; ce score de conservation,
   non.**
3. **La voie en masse reproduit la methode publiee** au perimetre ou celle-ci a ete
   validee, avec des ecarts d'un ordre de grandeur sous la marge.
4. **ESM-2 et la conservation positionnelle ne se departagent pas**, et a cette taille
   d'echantillon ce n'est plus imputable a un manque de puissance.

## 9. Ce qu'elle n'etablit pas

1. **Elle ne dit pas lequel mesure « mieux » la contrainte fonctionnelle.** Elle compare
   deux predicteurs sur une tache de classement de variants ClinVar, rien de plus.
2. **Elle ne departage pas les deux voies d'alignement.** Leur equivalence est constatee au
   perimetre du panel ; savoir laquelle mesure le mieux la contrainte est une autre
   question, qui merite son propre pre-enregistrement.
3. **Les genes exclus ne manquent pas au hasard**, et l'equivalence constatee sur un panel
   de genes longs, bien annotes et tres etudies ne se transporte pas automatiquement.
4. **Le score de conservation herite des erreurs** d'annotation et d'assemblage des genomes
   qui composent les arbres Compara.
5. **Aucune correction pour multiplicite**, comme en analyse 06 et pour la meme raison :
   elle n'etait pas pre-enregistree, et l'ajouter maintenant serait un choix post hoc. Dix
   comparaisons sont rendues a deux tailles.
6. **Aucune conclusion clinique.**

## 10. Reproduction

Tous les chiffres de ce rapport sortent de `results/*.json` et sont controles par
`07_verifie_rapport07.py`. **Ce controle verifie qu'un nombre du rapport se retrouve dans
les resultats, jamais qu'il designe la bonne grandeur** ; son controle negatif mesure la
part des coquilles d'un chiffre qu'il rejette.

```powershell
python -I scripts/01_telecharge_dumps.py      # dumps Compara, somme de controle, atomique
python -I scripts/02_valide_panel.py          # validation de la voie sur le panel
python -I scripts/03_conservation_genome.py   # scores de conservation, tout le perimetre
python -I scripts/04_evaluate07.py            # les cinq comparaisons, bootstrap par gene
python -I scripts/05_ic_tailles07.py          # IC sur la difference entre tailles
python -I scripts/06_tables07.py              # tableaux de ce rapport
python -I scripts/07_verifie_rapport07.py     # controle des chiffres
```
