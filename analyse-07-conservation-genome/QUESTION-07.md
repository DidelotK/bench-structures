# Analyse 07 — etendre la conservation par orthologues a tout le perimetre ClinVar

**Pre-enregistrement. Ecrit et commite AVANT le premier telechargement et avant le
premier calcul.** Il ne contient aucun resultat de l'analyse 07.

Date : 20 decembre 2026.

## 1. Pourquoi cette extension

L'analyse 05 a compare ESM-2 a trois scores de conservation entierement exterieurs au
modele, sur les 13 genes evaluables du panel (1967 variants).
L'analyse 06 porte le perimetre a 61936 variants sur 6877 genes.
Le comparateur de conservation n'existe aujourd'hui qu'au perimetre du panel : sans
extension, l'analyse 06 compare ESM-2 a un null d'identite de gene, mais pas a la
conservation evolutive, qui est le comparateur le plus exigeant dont nous disposons.

Cette extension ne repare rien. Elle elargit un comparateur deja valide a un perimetre
deja constitue.

## 2. Ce que j'ai sonde AVANT d'ecrire ce pre-enregistrement, et que je declare

Ces mesures sont anterieures au present document et doivent etre connues pour le lire.

- Ensembl distribue en masse, pour la **release 116**, celle exactement utilisee par
  l'analyse 05 : les homologies en TSV (10,7 Gio) et les alignements multiples
  des arbres proteiques (`Compara.116.protein_default.aln.emf.gz`, 1,2 Gio).
- J'ai telecharge le TSV **humain seul** (104 Mio, 21 s) et compare les ensembles
  d'orthologues des 14 genes du panel a mes comptes publies dans `provenance05.json` :
  exactement **un orthologue de moins pour 12 genes sur 14**, et exactement egal pour
  PTEN et VHL.
- J'ai identifie l'espece manquante en diffant les ensembles pour APC contre mon cache
  REST : **`mus_musculus`, et elle seule**. C'est la regle documentee du depot — pour
  supprimer la redondance, chaque fichier par genome ne contient qu'un sous-ensemble
  arbitraire des homologies, et la paire humain-souris est rangee du cote souris.
- **Consequence retenue, et elle est biologique** : la souris est l'un des comparateurs
  les plus informatifs pour la contrainte fonctionnelle humaine. Son omission
  systematique sur 6877 genes biaiserait le score dans une direction que je
  ne sais pas predire. L'analyse 07 prend donc le **fichier complet**, pas le fichier
  humain, et les 10,7 Gio sont justifies par cela et non par un souci de
  completude comptable.
- Le TSV ne contient **aucune sequence alignee** : seulement des identifiants, des
  pourcentages d'identite, le type d'homologie, GOC et couverture WGA.

## 3. Le changement de methode, declare comme tel

**La voie en masse n'est pas une acceleration de la methode publiee. C'est une autre
methode.**

| | Analyse 05, publiee | Analyse 07, proposee |
|---|---|---|
| Source | REST `/homology/symbol/human/<gene>` | dumps FTP release 116 |
| Objet d'alignement | alignements **par paires**, chacun ancre sur la proteine humaine | **MSA d'arbre entier** |
| Membres | orthologues rendus par REST | membres de l'arbre, **paralogues inclus**, filtres aux orthologues par le TSV |
| Colonnes | projetees sur les positions humaines depuis chaque paire | lues directement dans le MSA |

Les colonnes n'auront ni le meme placement de gaps ni le meme contexte d'alignement. Les
scores differeront d'un montant que je ne connais pas en ecrivant ces lignes. Publier les
deux sous le meme nom serait une faute.

## 4. La validation sur le panel — critere d'echec ecrit avant de mesurer

Avant toute extension, les **13 genes evaluables du panel** sont recalcules
depuis le MSA en masse, sur exactement les 1967 memes variants
(1196 pathogenes, 771 benins), et les trois AUROC de
conservation sont comparees aux valeurs publiees :

| score | valeur publiee (analyse 05, profondeur >= 10) |
|---|---:|
| `cons_entropie` | 0.9000011929 |
| `cons_jsd` | 0.8972103293 |
| `cons_freq_mutant` | 0.8148698212 |

**Marge** : 0.0179619538 — celle deja pre-enregistree en analyse 05, derivee du nombre de
benins a relire pour capturer 90 % des pathogenes. Elle n'est pas rechoisie ici.

**Regle de decision, fixee maintenant :**

- Si les **trois** ecarts absolus sont **inferieurs ou egaux a la marge**, la voie en
  masse est jugee equivalente a la methode publiee au perimetre du panel, et l'extension
  l'utilise. L'ecart mesure est publie comme preuve de recoupement.
- Si **un seul** ecart depasse la marge, la voie en masse **n'est pas** equivalente, et
  l'extension repart sur la voie REST, en disant pourquoi et en publiant les trois
  ecarts.

**Pourquoi le repli est le bon defaut** : non parce que la methode REST serait meilleure
— je n'en sais rien — mais parce qu'elle est celle qui est deja publiee et validee, et
qu'on ne remplace pas un instrument valide par un instrument non valide au milieu d'une
extension de perimetre.

L'orientation est verifiee avant toute comparaison : les trois scores de conservation
sont orientes « eleve = contraint = pathogene », comme en analyse 05.

## 5. Une attente mecaniste, declaree pour rendre une divergence interpretable

Si les deux voies divergent, une cause est plausible : les **paralogues presents dans le
MSA d'arbre diluent le signal orthologue**. Une position conservee entre orthologues mais
divergente entre paralogues y paraitrait moins contrainte, ce qui abaisserait le score de
conservation sur les positions les plus informatives.

**Cette attente est declaree ici pour qu'une divergence soit interpretable, et pour
aucun autre usage.** Elle ne sert pas a preferer l'une des deux voies. Je ne sais pas
laquelle mesure le mieux la contrainte fonctionnelle, et un raisonnement plausible sur
les paralogues ne le tranche pas. C'est la marge qui decide, et en cas d'echec on revient
a la methode publiee. Departager les deux instruments est une question distincte, qui
merite son propre pre-enregistrement, et ce n'est pas celle-ci.

## 6. Perimetre

- Genes : les 6877 genes du jeu de l'analyse 06, apres l'exclusion
  d'isoforme douteuse du 2e amendement.
- Variants : les 61936 variants ClinVar >= 2 etoiles, classes P ou B.
- Un gene sans arbre proteique dans le dump, ou sans orthologue apres filtrage, est
  **exclu et compte**, jamais impute.
- Aucune selection d'especes, comme en analyse 05 : tous les orthologues retenus.

## 7. Ce que cette analyse ne peut pas etablir

- Elle ne dit pas si la conservation ou ESM-2 mesure « mieux » la contrainte
  fonctionnelle. Elle compare deux predicteurs sur une tache de classement.
- Elle n'etablit aucune conclusion clinique sur un variant particulier.
- Un score de conservation derive d'arbres Compara herite des erreurs d'annotation et
  d'assemblage des 190 et quelques genomes qui les composent.
- L'equivalence des deux voies au perimetre du panel, si elle est constatee, ne garantit
  pas l'equivalence sur les 6877 genes : le panel est enrichi en genes longs,
  bien annotes et tres etudies.

## 8. Garde-fous

- **Infrastructure publique de tiers.** La voie en masse n'emet aucune requete REST. Si
  le repli REST devient necessaire, alors avant le premier appel : respect de la limite
  de debit annoncee par Ensembl, backoff exponentiel sur 429 et 5xx, cache disque pour
  qu'une reprise ne redemande jamais ce qui est deja obtenu, et identifiant de client
  **generique**. Aucune donnee personnelle n'y figure — ni nom, ni adresse — et il n'y en
  aura pas, meme si l'API en reclame une pour les clients automatises.
- **Atomicite du telechargement.** Un dump de plusieurs Gio interrompu doit etre detecte
  comme incomplet, jamais relu comme valide : telechargement vers un fichier temporaire,
  verification de la taille annoncee par le serveur **et** de la somme de controle
  publiee par Ensembl, puis renommage atomique. Un fichier sans sa marque de validation
  est retelecharge.
- Chiffres issus de scripts rejouables, jamais ecrits a la main — y compris les valeurs
  de reference du present document, tirees de `comparaison05.json`.
- Rien publie en ligne, aucun compte cree.
- Tout garde-fou doit **echouer quand il ne peut pas verifier**, jamais passer. Un `if`
  qui saute une comparaison est une erreur, pas un succes.

## 9. Provenance a enregistrer

Pour chaque fichier telecharge : URL, taille annoncee, taille obtenue, somme de controle
publiee, somme de controle calculee, horodatage UTC, et la release. Pour chaque gene :
identifiant de l'arbre, nombre de membres, nombre retenus apres filtrage aux orthologues,
nombre d'especes, et nombre de colonnes.

---

## 10. Amendement du 20 decembre (nuit) — les hypotheses de l'extension

**Ecrit et commite avant la premiere comparaison du perimetre etendu.** Les scores de
conservation existent deja sur disque (`conservation_genome.json.gz`, 58 243 variants sur
6 418 genes), et les scores ESM-2 aussi, mais **aucune AUROC ni aucune comparaison n'a
ete calculee sur ce perimetre**. C'est ce que ce paragraphe fixe avant de le faire.

### Pourquoi cet amendement est necessaire

Les sections 1 a 9 pre-enregistrent la **validation de la voie** — comment decider si le
MSA en masse remplace les alignements par paires. Elles ne disent rien de ce qu'on teste
une fois la voie validee. Sans ce paragraphe, je choisirais quelles comparaisons
rapporter apres les avoir vues, ce qui viderait de son sens tout le reste du document.

### Les comparaisons, identiques a celles de l'analyse 05

Aucune hypothese nouvelle. Exactement les cinq comparaisons deja pre-enregistrees en
analyse 05, transportees au perimetre etendu :

| | comparaison | premier | second |
|---|---|---|---|
| H1 | ESM-2 log-odds contre conservation positionnelle | `score_esm` | `cons_jsd` |
| H2 | entropie de position ESM-2 contre entropie de colonne | `score_pos_entropy` | `cons_entropie` |
| H3 | substitution contre position, comparateur NON emboite | `cons_freq_mutant` | `cons_jsd` |
| H4a | ESM-2 contre null d'identite de gene | `score_esm` | `score_gene_null` |
| H4b | conservation contre null d'identite de gene | `cons_jsd` | `score_gene_null` |

### Parametres, tous repris sans rechoix

- **Marge d'equivalence** : 0,01796195383978494, celle de l'analyse 05. Non rechoisie.
- **Seuil de profondeur primaire** : 20, celui de l'analyse 05. Les seuils 10 et 40 sont
  rapportes en sensibilite.
- **Intervalle** : bootstrap de grappe **par gene**, 10 000 tirages, graine 0. La grappe
  est le gene, pas le variant : deux variants du meme gene ne sont pas independants.
- **Null d'identite de gene** : la variante retenue au 1er amendement de l'analyse 06,
  laisser-un-dehors lisse a alpha = 5 sur les genes a deux classes, et **elle seule** pour
  le verdict. Les autres variantes sont rapportees mais ne decident rien.
- **Orientation** : tous les scores orientes « eleve = pathogene », verifiee avant
  comparaison.

### Regle de decision, fixee maintenant

Pour chaque comparaison, l'ecart est `AUROC(premier) - AUROC(second)` :

- **atteinte** si l'IC a 95 % exclut entierement l'intervalle [-marge, +marge] par le haut ;
- **rejetee** s'il l'exclut par le bas ;
- **indeterminee** sinon.

Une comparaison dont l'IC repose sur moins de 90 % de tirages finis est declaree **non
evaluable**, pas indeterminee.

### Effet de la taille du modele

Deja pre-enregistre en section « Modele primaire » de `QUESTION-06.md` : le 3B sert
**uniquement** a verifier que les verdicts ne dependent pas de la taille. Il ne remplace
pas le 650M comme modele primaire, et un desaccord entre les deux est rapporte comme tel
sans qu'on choisisse apres coup celui qui arrange.

### Ce que l'extension ne peut toujours pas etablir

En plus de la section 7 : les 456 genes exclus et les 3 596 variants qu'ils portent
(5,81 %) ne sont pas manquants au hasard. Les 285 exclus pour sequence Ensembl
discordante sont enrichis en genes a annotation instable, et rien ne garantit qu'ESM-2 et
la conservation s'y comportent comme sur les 6 421 retenus.

---

## 11. Amendement du 21 decembre — l'accord des deux voies la ou la voie en masse est la plus faible

**Ecrit et commite AVANT le premier appel REST de cette mesure, et avant tout calcul
d'accord sur un gene hors du panel.** Il ne contient aucun resultat de cette mesure.

### Pourquoi cet amendement est necessaire

L'accord des deux voies a ete mesure variant par variant sur le panel (commit `1c60ae5`),
et le resultat oblige a cette suite : **sur 12 des 13 genes evaluables du panel, les deux
voies rendent exactement le meme score a partir de la meme colonne**. La validation de la
section 4 compare donc deux instruments la ou ils effectuent le meme calcul, et elle ne
pouvait pas les departager. Toute la divergence du panel tient a un seul gene.

Le panel echantillonne par ailleurs tres mal le domaine d'application : ses genes ont de
138 a 255 orthologues retenus, quand le perimetre etendu descend au plancher de 50. La
question laissee ouverte par la section 7 et par le tableau 3 du rapport est donc precise,
et elle est mesurable : **les deux voies produisent-elles encore la meme colonne sur les
genes les moins bien echantillonnes du perimetre ?** C'est la que la voie en masse a le
plus de raisons de s'ecarter — un arbre a peu de membres, un filtrage aux orthologues qui
en retire une part, et un MSA d'arbre dont le contexte depend des membres presents.

### Ce que j'ai sonde AVANT d'ecrire cet amendement, et que je declare

Comme en section 2, ces mesures sont anterieures au present paragraphe et doivent etre
connues pour le lire. **Aucune d'elles ne porte sur un accord entre voies** : ce sont des
effectifs, qui servent a dimensionner la depense.

- Distribution du nombre d'orthologues retenus sur les 6 421 genes scores : minimum 50
  (le plancher lui-meme), 1er centile 66, mediane 202, maximum 1 290.
- Effectifs des bandes candidates, en genes portant au moins un variant evalue a la
  profondeur 20 : 22 genes et 80 variants a 55 orthologues ou moins, 99 genes et
  365 variants a 70 ou moins, 476 genes et 2 394 variants a 100 ou moins.
- Les 60 genes les plus bas portant au moins un variant couvrent 50 a 66 orthologues et
  211 variants ; les 60 les plus hauts couvrent 405 a 1 290 et 212 variants ; les deux
  ensembles sont disjoints.
- L'analyse 05 a interroge REST a la **release 116**, celle des dumps
  (`provenance05.json`), et une requete par gene y a coute environ 2,4 s.

### La selection des genes, fixee maintenant

Deux groupes, pris dans les 6 421 genes scores par la voie en masse :

| groupe | regle |
|---|---|
| **plancher** | les **60** genes au plus petit `n_orthologues_retenus` portant au moins un variant evalue a la profondeur 20 ; egalites departagees par le symbole du gene, ordre croissant |
| **contraste** | les **60** genes au plus grand `n_orthologues_retenus`, meme condition et meme depart d'egalites |

**Aucun seuil n'est choisi ici** : la regle est un rang, pas une bande, pour qu'aucune
frontiere ne puisse etre deplacee apres avoir vu un resultat. Le nombre 60 est une
**decision de depense**, pas une decision statistique : 120 requetes a une infrastructure
publique de tiers, contre 14 pour l'analyse 05 entiere, et environ 200 variants par
groupe. Il n'est pas choisi pour atteindre une puissance, et aucune puissance n'est
annoncee.

**Le groupe de contraste existe pour rendre le premier lisible.** Un taux d'accord au
plancher ne veut rien dire sans reference, et le panel n'en est pas une bonne : il differe
du perimetre sur bien d'autres axes que la profondeur d'echantillonnage.

### Ce qui est mesure

**Mesure primaire, et elle ne regarde aucune etiquette** : la part des variants dont les
trois scores de conservation sont **rigoureusement identiques** entre les deux voies, le
nombre de genes dont aucun variant ne diverge, et l'accord des **profondeurs de colonne**,
qui tranche entre « meme colonne » et « colonne differente ». Cette mesure ne peut pas
etre influencee par le resultat qu'on cherche : elle ignore P et B.

**Mesures secondaires** : Spearman et Kendall tau-b, le deplacement de rang, et le
recouvrement des erreurs au point de fonctionnement pre-enregistre de l'analyse 05
(capturer 90 % des pathogenes). Ce dernier est declare **non evaluable** pour un groupe
comptant moins de 20 pathogenes ou moins de 20 benins, et il reste grossier au-dela : avec
une vingtaine de pathogenes, le seuil a 90 % de sensibilite est fixe par un seul variant.
C'est dit ici pour qu'on ne le lise pas comme le resultat principal.

### Regles d'exclusion, et elles sont comptees

Un gene selectionne est **exclu et compte, jamais impute**, si REST ne rend aucune
homologie, s'il en rend moins que le plancher de 50 — le meme que la voie en masse —, ou
si la sequence humaine qu'il rend differe de celle du proteome qui a servi au scoring
ESM-2. Un bilan au niveau variant accompagne celui au niveau gene, comme en section 3.

### Un garde-fou qui decide de la validite de toute la mesure

Les dumps sont de la release 116 et l'analyse 05 a interroge REST a la release 116. **Si
REST annonce aujourd'hui une autre release, la mesure est abandonnee et le script
s'arrete** : un ecart entre les deux voies ne serait plus attribuable a la methode, la
release en serait une cause concurrente, et aucun des deux effets ne serait separable de
l'autre. Ce n'est pas une precaution de forme — c'est la condition sans laquelle la mesure
ne veut rien dire.

### Aucune regle de decision

Aucun seuil d'accord n'est fixe, ni ici ni ailleurs, et il n'y en avait pas davantage pour
la mesure sur le panel. **Les chiffres seront descriptifs et publies comme tels.** Rien
dans cette mesure ne peut changer un verdict de l'analyse 07 : ils reposent sur la seule
voie en masse, et aucun ne suppose un accord entre voies. Ce qui peut changer est ce qu'on
a le droit de dire de la **portee** de la validation du panel.

### Ce que cette mesure ne pourra pas etablir

- **Laquelle des deux voies a raison.** Aucune des deux n'est une verite de terrain. Un
  desaccord dira qu'au moins l'une se trompe, jamais laquelle.
- **Une generalisation aux genes sans variant evalue.** La selection exige au moins un
  variant a la profondeur 20 ; les genes du plancher qui n'en portent aucun sont hors
  mesure, et ils sont la majorite.
- **Un effet de la profondeur d'echantillonnage, au sens causal.** Les genes a peu
  d'orthologues different des autres par bien plus que ce nombre : ils sont plus souvent
  recents, mal annotes, ou specifiques d'une lignee. Un desaccord plus frequent au
  plancher ne dira pas que c'est le nombre d'orthologues qui le produit.
- **Quoi que ce soit avec un intervalle.** Aucun bootstrap n'est prevu, et les parts
  mesurees porteront sur quelques centaines de variants groupes en 60 genes.

### Garde-fous d'acces

Premier recours a l'API REST de ce depot depuis l'analyse 05, donc la section 8
s'applique : identifiant de client **generique**, sans nom ni adresse, et il n'y en aura
pas meme si l'API en reclame une ; respect de la limite de debit annoncee par Ensembl, y
compris l'en-tete `Retry-After` quand elle est presente ; backoff exponentiel sur 429 et
5xx ; cache disque par gene, pour qu'une reprise ne redemande jamais ce qui est deja
obtenu. Rien publie en ligne, aucun compte cree.

## 12. Amendement du 21 decembre (soir) — a partir de combien d'orthologues les deux voies se rejoignent

La section 11 a mesure l'accord des deux voies a deux endroits et a trouve un ecart net :
57,9 % des variants au score identique au plancher contre 94,8 % loin de lui. Elle a aussi
enonce ce qu'elle ne pouvait pas dire, et c'est de cela que vient cet amendement : **rien
n'est mesure entre 66 orthologues retenus — le plafond du groupe plancher — et 138, le
minimum du panel.** C'est la que vivent l'essentiel des 6 421 genes du perimetre, et c'est
ce trou qui empeche aujourd'hui de dire quelle part du perimetre est concernee.

### Ce que cet amendement declare, et pourquoi c'est une regle et non une courbe

« A partir de combien d'orthologues les deux voies sont-elles interchangeables » n'est
**pas** une question descriptive. C'est une regle de decision avec des branches, appliquee
a chaque valeur d'une grille. Publier une courbe d'accord puis y lire un seuil apres coup
serait exactement le defaut que ce pre-enregistrement existe pour empecher. Deux choses
sont donc declarees ici, et separees :

1. **Une regle d'equivalence par bande**, qui est la mesure primaire et qui porte seule la
   reponse a la question.
2. **Une courbe descriptive** — part de variants au score identique, concordance des
   profondeurs, Spearman — qui accompagne la regle. **Il est interdit d'y lire un seuil.**
   Elle sert a voir la forme du phenomene, pas a trancher.

### La grille de bandes, fixee d'avance

Six bandes de nombre d'orthologues retenus par la voie en masse, contigues, couvrant tout
le perimetre et en particulier le trou de la section 11 :

| bande | orthologues retenus | genes eligibles | genes tires | variants attendus |
|---|---:|---:|---:|---:|
| B1 | 50 a 74 | 129 | 60 | 226 |
| B2 | 75 a 99 | 330 | 60 | 277 |
| B3 | 100 a 137 | 597 | 60 | 415 |
| B4 | 138 a 199 | 1 887 | 60 | 426 |
| B5 | 200 a 299 | 3 327 | 60 | 416 |
| B6 | 300 et plus | 147 | 60 | 435 |

Ces effectifs ont ete comptes avant d'ecrire cet amendement, sur
`construction_stats_par_gene07.csv` et le fichier de conservation a la profondeur 20, et
ils sont declares ici comme tels. B3 et B4 encadrent le trou ; la frontiere a 138 est le
minimum d'orthologues du panel, et celle a 74 ne doit rien a un resultat vu.

**Selection dans une bande** : parmi les genes de la bande portant au moins un variant
evalue a la profondeur 20, 60 genes tires **sans remise, graine 0**, apres tri par symbole.
Un tirage et non un rang, parce qu'ici la bande est deja le critere : prendre les extremes
d'une bande rajouterait un biais que la bande sert a exclure. Les 60 sont une decision de
depense — environ 307 appels REST nouveaux, les autres genes etant deja en cache — et non
un calcul de puissance.

### La regle, et la marge qui n'est pas rechoisie

Pour chaque bande : difference d'AUROC de `cons_jsd` entre la voie REST et la voie en
masse sur les variants apparies de la bande, intervalle par **bootstrap de grappe par
gene** (10 000 tirages, graine 0), compare a la marge d'equivalence **deja
pre-enregistree** de l'analyse 05 — 0,017962, lue a la meme source que
`04_evaluate07.py`. Elle n'est pas rechoisie, et aucune marge nouvelle n'est introduite.

- intervalle entierement dans [−marge, +marge] -> **les deux voies sont equivalentes dans
  cette bande** ;
- intervalle entierement hors de [−marge, +marge] -> **difference etablie** ;
- sinon -> **indetermine**.

La reponse a la question sera la plus petite bande dont le verdict est « equivalentes ».

**Multiplicite.** Six bandes sont testees et la reponse retenue est la plus petite qui
passe : c'est une selection sur les donnees, et la taire rendrait l'intervalle trop
optimiste. Les intervalles qui decident sont donc corriges par **Bonferroni sur six
bandes** — z = 2,6383 au lieu de 1,9600, soit un intervalle elargi de 35 %. Les
intervalles non corriges seront publies a cote, et ce sont bien les corriges qui
tranchent. La correction durcit la branche d'equivalence, c'est-a-dire precisement celle
qui porte la reponse attendue : c'est voulu.

### Le banc d'essai est passe AVANT cet amendement

La regle ci-dessus a ete simulee par `13_banc_seuils07.py` — machinerie recopiee du banc
de l'analyse 04 de l'autre depot — et son resultat est commite en 618cd8e, **avant** le
present amendement. Les trois branches sont vivantes. Le balayage dit plus que la
frequence agregee, et il est declare ici parce qu'il borne ce que la regle pourra rendre :

- la branche **equivalence est morte** sous 0,80 de variants au score identique, et ne
  devient franche qu'a partir de 0,90 ;
- la branche **difference etablie reste faible partout** (2 a 6 %) : a cette taille
  d'echantillon, une difference d'AUROC est trop peu sensible pour etre etablie meme quand
  les scores par variant divergent grossierement.

**Consequence declaree d'avance, et elle est contraignante : un verdict « indetermine » sur
une bande basse ne doit JAMAIS se lire comme une equivalence.** La regle est asymetrique
par construction — elle peut etablir que les voies se rejoignent, elle ne peut presque
jamais etablir qu'elles different. C'est pour cela que la mesure descriptive de la
section 11, qui montre le desaccord au plancher sans intervalle, n'est pas remplacee par
celle-ci mais gardee a cote.

### Ce que cette mesure n'etablira pas

- **Laquelle des deux voies a raison.** Aucune n'est une verite de terrain. Une equivalence
  d'AUROC dit que les deux classent aussi bien, pas qu'elles classent juste.
- **Que le nombre d'orthologues est la cause.** Les genes a peu d'orthologues different des
  autres par bien plus que ce nombre. Une bande ou l'equivalence est etablie et une bande
  ou elle ne l'est pas different par tout ce qui accompagne la profondeur
  d'echantillonnage.
- **Une convergence valable pour tout le perimetre.** 60 genes tires dans une bande qui en
  compte jusqu'a 3 327 ne se transportent pas mecaniquement a la bande entiere, et encore
  moins aux genes sans variant evalue, qui ne sont pas tirables.
- **Un seuil fin.** La reponse sera une bande, large de 25 a 100 orthologues, pas un
  nombre. Dire « a partir de 138 » quand la bande est 138–199 serait lire la frontiere
  comme un resultat.
- **Quoi que ce soit sur les deux autres scores.** La regle porte sur `cons_jsd` seul,
  declare ici ; `cons_entropie` et `cons_freq_mutant` resteront descriptifs.

### Garde-fous d'acces

Identiques a ceux de la section 11, qui s'appliquent sans changement : identifiant de
client generique, respect de `Retry-After`, backoff exponentiel sur 429 et 5xx, cache
disque par gene, et abandon de la mesure si la release annoncee par REST n'est pas la 116,
celle des dumps et celle de l'analyse 05. Rien publie, aucun compte.

## 13. Amendement du 21 decembre (nuit) — recensement des bandes intermediaires, et renoncement a la regle d'equivalence pour elles

La section 12 a laisse une question ouverte et une tentation. La question : quelle part du
perimetre est reellement touchee par le desaccord des deux voies. La tentation : refaire la
mesure avec plus de genes par bande en esperant que la regle d'equivalence finisse par
trancher. **La tentation est ecartee ici, et par une mesure, pas par un avis.**

### Pourquoi la regle d'equivalence n'est PAS reconduite

Avant d'ecrire cet amendement, deux choses ont ete faites et sont declarees :

1. **La loi d'echelle de la precision a ete sondee** sur les bandes B2 a B4, en moyennant
   l'ecart-type de grappe sur 19 a 20 sous-echantillons de genes par taille. Si la
   precision s'achetait en ajoutant des genes, le produit `se x racine(K)` serait constant.
   Il **monte** dans les trois bandes : de 0,047 a 0,090 sur B4, de 0,073 a 0,154 sur B3.
   La dispersion est dominee par l'heterogeneite **entre genes** — la plupart n'apportent
   exactement rien, leurs deux scores etant identiques, et quelques-uns apportent tout —
   et non par leur nombre. Seule la dispersion a ete regardee, jamais un delta ni une
   borne.
2. **La regle a ete repassee au banc** sous cette dispersion reellement sondee, avec une
   loi de delta genereuse envers l'equivalence. Les deux branches decisives sont mortes.
   L'equivalence n'est vivante que sous un ecart-type de 0,0068, et la bande la mieux
   mesuree des trois est deja a 0,01147, soit 1,53 fois ce plafond.

**Conclusion, ecrite avant la mesure : elargir l'echantillon ne rendra pas cette regle
decisive, a aucune taille accessible.** Ce n'est donc pas un manque de donnees, c'est une
propriete structurelle de la statistique choisie face a des grappes heterogenes. La regle
est abandonnee comme mesure primaire pour les bandes intermediaires. Elle reste **calculee
et publiee** pour continuite avec la section 12, accompagnee de son drapeau
d'atteignabilite et du verdict du banc — et **son indetermination ne vaut pas accord**, ici
moins que jamais.

### Ce qui est mesure a la place : un recensement

| bande | orthologues retenus | genes eligibles | genes pris | recensement complet ? |
|---|---:|---:|---:|---|
| B2 | 75 a 99 | 330 | **330** | **oui, toute la bande** |
| B3 | 100 a 137 | 597 | **597** | **oui, toute la bande** |
| B4 | 138 a 199 | 1 887 | 600 | non, tirage graine 0 |

Est eligible un gene de la bande portant au moins un variant evalue a la profondeur 20.
Pour B2 et B3, **tous** les genes eligibles sont pris : les quantites descriptives
cessent d'etre des estimations sur 60 genes pour devenir le compte complet de la bande.
C'est cela qui repond, pour ces deux bandes, a « quelle part du perimetre est touchee ».
Pour B4, 600 genes sur 1 887 : un tirage, declare comme tel, parce qu'un recensement y
coute trois fois plus pour une bande ou la section 12 montrait deja le desaccord le plus
faible.

### Les deux mesures declarees, toutes deux descriptives

1. **Le recensement du desaccord**, bande par bande : part de variants au score
   rigoureusement identique, part a profondeur de colonne identique, part de genes sans
   aucune divergence, Spearman, ecart maximal. Sans intervalle et sans regle de decision —
   pour B2 et B3 ce sont des comptes exhaustifs, pas des estimations.
2. **La loi d'echelle de la precision**, mesuree et non supposee : l'ecart-type de grappe
   a plusieurs tailles de sous-echantillon emboitees, avec replicats, jusqu'a la taille
   complete de la bande. La sonde preliminaire ne depassait pas 59 genes ; cette mesure-ci
   ira jusqu'a plusieurs centaines et dira si `se x racine(K)` se stabilise enfin ou
   continue de monter. **Aucun seuil n'est pre-enregistre et aucun verdict n'en depend** :
   c'est une description, et elle est declaree telle pour qu'on ne puisse pas y lire une
   regle apres coup.

### Ce que ce recensement n'etablira pas

- **Rien de causal.** Les genes a peu d'orthologues different des autres par bien plus que
  ce nombre. Une bande qui diverge davantage ne dira pas que c'est la profondeur
  d'echantillonnage qui le produit.
- **Laquelle des deux voies a raison.** Aucune n'est une verite de terrain.
- **Rien sur les genes sans variant evalue**, qui ne sont pas eligibles et forment une part
  du perimetre que cette mesure ne touche pas.
- **Rien sur toute la bande B4**, qui reste un tirage et non un recensement.
- **Rien sur `cons_entropie` ni `cons_freq_mutant`** au-dela du descriptif, la regle
  abandonnee portant de toute facon sur `cons_jsd` seul.
- **Aucune extrapolation aux bandes non recensees** : B1, B5 et B6 gardent les chiffres de
  la section 12, sur 60 genes tires.

### Garde-fous d'acces

Ceux des sections 11 et 12, sans changement : identifiant de client generique, respect de
`Retry-After`, backoff exponentiel sur 429 et 5xx, cache disque par gene, abandon de la
mesure si la release annoncee par REST n'est pas la 116. Le volume est le point nouveau —
environ 1 350 appels nouveaux, les autres genes etant deja en cache — donc la pause entre
appels est conservee et la reprise sur cache doit etre verifiee avant de lancer.

## 14. Amendement du 21 decembre (tard) — la section 13 s'est trompee sur la loi d'echelle, et la mesure le dit

Cette section ne pre-enregistre rien. Elle **consigne une erreur** de la section 13, parce
que le journal d'amendements est additif : la section 13 n'est pas reecrite, elle est
corrigee ici, a sa date.

**Ce que la section 13 affirmait.** Que la precision ne s'achete presque pas en ajoutant
des genes, le produit `se x racine(K)` montant avec K au lieu d'etre constant, et que la
dispersion est donc dominee par l'heterogeneite entre genes. C'est sur cette affirmation,
et sur le refus du banc qui en decoulait, que la regle d'equivalence a ete abandonnee comme
mesure primaire.

**Ce que la mesure ordonnee par la section 13 a trouve.** Le contraire, mais inegalement
selon la bande, et c'est dit ici tel quel plutot qu'arrondi vers la conclusion commode.
Mesure jusqu'a la bande entiere, avec replicats, `se x racine(K)` ne monte avec K dans
AUCUNE des trois bandes : la tendance que la section 13 affirmait n'existe pas. Qu'il soit
par ailleurs *constant* — c'est-a-dire que la loi en 1/racine(K) tienne — est bien etabli
sur B3, ou l'ecart relatif maximal a sa mediane vaut 5,6 %, plus lachement sur B4 a 24,6 %,
et mal sur B2 a 58 %, ou un jeu de replicats aberrant a 50 genes domine l'ecart. La
precision s'achete donc bien en ajoutant des genes, et a peu pres au rythme attendu.

*(Note du 2026-12-23, ajoutee sans reecrire ce qui precede : ce paragraphe en dit trop, et
dans le sens de sa these. Deux points. D'abord, « ne monte dans AUCUNE des trois bandes »
n'est vrai qu'au sens de la monotonie — aucune serie ne croit d'un bout a l'autre, c'est
exact — mais sur la **mediane** des replicats le dernier point se tient de 1,45 a 1,99 fois
au-dessus du premier dans les trois bandes. Dire que la tendance « n'existe pas » depasse ce
que la mesure etablit ; elle ne tranche ni dans un sens ni dans l'autre. Ensuite, la
constance est jugee sur la **moyenne** des replicats, et cette section 14 ne dit pas que les
points portent aussi une mediane, ni que la section 13 n'arbitre pas entre les deux. Sur la
mediane les ecarts valent 26,4 % sur B3, 52,4 % sur B4 et 33,0 % sur B2 : la bande la plus
reguliere change d'estimateur. Le rapport porte desormais les deux colonnes et rend la
lecture sur les deux. Rien n'en depend — la section 13 declare qu'aucun verdict ne repose
sur cette description — mais une affirmation plus large que ses chiffres reste une
affirmation plus large que ses chiffres.)*

La
sonde preliminaire, plafonnee a 59 genes, avait lu du bruit comme une tendance — ce qui est
exactement l'extrapolation hors du domaine mesure que ce depot s'interdit ailleurs.

**Consequence sur le statut de la regle.** La regle reste ce que la section 13 a declare
qu'elle serait : calculee pour continuite, pas primaire. Ce statut n'est PAS releve
retroactivement parce que son resultat s'avere favorable — c'est precisement ce qu'un
pre-enregistrement interdit. L'erreur a pousse a publier un resultat avec plus de
precautions qu'il n'en demandait, ce qui est le sens d'erreur le moins couteux, mais c'est
une erreur et elle est consignee. Relever ce statut demanderait un pre-enregistrement
ecrit avant une mesure non encore vue ; il ne peut pas l'etre sur ces donnees-ci.

**Ce que la correction ne change pas.** Le banc n'a pas menti : il a correctement conclu
d'une dispersion qu'on lui avait donnee. L'entree etait fausse, pas le raisonnement. Et la
raison pour laquelle B2 et B3 restent indecidables n'a pas disparu — elle a seulement
change de nature : ce n'est plus que la precision refuse de s'acheter, c'est que la bande
ne contient pas assez de genes pour l'acheter, ce qui est desormais chiffre et non
suppose.
