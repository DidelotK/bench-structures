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
