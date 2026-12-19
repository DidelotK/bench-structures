# Analyse 04 — asymetrie temporelle : les etiquettes se propagent-elles dans le temps a l'interieur d'un residu ?

**Pre-enregistrement. Redige et commite AVANT tout comptage et avant tout telechargement
d'archive.** Seule une sonde de schema a ete faite (sections 3 et 4) : quelques centaines de
kilo-octets par archive, par requetes `Range`, pour decider la plage sans la supposer. Son
resultat brut est dans [`results/sonde_schemas.json`](results/sonde_schemas.json).

---

## 1. Ce qui est en jeu

Les analyses 02 et 03 ont laisse deux explications ouvertes au regroupement des pathogenes
par residu :

- **Explication 1 — PM5.** Le critere ACMG PM5 (« faux-sens nouveau a un residu ou un
  *autre* faux-sens pathogene est deja connu ») est une preuve *moderee* offerte par la
  regle. La curation cree alors la structure qu'on observe.
- **Explication 2 — la contrainte.** Le residu est reellement critique ; la biologie cree
  la structure, et la curation ne fait que la constater.

L'analyse 03 a montre que **ces deux explications sont structurellement inseparables par
toute statistique conditionnee a « la position porte un pathogene »** : ce conditionnement
est un proxy de « le residu est critique », et les deux explications passent par cette meme
variable. Sa phase 2 (frequences) a trouve la trace que la contrainte predit, dans le bon
sens mais sous le seuil fixe a l'aveugle.

**Le temps est la seconde echappatoire, et vraisemblablement la plus propre.** PM5 exige que
l'autre pathogene soit **deja connu** : il est intrinsequement ordonne. La contrainte
biologique, elle, est indifferente a l'ordre d'arrivee des soumissions — un residu critique
l'etait deja avant que quiconque le documente.

---

## 2. La prediction, et une precision sur l'unite de mesure

> **Prediction PM5.** Soit un residu dont le **premier** faux-sens pathogene apparait a la
> date T. Les etiquettes des *autres* faux-sens de ce meme residu, **apres T**, penchent
> vers pathogene davantage qu'elles ne le faisaient avant T — et davantage que celles de
> residus temoins comparables sur la meme periode.
>
> **La contrainte ne predit rien de tel.** Elle predit que les autres substitutions de ce
> residu sont deletes, ce qui est vrai *avant comme apres* T. Elle n'a aucune raison de
> produire une asymetrie **dirigee par la date d'apparition du premier pathogene**.

### Deux phenomenes distincts, testes separement

Le brief parle des « soumissions au meme residu apres T ». Avec `variant_summary.txt.gz`,
dont l'unite est le **variant agrege** et non la soumission individuelle, cela recouvre deux
choses qu'il serait trompeur de confondre :

- **(a) Reclassement** — un variant **deja present** au residu avant T change d'etiquette
  apres T. C'est la signature PM5 la plus directe : le variant existe des deux cotes, on
  voit l'etiquette bouger.
- **(b) Arrivee** — un variant **nouveau** apparait au residu apres T, avec son etiquette.

**(a) est retenu comme test primaire**, parce que la cohorte y est fixe : les memes variants
sont suivis avant et apres, ce qui elimine toute question de composition d'echantillon. (b)
est teste en secondaire. C'est un ecart assume au decoupage propose, et il est declare ici
plutot qu'apres avoir vu les chiffres.

**Unite non disponible, et declaree** : `submission_summary.txt.gz` donnerait la soumission
individuelle (SCV) avec sa propre date. Il n'est **pas** utilise ici, pour rester sur la
meme unite que les analyses 01 a 03 et parce que son `DateLastEvaluated` ne porte que le
*dernier* etat de chaque soumission — donc souffre de la retroactivite decrite en section 7
plus gravement que le diff d'instantanes.

---

## 3. Plage et pas — justifies avant tout telechargement

La sonde de schema a porte sur `archive/<annee>/variant_summary_<annee>-12.txt.gz` de 2014 a
2026, par requetes `Range` sur les premiers octets.

| Constat | Consequence |
|---|---|
| **2014** : absent sous ce nom (404) | hors plage |
| **2015** : schema structurellement different (`VariantID`, `HGVS(p.)`, `PhenotypeIDs`, `nsv (dbVar)` au lieu des noms modernes) | **exclu** : demanderait un analyseur special, et les recommandations ACMG/AMP qui codifient PM5 datent de mai 2015, donc l'annee est de toute facon peu informative |
| **2016 a 2023** : colonnes = **sous-ensembles stricts** du schema moderne | retenues |
| **2024** : ajoute les colonnes somatique / oncogenicite | retenue, sous reserve du controle de la section 4 |
| **2025 et 2026** : schema **identique** | retenues |
| Les 8 colonnes dont depend le pipeline des analyses 01-03 (`GeneSymbol`, `Name`, `ClinicalSignificance`, `ReviewStatus`, `NumberSubmitters`, `Type`, `Assembly`, `LastEvaluated`) sont **presentes de 2015 a 2026** | la plage n'est pas limitee par elles |
| `VariationID` est **absent avant 2018** | sans effet : la cle d'identite est `(gene, position, acide amine sauvage, acide amine mute)` analysee depuis `Name`, comme dans les analyses 01 a 03 |

**Plage retenue : 2016-12 a 2026-12. Pas : annuel, en decembre.** Onze instantanes, dix
intervalles, environ 1,8 Go au total. Decembre aligne la serie sur l'instantane du
2026-12-15 deja utilise par les analyses 01 a 03.

Le pas annuel est grossier : il ne resout T qu'a l'annee pres. Il est retenu parce qu'un pas
plus fin multiplierait les instantanes sans affiner le temoin apparie, qui est la piece
critique du dispositif (section 5).

**Ou vivent les donnees.** Sous `BENCH_DATA_DIR`, comme pour les analyses 01 a 03, et ignore
par git. Le chemin est un parametre precisement pour qu'un rejeu sous WSL2 le pointe vers un
disque ext4 ; le faire ici placerait les fichiers derriere `\\wsl$`, ou le Python Windows qui
execute ce depot les lirait beaucoup plus lentement. Le MD5 de chaque instantane est
enregistre.

---

## 4. Le vocabulaire de `ReviewStatus` change en 2024 — renommage, pas harmonisation

La sonde montre un renommage **date et un pour un**, pas une derive floue :

| 2016 a 2023 | 2024 a 2026 |
|---|---|
| `criteria provided, conflicting interpretations` | `criteria provided, conflicting classifications` |
| `no assertion provided` | `no classification provided` |
| `no interpretation for the single variant` | `no classification for the single variant` |

Les niveaux **porteurs d'etoiles dont depend le filtre de preuve sont stables sur toute la
plage** : `criteria provided, single submitter` (1 etoile),
`criteria provided, multiple submitters, no conflicts` (2 etoiles),
`reviewed by expert panel` (3), `practice guideline` (4). Le niveau « conflits » est a
1 etoile des deux cotes du renommage.

**Le filtre >= 1 etoile est donc exprimable a l'identique sur 2016-2026**, par une table de
correspondance explicite — et non par une normalisation approximative. Le script
**s'arretera** s'il rencontre une valeur de `ReviewStatus` absente de cette table, plutot que
de la ranger par defaut.

### Le vrai risque : la scission germinal / somatique de 2024

En 2024, ClinVar a sorti les assertions d'oncogenicite de `ClinicalSignificance` vers des
colonnes propres. Pour des **genes du cancer** — exactement notre domaine — un variant dont
la seule assertion etait oncogenique pourrait quitter `ClinicalSignificance` a la frontiere
2023 -> 2024 et simuler une perte d'etiquette, dans la direction « perd son pathogene ».

**Controle declare, avec sa regle d'arret.** Le script mesure, a la frontiere 2023 -> 2024,
la part des faux-sens etiquetes pathogenes en 2023 qui n'ont plus aucune etiquette germinale
de la taxonomie en 2024 **alors que** leur champ `Oncogenicity` est non vide.

- Si cette part est **< 2 %**, la plage complete 2016-2026 est conservee et la part est
  rapportee.
- Si elle est **>= 2 %**, la plage primaire est **restreinte a 2016-2023** et le resultat
  2024-2026 n'est donne qu'en secondaire.

Ce seuil est fixe ici, avant de l'avoir mesure.

---

## 5. Le dispositif — et le temoin, qui est la piece critique

**Le premier confondant peut a lui seul produire tout l'effet.** ClinVar reclasse en
permanence : le taux de passage VUS -> pathogene evolue dans le temps pour tout le monde,
independamment de tout voisinage. Sans temoin, on mesure l'histoire de ClinVar, pas PM5.

**Cas.** Residu dont le premier faux-sens pathogene apparait a l'instantane T, portant au
moins un *autre* faux-sens deja present a T-1.

**Temoin.** Residu qui, a T-1, porte au moins un faux-sens et **n'acquiert pas** de
pathogene a T (ni avant), apparie au cas sur **la meme transition T-1 -> T** et sur la
**profondeur d'annotation a T-1** (strates figees : 1, 2, 3, 4, 5-6, 7 et plus).

L'appariement sur T absorbe la derive globale : cas et temoins traversent exactement le meme
intervalle de calendrier. L'appariement sur la profondeur absorbe l'attention, comme en
phase 1 de l'analyse 03.

**Statistique primaire (reclassement).** Parmi les faux-sens presents a T-1 et encore
presents au dernier instantane, part de ceux qui sont pathogenes au dernier instantane sans
l'etre a T-1. Calculee dans la strate, puis mise en commun ; rapport cas / temoin.

**Statistique secondaire (arrivee).** Parmi les faux-sens apparus apres T, part des
pathogenes. Meme appariement, meme mise en commun.

**Incertitude.** Bootstrap groupe **par residu**, 10 000 tirages, graine 0 — meme machinerie
que les analyses 02 et 03.

---

## 6. Hypotheses et seuils, decides a l'aveugle

| # | Mesure | Seuil |
|---|---|---|
| **H1** | rapport cas / temoin du taux de reclassement vers pathogene (primaire) | **>= 1,50** |
| **H2** | borne basse de l'IC 95 % de H1 | **> 1,00** |
| **H3** | rapport cas / temoin de la part de pathogenes parmi les arrivees (secondaire) | **>= 1,50** |
| **H4** | **controle de falsification** : meme rapport, mais pour les residus acquerant leur premier **benin**, mesure sur le reclassement vers benin | **<= 1,25** |
| **H5** | part des pathogenes de 2023 perdant leur etiquette germinale avec `Oncogenicity` non vide (section 4) | **< 0,02**, sinon plage restreinte |

### H4 est le controle qui peut tuer la lecture PM5

Il n'existe pas de « PM5 du benin » : aucun critere BP/BS n'offre une preuve de force
comparable sur la seule base d'un voisin benin au meme residu. Si les etiquettes benignes
montraient **la meme** asymetrie temporelle dirigee, l'effet ne serait pas PM5 mais un
phenomene general de propagation d'etiquettes dans le temps a l'interieur d'un residu — ce
qui serait un resultat en soi, et **contre** la lecture PM5. C'est l'hypothese la plus
informative du lot.

### Lecture decidee a l'aveugle

| Issue | Conclusion |
|---|---|
| H1, H2 atteintes et H4 atteinte | asymetrie temporelle dirigee, **specifique au pathogene** : le resultat le plus favorable a PM5 que ce dispositif puisse produire |
| H1, H2 atteintes et H4 **rejetee** | les etiquettes se propagent dans le temps dans un residu, **des deux cotes** : ce n'est pas PM5, c'est general. Resultat publiable et interessant |
| H1 ou H2 rejetee | pas d'asymetrie temporelle detectable au pas annuel ; PM5 n'est pas pour autant exclu, et la section 7 dit pourquoi |
| H5 rejetee | plage restreinte a 2016-2023, les autres verdicts etant rendus sur cette plage |

---

## 7. La limite qu'on ne sait pas lever, declaree d'emblee

**La date a laquelle une etiquette apparait dans ClinVar n'est pas la date a laquelle le
laboratoire a raisonne.** Une reclassification peut etre retroactive, une soumission peut
etre deposee longtemps apres l'analyse, et un instantane annuel ne voit que l'etat agrege.

**L'asymetrie temporelle est donc une preuve indirecte, pas une observation du geste de
curation.** Meme net, le resultat n'etablira **pas** que PM5 a ete invoque. Il etablira au
mieux que **les etiquettes se propagent dans le temps a l'interieur d'un residu**, ce qui est
compatible avec PM5 et difficile a expliquer par la contrainte seule — puisque la contrainte
ne connait pas l'ordre d'arrivee.

Ce rapport n'ecrira pas « PM5 est le mecanisme ». Aucune issue de la section 6 ne l'autorise.

---

## 8. Garde-fous

Donnees publiques uniquement (archives FTP du NCBI). Aucun GPU, aucun modele. Tous les
chiffres du rapport sortent de scripts rejouables presents dans ce dossier ; aucun n'est
ecrit a la main, et un verificateur le controle avec son propre controle negatif. Aucune
conclusion clinique, aucune interpretation d'un variant particulier. Rien n'est publie en
ligne, aucun compte n'est cree.

---

## 9. Amendement du 2026-12-19 — echantillonnage apparie des temoins

**Redige et commite avant le calcul qu'il regit**, et avant d'avoir vu la moindre
statistique. La justification ci-dessous ne depend d'aucune donnee.

La section 5 definit les temoins comme *tous* les residus appariables. A l'echelle de
ClinVar entier sur onze instantanes, le vivier de temoins se compte en centaines de
milliers de residus par transition, et un bootstrap groupe de 10 000 tirages sur un vivier
de cette taille n'est pas calculable dans un temps raisonnable.

**Regle retenue : au plus 20 temoins tires au sort par cas**, dans chaque strate
(profondeur a T-1) x (transition T-1 -> T), sans remise, graine 0. Quand une strate compte
moins de 20 temoins par cas, ils sont tous gardes.

**Pourquoi 20.** Dans un dispositif apparie, passer de « tous les temoins » a *k* temoins
par cas multiplie la variance de l'estimateur par environ (1 + 1/*k*). A *k* = 20, cela fait
**1,05** : on paie 5 % de precision. C'est un prix connu d'avance, independant des donnees,
et il achete un bootstrap calculable.

Le tirage est fait **une seule fois**, avant tout calcul, et le meme echantillon sert au
point et a l'intervalle — l'un ne doit pas decrire un dispositif que l'autre ne decrit pas.
Le nombre de temoins disponibles **et** le nombre retenus sont rapportes par strate, pour
que l'ampleur de l'echantillonnage soit verifiable.

Aucun seuil de la section 6 n'est modifie.

### Un biais du dispositif, declare ici

Un temoin est defini comme « n'acquerant pas la classe cible **a T ni avant** ». Certains en
acquierent une **apres** T : ils deviennent alors des cas a une date ulterieure, tout en
comptant comme temoins pour la transition etudiee. S'il existe un effet, ces temoins-la en
portent une part, ce qui **rapproche le rapport de 1**.

**Le biais joue donc vers l'absence d'effet, et un H1 atteint serait conservateur.** La
definition pre-enregistree n'est pas modifiee pour autant : la corriger apres coup
reviendrait a choisir le dispositif en fonction de ce qu'il produit.

---

## 10. Amendement du 2026-12-19 — le temoin apparie sur la contrainte

**Redige et commite avant le calcul qu'il regit.** Il corrige une faiblesse du dispositif de
la section 5 que je n'avais pas vue en l'ecrivant, et qui est la meme que celle etablie en
analyse 03 section 10, revenue sous un habit temporel.

### La faiblesse

Le dispositif de la section 5 compare les residus **cas** (qui acquierent un pathogene a T)
a des temoins qui n'en acquierent pas. Or **« ce residu a acquis un pathogene » reste un
proxy de « ce residu est critique »**. Les residus cas sont donc enrichis en residus
contraints, et leurs autres substitutions ont davantage de chances d'etre classees
pathogenes **pour des raisons purement biologiques**, independamment de toute regle.

Le temoin de la section 5 absorbe la derive globale de reclassement — c'etait son role et il
le joue. Il **n'absorbe pas** la difference de contrainte entre les deux groupes.

**Consequence : le rapport de la section 5 ne demontre pas a lui seul une asymetrie
temporelle.** Il est compatible avec l'explication 2 toute entiere.

### Pourquoi la comparaison avant / apres ne sauve pas le dispositif

On pourrait penser comparer, au sein des memes residus cas, les etiquettes avant T a celles
apres T. **C'est impossible : avant T, il n'y a aucun pathogene au residu, par definition
meme de T.** Le taux « avant » vaut zero par construction, pas par observation. Cette
comparaison-la ne peut rien etablir, et ce rapport ne la presentera pas.

### Le temoin qui apparie sur la contrainte

Un residu qui acquiert son premier pathogene **plus tard** dans la fenetre (a T' > T) est,
autant qu'on puisse en juger, **aussi contraint** qu'un residu qui l'acquiert a T : les deux
finissent par en acquerir un. Ils ne different que par **la date**.

> **Temoin apparie sur la contrainte** : residu dont le premier faux-sens pathogene apparait
> a T' > T, apparie au cas sur la profondeur a T-1 et sur la transition T-1 -> T.

Comparer les deux isole ce que la seule contrainte ne peut pas expliquer : **a contrainte
egale, le residu dont le declencheur est deja arrive se reclasse-t-il davantage que celui
dont le declencheur n'est pas encore arrive ?** C'est la question que la section 5 croyait
poser.

Le temoin de la section 5 melangeait deja ces residus-la avec ceux qui n'acquierent jamais
de pathogene. L'amendement les **separe** et en fait un bras a part entiere.

### Hypotheses, seuils decides a l'aveugle

| # | Mesure | Seuil |
|---|---|---|
| **H6** | rapport MH du reclassement, cas contre **temoin apparie sur la contrainte** | **>= 1,50** |
| **H7** | borne basse de l'IC 95 % de H6 | **> 1,00** |

### Lecture decidee a l'aveugle

| Issue | Conclusion |
|---|---|
| H6 et H7 atteintes | a contrainte egale, la date d'arrivee du premier pathogene change la suite : **asymetrie temporelle dirigee**, ce que la contrainte seule n'explique pas |
| H6 rejetee alors que H1 est atteinte | l'essentiel de H1 etait la contrainte, pas le temps. **Le resultat principal devient negatif**, et il faudra le dire sans le diluer |
| H6 atteinte mais H7 non | effet present, amplitude incertaine ; rapporte comme tel |

**H6 remplace H1 comme resultat principal de cette analyse.** H1 reste rapporte, mais comme
ce qu'il est : une mesure confondue par la contrainte, utile seulement pour chiffrer de
combien le temoin apparie sur la contrainte deplace la reponse.

Ce bras ne leve pas la limite de la section 7 : il ne dit toujours rien du geste de curation.

---

## 11. Note du 2026-12-19 — correction d'exclusion, et regle d'arret pour H6

**Ecrite avant d'avoir lu le resultat corrige.** Le calcul tourne ; sa sortie n'est pas
consultee.

### La correction, forcee par la logique et non par le resultat

La section 5 ecarte « les variants de la classe cible a l'instantane T ». Appliquee a la
lettre au bras de la section 10, cette regle est **dissymetrique** :

- pour un **cas**, son declencheur (le pathogene arrive a T) est ecarte ;
- pour un **temoin**, dont le declencheur arrive a T' > T, ce declencheur **n'est pas
  ecarte** et compte comme evenement **par construction**, puisqu'il est pathogene au
  dernier instantane.

Le temoin se voit donc crediter un evenement garanti que le cas se voit retirer. Un premier
calcul sous cette regle a produit un rapport **inferieur a 1**, ce qui est la signature de
l'artefact et non un resultat.

**Regle corrigee, symetrique** : dans chaque residu, on ecarte le ou les variants qui
constituent **son propre** premier pathogene, quelle qu'en soit la date. Les deux groupes
sont alors traites identiquement et l'on mesure bien les *autres* substitutions.

Les deux valeurs seront rapportees, la contaminee comme la corrigee, et le garde-fou de code
verifie que la regle litterale retrouve exactement H1.

### Un biais residuel, qui joue cette fois POUR l'hypothese

Meme corrige, le bras garde une dissymetrie : le cas dispose de (dernier - T) instantanes
apres son declencheur, le temoin de (dernier - T') avec T' > T, donc **moins de temps apres
le sien**. S'il existe un effet PM5, le temoin a moins d'occasions de le manifester.

**Ce biais favorise l'hypothese**, a l'inverse de tous ceux declares jusqu'ici.

### Regle d'arret, decidee ici

- **Si H6 est rejetee** malgre un biais qui la favorise, la conclusion negative est
  **renforcee** et l'analyse s'arrete la.
- **Si H6 est atteinte**, le biais de fenetre est une explication concurrente vivante. Il
  faudra alors un bras supplementaire a **fenetre appariee** — cas et temoin observes sur le
  meme nombre d'instantanes, le temoin n'ayant pas encore recu son declencheur pendant cette
  fenetre — **avant** d'affirmer quoi que ce soit. Ce rapport ne conclura pas a une asymetrie
  temporelle sans ce bras.

---

## 12. Amendement du 2026-12-19 — le bras a fenetre appariee, exige par la section 11

**Redige et commite avant le calcul qu'il regit.** La section 11 l'exigeait : H6 est
atteinte, donc le biais de fenetre est une explication concurrente vivante et ce rapport ne
peut pas conclure a une asymetrie temporelle sans ce bras.

### Le dispositif

Le defaut du bras de la section 10 est que le cas dispose de plus d'instantanes **apres son
declencheur** que le temoin apres le sien. On supprime la dissymetrie en bornant la fenetre
des deux cotes et en exigeant que le temoin n'ait **pas encore** recu son declencheur
pendant cette fenetre.

> **Cas** : residu dont le premier pathogene arrive a T. Fenetre d'observation
> **[T-1, T+1]**.
> **Temoin** : residu dont le premier pathogene arrive a **T' >= T+2** — donc pas de
> declencheur dans la fenetre — observe sur **la meme fenetre [T-1, T+1]**.
>
> Dans les deux groupes : on ecarte le propre declencheur du residu, on ne retient que les
> variants presents a T-1 **et encore presents a T+1**, et l'evenement est « etre pathogene
> a T+1 ».

Les deux groupes sont alors observes sur **exactement deux pas d'instantane**, a profondeur
et transition appariees, et ne different que par **une seule chose** : le declencheur du cas
est tombe dans la fenetre, celui du temoin non. C'est la question de la section 10, enfin
posee sans biais de duree.

Fenetre figee a **un instantane apres T**. Un pas plus long reintroduirait de la
dissymetrie, puisqu'il faudrait repousser d'autant la contrainte sur T'.

### Hypotheses, seuils decides a l'aveugle

| # | Mesure | Seuil |
|---|---|---|
| **H8** | rapport MH du reclassement sur fenetre appariee, cas contre temoin | **>= 1,50** |
| **H9** | borne basse de l'IC 95 % de H8 | **> 1,00** |

**H8 devient le resultat principal de l'analyse 04.** H1 et H6 restent rapportes comme les
etapes qui y menent, avec ce que chacune ne controlait pas.

### Lecture decidee a l'aveugle

| Issue | Conclusion |
|---|---|
| H8 et H9 atteintes | a contrainte **et** a duree d'observation egales, la seule arrivee du declencheur change la suite : **asymetrie temporelle dirigee etablie**, ce que la contrainte seule n'explique pas |
| H8 rejetee | l'asymetrie de H6 tenait a la duree d'observation, pas au declencheur. **Le resultat principal est negatif** |

### Le controle de falsification reste souverain

Le bras benin est recalcule sur la meme fenetre, en **post-hoc descriptif**. Il n'existe pas
de « PM5 du benin ». **Si le benin egale ou depasse le pathogene, aucune valeur de H8
n'autorise une lecture PM5** — l'asymetrie temporelle serait alors un phenomene general de
propagation d'etiquettes dans un residu, et ce rapport le dira ainsi.

C'est deja ce qu'indique le bras apparie sur la contrainte de la section 10, et cette note
est ecrite en le sachant.

---

## 13. Note du 2026-12-19 — le bras a fenetre appariee est structurellement impossible

Le bras exige par la section 11 et defini par la section 12 **ne peut pas etre calcule**, et
la raison n'est pas un defaut d'implementation mais une impossibilite logique que je n'avais
pas vue en ecrivant la section 12.

**L'argument.** Le temoin y est defini comme « n'ayant pas recu son declencheur dans la
fenetre ». Or le declencheur **est** la premiere occurrence d'un pathogene au residu, et
l'evenement mesure **est** « un variant du residu est pathogene a T+1 ». Un residu sans
declencheur dans la fenetre n'a donc, par definition, **aucun** variant pathogene a T+1 : il
ne peut pas presenter l'evenement.

**Le denominateur de Mantel-Haenszel est nul par construction.** Mesure a l'appui, ecrite par
`scripts/08_fenetre.py` dans `results/fenetre.json` : **13 895 variants temoins, 0 evenement**
pour le bras pathogene ; **27 892 variants temoins, 0 evenement** pour le bras benin. Zero
exactement, et non « trop peu ».

**Le probleme est general, pas propre a ma fenetre.** Tout temoin qu'on apparie sur la
contrainte *en exigeant qu'il n'ait pas encore son declencheur* ne peut pas exhiber
l'evenement, puisque l'evenement et le declencheur sont la meme sorte de chose. Et tout
temoin qu'on autorise a avoir un declencheur dans la fenetre **est un cas**. Il n'existe pas
de troisieme possibilite sur cet axe.

### Consequence sur les conclusions, par application de ma propre regle

La section 11 engageait ce rapport : « Ce rapport ne conclura pas a une asymetrie temporelle
sans ce bras. » Le bras est impossible.

> **Donc : l'asymetrie temporelle dirigee n'est pas etablie par cette analyse.** H6 est
> atteinte, mais son biais de duree d'observation — declare en section 11, et qui joue en
> faveur de l'hypothese — ne peut pas etre leve. H1 et H6 sont rapportes pour ce qu'ils
> sont, et H8 n'est pas rendu.

La clause souveraine de la section 12 va dans le meme sens, et independamment : a contrainte
appariee, le bras **benin** vaut 3,58 contre 2,60 pour le pathogene. Le benin **depasse** le
pathogene. Comme il n'existe pas de « PM5 du benin », aucune valeur de H8 n'aurait autorise
une lecture PM5.

### Ce qu'il faudrait faire a la place, et ce qui y resisterait

La piste qui echappe a la degenerescence est un **modele de hasard** : comparer, a profondeur
et annee calendaires appariees, le taux d'acquisition du **premier** pathogene parmi les
residus qui n'en ont pas, au taux d'acquisition du **second** parmi les residus qui en ont
exactement un. Les deux taux ont des evenements en nombre, donc le dispositif n'est pas
degenere.

**Ce qui y resisterait**, et qu'il faut dire d'avance : un residu portant deja un pathogene
est connu pour etre critique, et un residu qui finira avec deux pathogenes est
vraisemblablement plus contraint qu'un residu qui s'arretera a un. Le confondant de
l'analyse 03 section 10 serait donc **encore** present, simplement deplace. C'est une piste a
tenter, pas une solution annoncee.
