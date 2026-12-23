# Analyse 04 — asymetrie temporelle : les etiquettes se propagent-elles dans le temps a l'interieur d'un residu ?

**Resultat principal : non etabli, et le rapport explique pourquoi plutot que de le
contourner.** Le dispositif qui aurait pu l'etablir est structurellement impossible, et le
controle de falisfication pointe contre l'explication par la regle.

Pre-enregistrement et amendements : [`QUESTION.md`](QUESTION.md). Onze instantanes annuels
de ClinVar, 2016 a 2026, telecharges et verifies par script. Aucun GPU, aucun modele.

---

## Resume

L'analyse 03 a etabli que les deux explications du regroupement des pathogenes par residu —
le critere **PM5**, qui offre une preuve a tout faux-sens voisin d'un pathogene deja connu,
et la **contrainte** biologique, qui rend le residu reellement critique — sont inseparables
par toute statistique conditionnee a « la position porte un pathogene ». Sa phase 2 a montre
que la frequence allelique laisse une trace allant dans le sens de la contrainte, sous le
seuil fixe a l'aveugle.

**Le temps etait la derniere echappatoire**, et la plus prometteuse : PM5 exige que l'autre
pathogene soit *deja connu*, donc il est intrinsequement ordonne, alors que la contrainte est
indifferente a l'ordre d'arrivee des soumissions.

Cette analyse a construit **trois temoins successifs**, chacun ajoutant un controle au
precedent. Le premier, pre-enregistre, donne un rapport de **25,634** — mais il ne controle
pas la contrainte. Le deuxieme, apparie sur la contrainte, le ramene a **2,605** — mais il ne
controle pas la duree d'observation, et ce biais-la **joue en faveur de l'hypothese**. Le
troisieme, qui aurait controle les deux, **est structurellement impossible** : le temoin y est
defini comme n'ayant pas encore recu son declencheur, or le declencheur est la premiere
occurrence de la classe meme qu'on mesure. Zero evenement temoin, exactement.

**Deux resultats en sortent, et le second est le plus informatif.**

1. **L'asymetrie temporelle dirigee n'est pas etablie.** Je m'y etais engage par ecrit avant
   de le savoir : sans le troisieme bras, ce rapport ne conclut pas.
2. **Le controle de falsification pointe contre PM5.** A contrainte appariee, le bras
   **benin** vaut **3,576** contre **2,605** pour le pathogene : le benin **depasse** le
   pathogene. Comme il n'existe aucun « PM5 du benin », la propagation d'etiquettes dans un
   residu n'est pas une signature de la regle — c'est un phenomene **general**, et PM5 n'en
   est pas l'explication privilegiee.

Un troisieme resultat, negatif et utile : la **scission germinal / somatique de 2024**, que je
craignais de voir contaminer la serie sur des genes du cancer, ne fabrique **aucune** perte
d'etiquette. Le controle etait justifie ; sa reponse est nette.

---

## 1. Ce qui est en jeu, et pourquoi le temps

PM5 est un critere de preuve **offert par la regle** : un faux-sens nouveau a un residu ou un
*autre* faux-sens pathogene est deja connu recoit une preuve moderee, gratuitement. Si c'est
le moteur, la curation fabrique la structure qu'on observe.

La contrainte est l'explication concurrente : le residu est reellement critique, toutes ses
substitutions sont deletes, et la curation ne fait que le constater.

**Ce qui separe les deux, en principe** : PM5 exige que l'autre pathogene soit **deja
connu**. Le critere est ordonne dans le temps. La contrainte, elle, ne connait pas l'ordre
d'arrivee des soumissions — un residu critique l'etait deja avant que quiconque le documente.

D'ou la prediction testee ici : les autres faux-sens d'un residu devraient pencher vers
pathogene **apres** l'arrivee du premier pathogene, davantage qu'avant, et davantage que chez
des residus temoins comparables.

---

## 2. Les onze instantanes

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

**Le vocabulaire de `ReviewStatus` change en 2024** — `conflicting interpretations` devient
`conflicting classifications`, `no assertion provided` devient `no classification provided`,
et ainsi de suite. C'est un **renommage date et un pour un**, pas une derive floue, et les
niveaux porteurs d'etoiles dont depend le filtre de preuve sont stables sur toute la plage.

Le recensement **s'arrete** sur toute valeur de `ReviewStatus` absente de sa table de
correspondance explicite, plutot que de la ranger par defaut. **Il ne s'est arrete sur aucun
des onze instantanes** : le garde-fou n'a jamais eu a servir, ce qui est la meilleure preuve
que la table couvre le vocabulaire entier.

**Controle de coherence avec les analyses precedentes.** L'instantane 2026-12 de cette serie
donne 2 276 878 faux-sens a au moins une etoile. L'analyse 03, partie du fichier hebdomadaire
du 2026-12-15, en comptait 2 277 937. Les deux fichiers sont des versions differentes du meme
mois : l'ecart, de l'ordre du millieme, est ce qu'on attend de deux builds de decembre, et
rien de plus.

---

## 3. La scission de 2024 ne contamine pas la serie

En 2024, ClinVar a sorti les assertions d'oncogenicite de `ClinicalSignificance` vers des
colonnes propres. Sur des **genes du cancer**, un variant dont la seule assertion etait
oncogenique pouvait quitter la colonne germinale et simuler une perte d'etiquette — un
artefact qui aurait frappe exactement dans la direction etudiee.

Le seuil d'arret etait fixe a l'aveugle : au-dela de 2 % de pathogenes affectes, la plage
primaire serait restreinte a 2016-2023.

### Tableau 3 — controle de la scission germinal / somatique de 2024 (H5)

| Mesure | Valeur |
|---|---:|
| pathogenes a >= 1 etoile en 2023 | 38 772 |
| absents du recensement 2024 | 18 |
| perdent leur etiquette germinale, toute cause | 3 (0,0077 %) |
| **dont `Oncogenicity` non vide — c'est H5** | **0** (0,0000 %) |
| dont `Oncogenicity` vide | 3 |

Seuil fixe a l'aveugle : < 2 %. **H5 est atteinte**, et tres largement : la scission de 2024 ne fabrique **aucune** perte d'etiquette parmi les pathogenes. La plage primaire reste **2016-2026**.

**Zero.** Sur 38 772 pathogenes de 2023, aucun ne perd son etiquette germinale en gagnant une
oncogenicite ; trois la perdent pour d'autres raisons. Le controle etait justifie — c'etait le
risque serieux de cette plage — et sa reponse ne laisse pas de place au doute. La plage
complete est conservee.

---

## 4. Le dispositif, et les trois temoins

La derive globale de reclassement est le confondant qui peut, a lui seul, produire tout
l'effet : ClinVar reclasse en permanence, et le tableau 1 montre que le nombre de faux-sens
annotes passe de 41 725 a 2 276 878 en dix ans. Sans temoin, on mesurerait cette histoire-la,
pas PM5.

Les cas sont les residus dont le **premier** faux-sens pathogene apparait a l'instantane T. On
mesure, parmi les **autres** faux-sens du residu, la part qui devient pathogene. Les strates
apparient sur la profondeur d'annotation a T-1 et sur la transition T-1 -> T, et la mise en
commun se fait par l'estimateur de Mantel-Haenszel du rapport de risques.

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

---

## 5. Premier temoin : le resultat pre-enregistre

### Tableau 6 — resultat pathogene

| Statistique | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| reclassement (primaire) | 7,509 % | 0,308 % | **25,634** | [23,103 ; 28,501] |
| arrivee (secondaire) | 39,913 % | 2,244 % | **17,726** | [16,266 ; 19,353] |

Reclassement : 8 430 variants au denominateur cote cas, 268 950 cote temoin.

**H1, H2 et H3 sont atteintes, et largement.** Les autres faux-sens d'un residu qui vient
d'acquerir un pathogene se reclassent vers pathogene dans 7,509 % des cas, contre 0,308 % chez
les temoins — un rapport de **25,634**. Parmi les variants *arrivant* apres T, 39,913 % sont
pathogenes contre 2,244 % chez les temoins.

Le temoin a bien absorbe la derive globale : son propre taux, 0,308 %, **est** cette derive, et
elle est petite devant l'effet.

**Mais ce resultat ne demontre pas ce qu'il semble demontrer**, et la section 7 dit pourquoi.

---

## 6. Le controle de falsification : le benin se propage aussi

### Tableau 7 — resultat benin (controle de falsification)

| Statistique | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| reclassement (primaire) | 1,171 % | 0,505 % | **3,330** | [2,899 ; 3,796] |
| arrivee (secondaire) | 9,174 % | 3,471 % | **2,615** | [2,390 ; 2,859] |

Reclassement : 19 641 variants au denominateur cote cas, 684 391 cote temoin.

**H4 est rejetee.** Le seuil etait fixe a 1,25 et le benin donne **3,330**. Les etiquettes
benignes se propagent elles aussi dans le temps a l'interieur d'un residu.

Il n'existe pourtant **aucun « PM5 du benin »** : aucun critere BP ou BS n'offre une preuve de
force comparable sur la seule base d'un voisin benin au meme residu. Si la propagation etait
l'oeuvre de la regle, elle ne devrait pas s'observer de ce cote.

A ce stade, la defense du cote PM5 est l'**amplitude** : 25,634 contre 3,330, un facteur
proche de huit. La propagation serait generale, mais bien plus forte pour le pathogene. La
section 8 montre que cette defense ne survit pas a l'appariement sur la contrainte.

---

## 7. Pourquoi le premier temoin ne demontre rien

Le temoin de la section 5 absorbe la derive globale. **Il n'absorbe pas la contrainte.**

« Ce residu a acquis un pathogene » reste un proxy de « ce residu est critique ». Les residus
cas sont donc enrichis en residus contraints, et leurs autres substitutions ont davantage de
chances d'etre classees pathogenes **pour des raisons purement biologiques**, sans qu'aucune
regle n'intervienne.

**C'est exactement le confondant etabli en analyse 03 section 10, revenu sous un habit
temporel.** Je ne l'avais pas vu en ecrivant la section 5 du pre-enregistrement ; je l'ai vu
en lisant le resultat, et l'amendement qui le corrige a ete commite avant le calcul qu'il
gouverne.

**Et la comparaison avant / apres ne sauve pas le dispositif.** On pourrait vouloir comparer,
au sein des memes residus cas, les etiquettes avant T a celles apres T. C'est impossible :
**avant T, il n'y a aucun pathogene au residu, par definition meme de T**. Le taux « avant »
vaut zero par construction, pas par observation. Cette comparaison ne peut rien etablir et ce
rapport ne la presente pas.

---

## 8. Deuxieme temoin : apparier sur la contrainte

Un residu qui acquiert son premier pathogene **plus tard** dans la fenetre est, autant qu'on
puisse en juger, aussi contraint qu'un residu qui l'acquiert a T : les deux finissent par en
acquerir un. Ils ne different que par **la date**. Les comparer isole ce que la contrainte
seule n'explique pas.

### Tableau 8 — cas contre temoin apparie sur la contrainte

| Bras | Taux cas | Taux temoin | Rapport MH | IC 95 % |
|---|---:|---:|---:|---:|
| **pathogene (H6)** | 9,743 % | 6,486 % | **2,605** | [2,396 ; 2,852] |
| benin (post-hoc descriptif) | 1,578 % | 0,872 % | 3,576 | [3,058 ; 4,245] |

Pour memoire, avec le temoin large de la section 5 le bras pathogene valait **25,634**. Le temoin apparie sur la contrainte est constitue des residus dont le premier pathogene arrive **plus tard** : 20 335 variants au denominateur, contre 6 497 cote cas, sur 40 strates.

Garde-fou de code : ce script recalcule le temoin large et retrouve **25,6338**, identique a H1 — les deux implementations ne divergent pas.

**Le rapport s'effondre, quelle que soit la regle d'exclusion retenue** : de **216,316 a
2,605** sous la regle symetrique, et de **25,634 a 0,318** sous la regle litterale du
pre-enregistrement. L'essentiel de H1 etait donc bien la contrainte, et non le temps — la
section 7 avait raison de s'en mefier.

*(Correction du 2026-12-22 : la version anterieure annonçait « le rapport tombe de 25,634 a
2,605 ». Ces deux valeurs ne sont pas calculees sous la meme regle d'exclusion — 25,634 est
le temoin large sous la regle **litterale**, 2,605 le temoin apparie sous la regle
**symetrique** — de sorte que la comparaison melangeait deux changements a la fois. A regle
constante la chute est **plus forte**, pas moins, et la conclusion de la section s'en trouve
renforcee. La valeur 0,318 = `H6_regle_litterale_contaminee`, que le pre-enregistrement
s'engageait a publier « la contaminee comme la corrigee » et qui n'avait ete ecrite nulle
part, est donnee ici : elle passe **sous 1**, c'est-a-dire qu'a contrainte appariee et sous
la regle litterale, le sens de l'effet s'inverse. Les facteurs de chute ne sont pas ecrits
ici : les quatre valeurs sont publiees, et un rapport calcule a la main ne sortirait d'aucune
cle — une premiere version de cette note en donnait trois, que le verificateur a refuses.)*

**Et le controle de falsification s'inverse.** A contrainte appariee, le bras benin vaut
**3,576**, soit **plus** que le pathogene. La defense par l'amplitude de la section 6
disparait : une fois la contrainte controlee des deux cotes, les etiquettes benignes se
propagent *davantage* que les pathogenes.

C'est le resultat le plus informatif de cette analyse. **La propagation d'etiquettes a
l'interieur d'un residu n'est pas une signature de PM5** : elle s'observe des deux cotes, et
plus fortement du cote ou aucune regle ne l'offre.

### Une sensibilite qu'il faut signaler

La regle d'exclusion des declencheurs deplace enormement H1. Sous la regle litterale du
pre-enregistrement, le temoin large donne 25,634 ; sous la regle symetrique adoptee ici, le
meme temoin donne **216,316**. Un facteur huit et demi pour un detail de construction.

C'est en soi un avertissement : **les rapports de cette analyse sont extremement sensibles a
la definition exacte du dispositif**, ce qui est une raison de plus de ne pas conclure sur eux
seuls. Les **quatre** valeurs sont rapportees — H1 et H6, chacune sous les deux regles, au
tableau 10 — et un garde-fou de code verifie que la regle litterale retrouve exactement H1 :
les deux implementations ne divergent pas. *(Correction du 2026-12-22 : cette phrase disait
« les deux valeurs sont rapportees » et n'en donnait que deux, celles de H1. La valeur de H6
sous la regle litterale, `H6_regle_litterale_contaminee` = **0,318**, que le
pre-enregistrement s'engageait explicitement a publier « la contaminee comme la corrigee »,
ne figurait dans aucun fichier du rapport.)*

---

## 9. Troisieme temoin : impossible, et c'est demontre

Le bras apparie sur la contrainte garde un defaut declare d'avance : le cas dispose de plus
d'instantanes **apres son declencheur** que le temoin apres le sien. **Ce biais joue en faveur
de l'hypothese**, a l'inverse de tous les autres declares dans ce travail. Je m'etais engage
par ecrit, avant de connaitre la valeur de H6, a ne pas conclure sans un bras qui le leve.

Ce bras devait borner la fenetre des deux cotes et exiger que le temoin n'ait **pas encore**
recu son declencheur pendant qu'on l'observe.

### Tableau 9 — le bras a fenetre appariee est structurellement degenere

| Bras | Variants cas | Evenements cas | Variants temoin | Evenements temoin |
|---|---:|---:|---:|---:|
| pathogene (H8) | 4 959 | 206 | 13 895 | **0** |
| benin (post-hoc) | 9 657 | 150 | 27 892 | **0** |

**Zero evenement temoin, exactement**, et non « trop peu ». Un residu sans declencheur dans la fenetre n'a par definition aucun variant pathogene a T+1, or c'est precisement l'evenement mesure : le declencheur et l'evenement sont la meme sorte de chose. Le denominateur de Mantel-Haenszel est nul par construction et **H8 n'est pas rendu**.

**Il ne peut pas exister.** Le temoin y est defini comme n'ayant pas de declencheur dans la
fenetre ; or le declencheur **est** la premiere occurrence d'un pathogene au residu, et
l'evenement mesure **est** qu'un variant du residu soit pathogene. Un temoin sans declencheur
ne peut donc pas presenter l'evenement. Zero, exactement, et non « trop peu ».

**Le probleme est general et non propre a ma fenetre** : tout temoin qu'on apparie sur la
contrainte en exigeant qu'il n'ait pas encore son declencheur ne peut pas exhiber l'evenement,
puisque l'evenement et le declencheur sont la meme sorte de chose ; et tout temoin qu'on
autorise a avoir un declencheur dans la fenetre **est un cas**. Il n'y a pas de troisieme
possibilite sur cet axe.

---

## 10. Verdicts

![les trois temoins](results/fig1_trois_temoins.png)

### Tableau 10 — ce que chaque temoin controle, et ce qu'il laisse passer

| Temoin | Derive globale | Contrainte | Duree d'observation | Regle d'exclusion | Rapport MH |
|---|---|---|---|---|---:|
| large, section 5 (H1) | oui | **non** | non | litterale | 25,634 |
| large, section 5 (H1) | oui | **non** | non | symetrique | 216,316 |
| apparie sur la contrainte, section 10 (H6) | oui | oui | **non** | litterale | **0,318** |
| apparie sur la contrainte, section 10 (H6) | oui | oui | **non** | symetrique | 2,605 |
| **a fenetre appariee, section 12 (H8)** | oui | oui | oui | — | **non calculable** |

*(Correction du 2026-12-22 : ce tableau n'avait qu'une ligne par temoin et ne portait pas de
colonne « regle d'exclusion », alors que les deux lignes affichees n'etaient pas calculees
sous la meme regle. Presentees comme ne differant que par un controle de plus, elles
differaient aussi par la definition du dispositif — ce que la section « sensibilite »
ci-dessus avertit pourtant de ne pas faire. Les quatre valeurs sont desormais toutes la.)*

Chaque ligne ajoute un controle a la precedente, **a regle d'exclusion egale** : il faut
comparer les lignes entre elles au sein d'une meme regle, et non d'une regle a l'autre. La derniere aurait ete la seule dont le rapport soit interpretable comme un effet de **date d'arrivee** — et elle est structurellement impossible. **L'asymetrie temporelle n'est donc pas etablie.**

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

**Par application de ma propre regle d'arret, ecrite avant de connaitre H6 :** le bras exige
est impossible, donc **l'asymetrie temporelle dirigee n'est pas etablie par cette analyse**.
H6 est atteinte, mais son biais de duree ne peut pas etre leve, et il joue dans le sens de
l'hypothese.

**Et independamment**, la clause souveraine du dernier amendement s'applique : le benin
depassant le pathogene a contrainte appariee, **aucune valeur de H8 n'aurait autorise une
lecture PM5**.

---

## 11. La limite qu'on ne sait pas lever

**La date a laquelle une etiquette apparait dans ClinVar n'est pas la date a laquelle le
laboratoire a raisonne.** Une reclassification peut etre retroactive, une soumission peut etre
deposee longtemps apres l'analyse, et un instantane annuel ne voit que l'etat agrege.

Cette limite etait declaree avant le premier comptage, et elle n'est pas levee. Meme un
resultat net n'aurait **pas** etabli que PM5 a ete invoque. Il aurait etabli, au mieux, que
les etiquettes se propagent dans le temps a l'interieur d'un residu.

Ce rapport n'ecrit nulle part que PM5 est le mecanisme. Aucune issue pre-enregistree ne
l'autorisait, et le resultat obtenu l'autorise encore moins.

---

## 12. Autres limites

- **Le pas est annuel**, donc T n'est resolu qu'a l'annee pres. Une propagation plus rapide
  que l'annee est invisible ici, et serait pourtant la signature la plus nette de PM5.
- **2015 est exclu** pour cause de schema structurellement different, et 2014 est absent sous
  le nom attendu. La plage commence apres la publication des recommandations ACMG/AMP de
  mai 2015, ce qui est coherent avec la question, mais interdit de voir leur adoption.
- **Les temoins sont echantillonnes a 20 par cas**, ce qui coute environ 5 % de precision —
  prix connu d'avance et declare avant le calcul. Les temoins disponibles et retenus sont
  rapportes par strate dans `results/`.
- **Un temoin peut acquerir la classe cible apres T** et porte alors une part de l'effet tout
  en comptant comme temoin, ce qui rapproche les rapports de 1. Ce biais-la est conservateur.
- **Les rapports sont tres sensibles a la regle d'exclusion** (section 8), d'un facteur huit
  et demi sur H1. C'est la limite la plus serieuse de l'analyse apres l'impossibilite du
  troisieme bras.
- **L'unite est le variant agrege**, pas la soumission individuelle. `submission_summary.txt.gz`
  donnerait le SCV avec sa propre date, mais son `DateLastEvaluated` ne porte que le *dernier*
  etat de chaque soumission et souffre donc de la retroactivite plus gravement que le diff
  d'instantanes.

---

## 13. Suite

**Le modele de hasard, et ce qui y resisterait.** La piste qui echappe a la degenerescence de
la section 9 est de comparer, a profondeur et annee calendaires appariees, le taux
d'acquisition du **premier** pathogene parmi les residus qui n'en ont pas, au taux
d'acquisition du **second** parmi les residus qui en ont exactement un. Les deux taux ont des
evenements en nombre : le dispositif n'est pas degenere.

**Ce qui y resisterait, et qu'il faut dire d'avance** : un residu portant deja un pathogene
est connu pour etre critique, et un residu qui finira avec deux pathogenes est
vraisemblablement plus contraint qu'un residu qui s'arretera a un. Le confondant de
l'analyse 03 est donc **encore** present, simplement deplace. C'est une piste a tenter, pas
une solution annoncee.

**Un pas plus fin.** Les archives mensuelles existent de 2015 a aujourd'hui. Un pas mensuel
sur les dernieres annees resoudrait T au mois et permettrait de voir si la propagation est
rapide — ce qui la rapprocherait de la regle — ou lente. C'est le complement le moins couteux.

**Reprendre la phase 2 de l'analyse 03 sur gnomAD** reste la suite la plus prometteuse de tout
ce travail : meme question, meme prediction, mais une resolution de frequence qui rendrait
interpretable la seule mesure ayant jamais penche.

---

## Reproduire

```bash
cd analyse-04-asymetrie-temporelle
./run_all.sh          # ou .\run_all.ps1 sous Windows
```

Environ deux heures, dont l'essentiel en bootstraps groupes. Aucun GPU. Le premier script
telecharge 1,79 Go d'archives et **s'arrete** si la taille annoncee par le serveur n'est pas
celle recue. Le MD5 de chaque instantane est calcule et enregistre : le NCBI n'en publie pas
pour ces archives. Seeds fixes a 0.

`scripts/11_verifie_rapport04.py` exige, depuis le 2026-12-23, la **provenance** de chaque
nombre publie et non plus sa simple appartenance a `results/*.json` : `10_tables04.py` le
rattache a la cle dont il est la mise en forme, et le verificateur reparcourt cette cle,
relit la valeur et refait la mise en forme au lieu de croire le manifeste. **Il verifie
donc qu'un nombre vient de cette cle-la, jamais qu'elle designe la bonne grandeur pour la
phrase qui l'entoure.** Son controle negatif perturbe un chiffre tire au hasard, sous graine fixe, de chaque
nombre reel et exige qu'au moins 75 % des coquilles soient rejetees — un verificateur
qui accepte tout ne verifie rien.

| Fichier | Role |
|---|---|
| `results/sonde_schemas.json` | sonde des schemas par requetes `Range`, avant tout telechargement |
| `results/archives_provenance.json` | URL, taille et MD5 des onze instantanes |
| `results/census04.json` | journal de filtrage et vocabulaire, par instantane |
| `results/scission2024.json` | controle de la scission germinal / somatique (H5) |
| `results/temporel.json` | H1 a H4, temoin large |
| `results/contrainte.json` | H6 et H7, temoin apparie sur la contrainte |
| `results/fenetre.json` | la degenerescence du troisieme bras, mesuree |
