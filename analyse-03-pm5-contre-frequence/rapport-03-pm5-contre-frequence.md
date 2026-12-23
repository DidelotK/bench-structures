# Rapport 03 — PM5 ou frequence ? Ce que ClinVar seul ne peut pas dire

**Date : 2026-12-19.** Pre-enregistrement : [`QUESTION.md`](QUESTION.md), commite avant
tout calcul resolu par position, amende (section 8) avant le calcul de H7.
Phase 1 : aucun modele, aucun GPU, aucune donnee nouvelle. Phase 2 (section 11) : une
seule source ajoutee, le VCF de ClinVar **de la meme version** que le fichier tabulaire.
Aucun GPU nulle part. Tous les MD5 sont verifies par script.

---

## Resume

L'analyse 02 s'etait arretee devant deux explications du regroupement des etiquettes par
position : le critere ACMG **PM5**, qui pousse a classer pathogene une substitution a un
residu deja porteur d'un pathogene, et la **definition frequentielle du benin**, qui
empeche une substitution a un residu contraint d'etre jamais classee benigne.

Le discriminant propose a ete execute tel quel. **Il ne discrimine pas**, et ce rapport
dit precisement pourquoi — avec des chiffres plutot qu'avec un argument.

1. **La prediction simple de l'explication 2 est fausse.** On attendait que les autres
   substitutions d'un residu porteur d'un pathogene « restent VUS ». Elles sont au
   contraire **appauvries** en VUS par rapport a l'attendu sous permutation, et
   **3,530 fois enrichies** en pathogenes. H1 est rejetee, et dans le sens inverse.
2. **Les signatures de preuve de PM5 sont inversees** : les pathogenes « seconds » a un
   residu reposent sur **plus** de preuve, pas moins. Mais c'est exactement la direction du
   confondant declare au pre-enregistrement, donc **cela ne refute pas PM5**.
3. **L'association survit a l'appariement sur l'attention** : chez les variants a preuve
   minimale, un voisin pathogene multiplie par **39,298** la probabilite d'etre classe
   pathogene. Reel, et toujours confondu.
4. **Les conflits de classement sont enrichis** aux positions porteuses d'un pathogene,
   y compris contre l'attendu, et sans aucune composante regionale.

**La conclusion de la phase 1 est structurelle, et c'est le resultat principal du
rapport** : aucune statistique conditionnee a « la position porte un pathogene » ne peut
separer les deux explications, parce que ce conditionnement est un proxy de « le residu est
critique » et que les deux explications passent par cette meme variable. Deux choses
seulement y echappent — le temps et la frequence allelique.

**La phase 2 teste la seconde**, la frequence etant mesuree dans la population generale,
hors du circuit de curation. Son verdict est mitige et rapporte comme tel : la trace que
l'explication 2 predit **existe et va dans le bon sens** — un VUS d'un residu porteur d'un
pathogene est plus rare qu'un autre dans **58,25 %** des comparaisons appariees sur la
profondeur, et l'intervalle de confiance exclut 50 % — mais elle **n'atteint pas** le seuil
de 60 % fixe a l'aveugle. L'explication 2 gagne donc son premier appui reel, d'amplitude
modeste ; PM5 n'est ni confirme ni exclu, puisque cette mesure ne peut pas l'etayer.

Le **test temporel**, vraisemblablement le discriminant le plus propre, est decrit en
section 14 et **n'est pas entame** : c'est une extension de perimetre.

---

## 1. Ce qui est en jeu

Pour Kevin : le minimum de biologie, et rien de plus.

Les laboratoires qui classent un variant suivent une grille de criteres, dite **ACMG**.
Chaque critere apporte un argument d'une certaine force, et c'est leur combinaison qui
donne le verdict : *pathogene*, *benin*, ou *de signification incertaine* — **VUS**, de
loin la categorie la plus peuplee.

Deux criteres nous interessent, et ils tirent dans des directions opposees.

**PM5** dit : « un faux-sens nouveau a un residu ou un **autre** faux-sens pathogene a deja
ete observe » est un argument *modere* en faveur de pathogene. C'est une regle sur le
voisinage, pas sur le variant lui-meme.

**BA1 et BS1** disent, en substance : un variant **frequent** dans la population generale
ne peut pas causer une maladie rare et grave. En pratique, c'est par la que la plupart des
variants deviennent *benins*. L'etiquette benigne est donc largement une etiquette de
frequence.

D'ou les deux explications concurrentes du regroupement observe en analyse 02 :

> **Explication 1 — la curation cree la structure.** PM5 homogeneise les etiquettes par
> position parce que la regle le prevoit.
>
> **Explication 2 — la biologie la cree.** A un residu contraint, toute substitution est
> contre-selectionnee, donc reste rare, donc n'atteint jamais le seuil de frequence qui
> justifierait un classement benin.

---

## 2. Le recensement

Contrairement aux analyses 01 et 02, **les VUS sont gardes** : ils sont l'objet de
l'etude. Le statut *conflicting classifications* est garde aussi, et compte pour une
etoile comme le fait ClinVar.

### Tableau 1 — recensement, VUS inclus

| Niveau | Genes | Variants | pathogene | benin | VUS incertain | VUS conflit | VUS sans classement |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus (primaire) | 18 224 | 2 277 937 | 57 864 | 128 475 | 1 978 822 | 112 775 | 1 |
| 2 etoiles et plus | 8 254 | 348 830 | 24 615 | 38 005 | 286 207 | 2 | 1 |

Le niveau primaire est **1 etoile et plus**. Les VUS n'atteignent presque jamais deux
etoiles, et les ecarter viderait l'etude de son objet ; le niveau superieur sert de
controle. L'ordre de grandeur a retenir : l'analyse 02 travaillait sur 187 049 variants
etiquetes, celle-ci sur **2 277 937**, parce qu'elle ne jette plus les VUS.

### Tableau 2 — journal de filtrage

| Etape | Lignes |
|---|---:|
| lignes lues | 9 364 263 |
| assemblage different de GRCh38 | 4 715 923 |
| type different de single nucleotide variant | 352 499 |
| pas de notation p.Xaa###Yaa | 1 618 668 |
| non-sens, synonyme ou codon stop | 101 459 |
| **faux-sens identifies** | 2 575 714 |
| aucun critere fourni (0 etoile) | 99 918 |
| assertion hors pathogenicite germinale (classe autre) | 143 |
| symbole de gene absent de Swiss-Prot | 11 675 |
| position au-dela de la sequence canonique | 11 540 |
| residu sauvage discordant avec UniProt | 160 116 |
| **retenus avant deduplication** | 2 292 322 |
| doublons fusionnes (meme substitution) | 14 385 |
| **variants faux-sens uniques retenus** | 2 277 937 |
| 15_sans_variation_id | 0 |

Un detail qui a son importance plus loin : la classe « VUS sans classement » est **vide en
pratique** — un seul variant. Un variant sans classement n'a, en regle generale, aucun
critere fourni non plus, et tombe donc des l'etape du niveau de preuve. La categorie
existe dans la taxonomie, pas dans les donnees.

---

## 3. La composition observee, telle qu'elle a ete demandee

### Tableau 3 — composition brute des « autres » substitutions (1 etoile et plus)

| Classe | Aux positions portant un pathogene | Aux positions n'en portant aucun |
|---|---:|---:|
| pathogene | 15 720 (42,89 %) | 0 (0,00 %) |
| benin | 309 (0,84 %) | 40 090 (5,60 %) |
| VUS incertain | 14 739 (40,22 %) | 615 546 (85,92 %) |
| VUS conflit | 5 881 (16,05 %) | 60 786 (8,48 %) |
| VUS sans classement | 1 (0,00 %) | 0 (0,00 %) |

22 146 positions portent un pathogene et au moins deux variants, soit 36 650 « autres » substitutions apres retrait d'une ancre pathogene par position. 313 270 positions a deux variants ou plus n'en portent aucun.

Lu brut, le contraste est spectaculaire et parait conclure : aux positions porteuses d'un
pathogene, les autres substitutions sont **pathogenes dans 42,89 %** des cas, contre une
quasi-absence de benins (0,84 % contre 5,60 % ailleurs).

**Ce tableau ne conclut rien**, et il faut le dire avant d'aller plus loin : les positions
porteuses d'un pathogene vivent dans des genes de maladie, ou les etiquettes pathogenes
abondent par construction. La comparaison avec les positions « sans pathogene » melange
l'effet de position et l'effet de gene. Il faut l'attendu.

---

## 4. Observe contre attendu

L'attendu est le nul B de l'analyse 02 generalise a cinq classes : on garde exactement les
variants, leurs positions et le nombre de variants par position, et on ne permute que les
etiquettes **a l'interieur de chaque gene**. Le nul C confine la meme permutation a des
fenetres de 25 residus, pour separer ce qui est regional de ce qui est au residu.

### Tableau 4 — observe contre attendu sous permutation (1 etoile et plus)

| Classe | Observe | Attendu nul B | obs/att | p unilaterale (queue) | Attendu nul C (25 residus) | obs/att | p unilaterale (queue) |
|---|---:|---:|---:|---:|---:|---:|---:|
| pathogene | 42,89 % | 12,15 % | **3,530** | 0,0001 (sur) | 19,58 % | **2,191** | 0,0001 (sur) |
| benin | 0,84 % | 4,11 % | **0,205** | 0,0001 (sous) | 2,67 % | **0,316** | 0,0001 (sous) |
| VUS incertain | 40,22 % | 70,78 % | **0,568** | 0,0001 (sous) | 64,79 % | **0,621** | 0,0001 (sous) |
| VUS conflit | 16,05 % | 12,96 % | **1,238** | 0,0001 (sur) | 12,96 % | **1,238** | 0,0001 (sur) |
| VUS sans classement | 0,00 % | 0,00 % | **11,814** | 0,0001 (sur) | 0,00 % | **2,565** | 0,0001 (sur) |
| **VUS, toutes nuances** | 56,26 % | 83,74 % | **0,672** | 0,0001 (sous) | 77,75 % | **0,724** | 0,0001 (sous) |

**H1 est rejetee, et dans le sens inverse de ce qu'elle prevoyait.** La part de VUS parmi
les autres substitutions vaut 0,672 fois l'attendu : les VUS sont **appauvris**, pas
enrichis. Aucune des 10 000 permutations ne descend aussi bas.

**H2 est atteinte** — les pathogenes sont 3,530 fois sur-representes — mais le
pre-enregistrement l'avait declaree **non discriminante** avant de la mesurer, et elle le
reste. C'est, pour l'essentiel, le resultat de l'analyse 02 retrouve avec les VUS dans le
jeu.

### Ce que l'echec de H1 apprend

La prediction « les autres substitutions restent VUS » etait une lecture **trop simple** de
l'explication 2. Sous contrainte biologique, les autres substitutions d'un residu critique
sont reellement delétères ; elles seront donc classees **pathogenes** des que la preuve
existe, et ne resteront VUS que faute de preuve. L'explication 2 predit donc elle aussi un
enrichissement en pathogenes.

C'est la premiere forme concrete du probleme structurel : **les deux explications poussent
dans le meme sens sur cette mesure.**

### Ce qui est regional, et ce qui ne l'est pas

Le passage du nul B au nul C fait tomber l'enrichissement en pathogenes de 3,530 a 2,191 :
une part du regroupement tient a ce que pathogenes et benins occupent des regions
differentes, mais l'essentiel survit a l'echelle de 25 residus. Meme structure pour les
benins (0,205 puis 0,316).

**Les conflits font exception et c'est notable** : leur rapport vaut 1,238 sous le nul B
**et** 1,238 sous le nul C. Le desaccord entre soumetteurs n'a donc aucune structure
regionale, alors que les etiquettes pathogene et benin en ont une.

### Tableau 5 — controle a 2 etoiles et plus

| Classe | Observe | Attendu nul B | obs/att | Attendu nul C | obs/att |
|---|---:|---:|---:|---:|---:|
| pathogene | 71,72 % | 22,97 % | **3,123** | 37,86 % | **1,894** |
| benin | 0,71 % | 5,67 % | **0,126** | 2,96 % | **0,241** |
| VUS incertain | 27,54 % | 71,36 % | **0,386** | 59,17 % | **0,465** |
| VUS conflit | 0,01 % | 0,00 % | **19,594** | 0,00 % | **6,334** |
| VUS sans classement | 0,01 % | 0,00 % | **8,167** | 0,01 % | **2,295** |
| **VUS, toutes nuances** | 27,57 % | 71,36 % | **0,386** | 59,18 % | **0,466** |

Le controle a deux etoiles donne la meme image, en plus marque. Une mise en garde s'impose
toutefois : a ce niveau, la classe « VUS conflit » est **structurellement vide**, puisque
ClinVar attribue une seule etoile au statut *conflicting classifications*. Toute lecture
de cette ligne a deux etoiles serait un artefact du filtre.

---

## 5. Les signatures PM5, et pourquoi leur inversion ne conclut pas

PM5 n'est pas seulement une pression vers *pathogene* : c'est un **critere de preuve
gratuit**. Un faux-sens arrivant a un residu deja porteur d'un pathogene recoit un argument
*modere* qu'il n'aurait pas eu ailleurs, et devrait donc atteindre le meme verdict avec
**moins de preuve propre**. La contrainte biologique, elle, ne donne rien de gratuit.

### Tableau 6 — signatures PM5 : les pathogenes « seconds » reposent-ils sur moins de preuve ?

| Mesure | Pathogenes « seconds » | Pathogenes seuls | Rapport | IC 95 % | Seuil |
|---|---:|---:|---:|---:|---:|
| part de *Likely pathogenic* | 59,82 % | 73,93 % | **0,809** | [0,797 ; 0,821] | >= 1,20 |
| soumetteurs (mediane) | 2,0 | 1,0 | **2,000** | [2,000 ; 2,000] | <= 0,85 |
| part a >= 2 etoiles | 51,13 % | 35,45 % | **1,442** | [1,414 ; 1,471] | <= 0,90 |

Effectifs : 26 172 pathogenes « seconds » (un autre pathogene au meme residu) contre 31 692 pathogenes seuls.

**Les trois signatures sont rejetees, et toutes les trois inversees.** Les pathogenes
« seconds » ont une mediane de 2,0 soumetteurs contre 1,0, sont a deux etoiles ou plus
dans 51,13 % des cas contre 35,45 %, et sont plus fermement classes *Pathogenic* plutot
que *Likely pathogenic*.

Deux precisions, et elles vont toutes deux vers la prudence.

**Ce n'est pas trois resultats, c'est un seul.** Plus de soumetteurs signifie plus de
preuve, donc un classement plus ferme et un meilleur niveau de preuve : H3 et H5 decoulent
largement de H4. Les presenter comme trois confirmations independantes serait une faute.

**Cette inversion est exactement la direction du confondant declare** au pre-enregistrement :
les residus « chauds » attirent l'attention clinique. Le pre-enregistrement disait
qu'observer les signatures aurait ete *conservateur* ; la reciproque est fausse. **Ne pas
les observer ne refute pas PM5** — l'attention peut simplement masquer l'effet. Ce rapport
ne conclut donc rien de ce tableau, sinon que la voie par la quantite de preuve est
bouchee.

---

## 6. H7 — appariement sur l'attention

Une these ne s'asserte pas, elle se teste. On se restreint donc aux variants de **preuve
minimale** — exactement un soumetteur et exactement une etoile — ou l'attention clinique
est tenue a peu pres constante.

### Tableau 7 — H7 — l'association survit-elle a l'appariement sur l'attention ?

| Variants a preuve minimale (1 soumetteur, 1 etoile) | n | classes pathogenes | part |
|---|---:|---:|---:|
| un **autre** variant du meme residu est pathogene | 21 378 | 11 079 | 51,8243 % |
| aucun autre variant pathogene au meme residu | 463 466 | 6 112 | 1,3188 % |
| **rapport** | | | **39,298** |

IC 95 % [37,98 ; 40,65], bootstrap groupe par position sur 289 214 grappes. 1 788 872 variants sont a preuve minimale, 484 844 sont testables.

L'effet est massif : **51,8243 %** contre **1,3188 %**, un rapport de **39,298** dont
l'intervalle de confiance ne frole pas 1. **H7 est atteinte**, tres largement.

Conformement a la lecture decidee a l'aveugle en section 8 du pre-enregistrement, cela
**n'etablit pas PM5**. Le confondant « residu critique » demeure intact : un variant a
preuve minimale situe a un residu reellement critique a de bonnes raisons biologiques
d'etre delétère, independamment de toute regle de curation. Ce que H7 etablit, c'est que
l'association n'est pas un sous-produit de l'attention clinique — elle est presente la ou
la preuve est la plus mince, c'est-a-dire precisement la ou un critere gratuit serait
decisif. **La piste PM5 reste ouverte ; elle n'est pas confirmee.**

![H7 et symetrie](results/fig2_h7_et_symetrie.png)

---

## 7. Le regroupement est fortement asymetrique

PM5 n'a pas d'analogue benin : aucun critere ACMG ne dit « un faux-sens benin au meme
residu soutient benin ». Une contrainte biologique, elle, serait symetrique — un residu
tolerant tolere plusieurs substitutions.

### Tableau 8 — symetrie du regroupement — descriptif post-hoc

| Contraste | Avec voisin de la meme classe | Sans | Rapport | IC 95 % |
|---|---:|---:|---:|---:|
| etre pathogene, avec un pathogene au meme residu | 51,824 % | 1,319 % | **39,30** | [37,98 ; 40,65] |
| etre benin, avec un benin au meme residu | 11,339 % | 4,663 % | **2,43** | [2,33 ; 2,54] |

Asymetrie : le voisinage pathogene est **16,2 fois** plus predictif que le voisinage benin. Descriptif post-hoc, sans verdict (voir le rapport).

**Cette asymetrie ne discrimine pas**, et c'etait declare avant de la mesurer.
L'explication 2 la predit tout autant : l'etiquette benigne depend de la frequence du
variant, qui est une propriete de la **substitution** et non du **residu**. Un voisin
benin renseigne donc structurellement moins qu'un voisin pathogene, sans que PM5 ait a
intervenir. Mesure rapportee pour ce qu'elle vaut : une description de la structure, utile
a qui prendra la suite, et sans verdict.

---

## 8. Les conflits de classement — observation post-hoc

Non pre-enregistree, rapportee comme descriptive.

Aux positions porteuses d'un pathogene, la part de variants en **conflit de classement**
vaut 16,05 % contre 12,96 % attendus — un rapport de 1,238, et aucune des 10 000
permutations ne monte aussi haut.

L'interet de ce chiffre : une application **systematique** de PM5 devrait **reduire** le
desaccord entre soumetteurs a ces positions, puisque tous appliqueraient la meme regle au
meme voisinage. On observe l'inverse. Et comme note en section 4, cet enrichissement n'a
**aucune composante regionale** — le rapport est identique sous les deux nuls — alors que
les etiquettes pathogene et benin en ont une.

**Confondant non controle** : plus de soumetteurs offre mecaniquement plus d'occasions de
diverger, et les positions porteuses d'un pathogene en ont plus. L'observation est
suggestive et rien de plus. Elle merite d'etre reprise avec un appariement sur le nombre
de soumetteurs, ce qui n'est pas fait ici.

---

## 9. Verdicts pre-enregistres de la phase 1

### Tableau 9 — verdicts pre-enregistres (niveau primaire : 1 etoile et plus)

| # | Hypothese | Seuil | Mesure | Verdict |
|---|---|---:|---:|---|
| **H1** | les autres substitutions restent VUS (contrainte) | >= 1,05 | **0,672** | **rejetee** |
| **H2** | enrichissement en pathogenes — *declare non discriminant* | >= 1,50 | **3,530** | atteinte |
| **H3** | PM5 : classement moins ferme | >= 1,20 | **0,809** | **rejetee** |
| **H4** | PM5 : moins de preuve propre | <= 0,85 | **2,000** | **rejetee** |
| **H5** | PM5 : niveau de preuve plus bas | <= 0,90 | **1,442** | **rejetee** |
| **H6** | H1 n'est pas un effet regional | >= 1,05 | **0,724** | **rejetee** |
| **H7** | l'association survit a l'appariement sur l'attention | >= 1,50 | **39,298** | atteinte |

Deux atteintes, cinq rejetees. Le pre-enregistrement prevoyait quatre issues possibles.
Celle qui survient est la quatrieme, enoncee ainsi avant tout calcul :

> « aucun des deux [groupes] : ces donnees ne separent pas les explications ; le rapport
> dira pourquoi et ce qu'il faudrait »

Ni le groupe « contrainte » (H1, H6) ni le groupe « PM5 » (H3, H4, H5) n'est atteint.
Aucun seuil n'a ete deplace apres coup ; `git log` date le pre-enregistrement et
l'amendement avant les calculs correspondants.

---

## 10. Pourquoi aucune statistique conditionnee a la position ne peut trancher

C'est le resultat de ce rapport, et il a ete annonce en amendement avant d'etre verifie.

Toute mesure de cette phase conditionne sur « la position porte un pathogene ». Or ce
conditionnement est un **proxy de « le residu est fonctionnellement critique »**, et les
deux explications passent par cette meme variable :

- PM5 y passe **par la regle** : la presence d'un pathogene declenche le critere ;
- la contrainte y passe **par la biologie** : un residu critique rend delétères les
  substitutions qui s'y produisent.

Raffiner la statistique ne defait pas le conditionnement. Ce rapport en a essaye trois
formes — composition des etiquettes, quantite de preuve, appariement sur l'attention — et
les trois butent au meme endroit. H7 le montre de la facon la plus nette : l'association
est **reelle, massive et robuste**, et reste **inexploitable** pour departager, parce que
les deux explications la predisent.

Deux choses seulement echappent au conditionnement.

**Le temps.** PM5 exige que l'autre pathogene soit **deja connu** au moment du classement ;
la contrainte biologique est indifferente a l'ordre d'arrivee. Une position qui devient
mixte, ou cesse de l'etre, a mesure que les soumissions arrivent, separerait les deux. Cela
demande les **archives datees de ClinVar**. C'est le discriminant le plus propre.

**La frequence allelique.** La contrainte fait une prediction quantitative — les VUS des
positions porteuses de pathogenes doivent etre rares ou absents en population, les benins
des positions mixtes doivent etre frequents — et **PM5 n'en fait aucune**. C'est le seul
discriminant accessible sans archives.

La phase 2 n'est donc pas un complement de confort : c'est la seule suite qui puisse
conclure.

---

## 11. Phase 2 — les frequences alleliques

### Pourquoi celle-ci echappe au piege

La frequence allelique est **mesuree dans la population generale, hors du circuit de
curation** : c'est une observation sur des gens, pas une etiquette produite par la grille
ACMG. C'est ce qui la sauve du confondant de la section 10.

**Nuance a poser tout de suite**, parce qu'elle est reelle : la frequence n'est pas *par
nature* exterieure a la grille. Les criteres **BA1 et BS1** l'y font entrer directement
pour le **benin** — un variant frequent est classe benin *parce qu'il* est frequent. Elle
reste exterieure pour les **VUS** et les **pathogenes**, qui ne sont pas classes par
frequence, et le test ci-dessous ne porte que sur des VUS. Mais il serait faux de
presenter la frequence comme une variable independante par nature.

**La prediction, figee avant tout calcul** ([`QUESTION.md`](QUESTION.md) section 9) : sous
l'explication 2, les VUS des residus porteurs d'un pathogene sont **systematiquement plus
rares** que les VUS des autres residus, a profondeur d'annotation appariee. Sous
l'explication 1, PM5 reclasse sans jamais regarder la frequence et ne predit **rien** ici.
La dissymetrie est voulue : ce test peut etayer l'explication 2, jamais l'explication 1.

### La source

Le VCF de ClinVar, `clinvar_20261215.vcf.gz`, **de la meme version** que le
`variant_summary.txt.gz` des analyses 01 a 03 — la date est celle de l'en-tete gzip du
fichier tabulaire. Il n'y a donc aucun decalage de version et les `VariationID` se
correspondent exactement. Le MD5 est verifie contre celui publie par le NCBI. **Le VCF ne
sert qu'aux champs de frequence** : aucune classification n'en est relue.

### Tableau 10 — couverture de la source et taux d'absence (phase 2)

| Classe | Variants | Portent une frequence rapportee |
|---|---:|---:|
| pathogene | 57 864 | 11,38 % |
| benin | 128 475 | 53,50 % |
| VUS incertain | 1 978 822 | 20,36 % |
| VUS conflit | 112 775 | 59,51 % |
| VUS sans classement | 1 | 0,00 % |
| **ensemble** | 2 277 937 | **23,94 %** |

Sur les 630 285 VUS testables, **18,40 %** portent une frequence : H10 est atteinte, la source suffit.

| Taux d'absence, rapporte a part | Groupe A (residu porteur d'un pathogene) | Groupe B |
|---|---:|---:|
| sans frequence rapportee | 90,28 % | 81,39 % |

**H10 est atteinte** : 18,40 % des VUS testables portent une frequence, au-dessus du
plancher de 10 % sous lequel la source aurait ete declaree insuffisante. Pas besoin de
dbNSFP ni de gnomAD pour cette question.

Le tableau contient au passage une confirmation directe de la nuance ci-dessus : les
benins portent une frequence dans **53,50 %** des cas contre **11,38 %** pour les
pathogenes. C'est le mecanisme BA1/BS1 rendu visible — on classe benin ce dont on connait
la frequence.

### Absence et rarete, comptees separement

Les VUS du groupe A sont plus souvent **absents** des cohortes (90,28 % contre 81,39 %).
Conformement au pre-enregistrement, cette absence est rapportee a part et **n'est jamais
utilisee comme preuve de rarete** : un variant peut manquer par defaut de couverture de
sequencage.

Elle a en revanche une consequence qu'il faut enoncer, et qui avait ete declaree d'avance :
si le groupe A est reellement plus rare, ses variants les plus rares sont aussi les plus
souvent absents, donc les plus souvent **ecartes du test**. Le biais joue vers l'absence
d'effet, et la mesure qui suit est donc **conservatrice**.

### Tableau 11 — frequences par strate de profondeur (phase 2)

| Profondeur de la position | n groupe A | mediane A | n groupe B | mediane B |
|---|---:|---:|---:|---:|
| 2 variants | 737 | 2e-05 | 90 564 | 6e-05 |
| 3 variants | 452 | 2e-05 | 18 519 | 4e-05 |
| 4 variants | 169 | 2e-05 | 4 286 | 2e-05 |
| 5-6 variants | 75 | 2e-05 | 1 181 | 2e-05 |

Strate ecartee : 7+ variants, aucun variant du groupe A n'y porte de frequence. 115 983 variants a frequence sont retenus sur 115 988.

### Tableau 12 — verdicts de la phase 2

| # | Mesure | Seuil | Valeur | IC 95 % | Verdict |
|---|---|---:|---:|---:|---|
| **H10** | part des VUS portant une frequence | >= 0,10 | **0,1840** | — | atteinte |
| **H8** | P(un VUS du groupe A est plus rare qu'un du groupe B), intra-strate | >= 0,60 | **0,5825** | [0,5650 ; 0,6003] | **non tranchee** (l'IC franchit le seuil) |
| **H9** | rapport des medianes A / B | <= 0,50 | **0,3760** | [0,3305 ; 0,5527] | **non tranchee** (l'IC depasse le seuil) |

---

## 12. Ce que la phase 2 etablit, et ce qu'elle laisse ouvert

> **Correction.** Cette section rendait d'abord un verdict sur chaque hypothese — « H8 est
> rejetee », « H9 est atteinte » — **sur la seule estimation ponctuelle, alors que les deux
> intervalles chevauchent leur seuil**. Une relecture adverse l'a releve ; le point
> est juste, et la formulation est corrigee ci-dessous. **Ni H8 ni H9 n'est tranchee**,
> meme si cela vide la section de son contenu positif.

**H8 n'est pas tranchee.** La probabilite qu'un VUS du groupe A soit plus rare qu'un VUS du
groupe B vaut **0,5825**, avec un intervalle de confiance de [0,5650 ; 0,6003]. Cet
intervalle **exclut 0,50** — l'effet predit par l'explication 2 est donc bien present et
dans le bon sens — mais sa borne haute **atteint 0,6003**, c'est-a-dire le seuil
pre-enregistre lui-meme. Ces donnees ne permettent donc pas de dire si l'amplitude atteint
ou non le seuil de 0,60.

*La version d'origine insistait sur l'exclusion de 0,50 sans dire que l'intervalle n'excluait
pas 0,60 — alors que 0,60, et non 0,50, etait le seuil de l'hypothese. L'omission etait
asymetrique et allait dans le sens du recit.*

**H9 n'est pas tranchee non plus.** Le rapport des medianes vaut 0,3760, sous le seuil de
0,50 ; mais son intervalle [0,3305 ; 0,5527] **depasse ce seuil par le haut**. Le verdict
« atteinte » reposait sur le point, pas sur l'intervalle. Et il faut de toute facon la lire
avec mefiance, pour une raison mesurable. Les trois cohortes
(ESP, ExAC, 1000 Genomes) rapportent leurs frequences sur tres peu de valeurs distinctes :
242 valeurs pour 91 301 variants dans la strate de profondeur 2, dont 23,22 % concentres
sur la seule valeur 1e-05. Avec autant d'ex aequo, une mediane est un instrument grossier,
et le tableau 11 le montre : les medianes des deux groupes sont **egales** des la
profondeur 4.

**H8 traite les ex aequo explicitement**, en leur attribuant un demi-point ; H9 non. La
statistique la plus robuste est donc H8 — celle dont la borne haute **franchit son seuil de
tres peu**, 0,6003 contre 0,60, c'est-a-dire de trois dix-milliemes.

*(Correction du 2026-12-22 : cette phrase disait « atteint tout juste son seuil **sans le
franchir** », ce que `test_frequence.json` dement — la borne haute vaut 0,6003 pour un
seuil de 0,60. Le tableau 12 du meme rapport ecrit « l'IC atteint le seuil », et un autre
passage « sa borne haute atteint 0,6003, c'est-a-dire le seuil pre-enregistre lui-meme » :
trois formulations du meme fait, dont la plus favorable au recit etait la seule a figurer
dans la conclusion. Le verdict « non tranchee » ne change pas pour autant : un depassement
de trois dix-milliemes ne tranche rien non plus.)*

Le pre-enregistrement avait prevu une lecture proche, pour le cas ou les deux hypotheses se
separeraient :

> « H8 atteinte, H9 non (ou l'inverse) : effet present mais d'amplitude discutable ;
> rapporte comme tel, sans trancher »

Le cas survenu est different — **aucune des deux n'est tranchee** — mais la consigne
« rapporte comme tel, sans trancher » s'y applique a plus forte raison. Ce qui subsiste,
et qui ne depend d'aucun des deux seuils, est l'exclusion de 0,50 par l'IC de H8 : **un
effet de direction etablie et d'amplitude indeterminee**.

**Ce que la phase 2 apporte malgre tout.** C'est la premiere mesure de tout ce travail qui
**pouvait** departager les deux explications, et elle penche — faiblement, mais dans une
direction que PM5 ne predit pas. L'explication 2 obtient son premier appui reel. Compte
tenu du biais conservateur etabli plus haut, l'effet vrai est vraisemblablement plus grand
que 0,5825 ; de combien, ces donnees ne le disent pas, et ce rapport ne l'estimera pas.

**Ce qu'elle n'apporte pas.** Elle ne dit rien de PM5, qui ne predit rien ici : PM5 n'est
ni confirme ni exclu. Les deux mecanismes restent non separes, et aucune des deux
explications n'est eliminee.

---

## 13. Limites

- **Les cohortes de frequence sont anciennes et petites.** ESP, ExAC et 1000 Genomes
  rapportent sur peu de valeurs distinctes, d'ou les ex aequo massifs decrits en section 12.
  gnomAD donnerait une bien meilleure resolution et plus de puissance sur exactement la
  meme question.
- **81,60 % des VUS testables n'ont aucune frequence rapportee** et ne sont donc pas
  testes. Le resultat de la phase 2 porte sur une minorite, et une minorite non tiree au
  hasard.
- **Deux regles de calcul ont ete fixees a l'ecriture des scripts**, avant d'avoir regarde
  la moindre distribution, mais apres le pre-enregistrement qui ne les precisait pas : la
  frequence retenue est le **maximum** des trois cohortes, et les rapports de medianes sont
  mis en commun par **moyenne geometrique ponderee** par la taille des strates. Les trois
  cohortes sont conservees separement dans `results/` pour qui voudrait verifier.
- **Une seule version de ClinVar**, la meme que les analyses 01 et 02. Aucune tendance
  temporelle n'est mesurable et aucune n'est suggeree.
- **Le texte des criteres ACMG n'a pas ete relu.** Que PM5, critere *modere*, produise plus
  souvent *Likely pathogenic* que *Pathogenic* est une lecture des regles de combinaison,
  declaree comme hypothese de travail au pre-enregistrement et non verifiee contre la
  source. Si elle est fausse, H3 perd son sens — mais H4 et H5 tiennent sans elle.
- **`variant_summary.txt.gz` ne dit pas quels criteres ACMG ont ete invoques.** On ne peut
  donc jamais verifier directement si PM5 a servi. Tout ce rapport raisonne sur des traces
  indirectes.
- **Le confondant « residu critique » n'est jamais leve**, seulement circonscrit.
- **Le confondant « nombre de soumetteurs »** n'est pas controle pour l'observation sur les
  conflits.
- **Isoformes et symboles de genes** : memes reserves qu'en analyse 02, une seule sequence
  canonique par symbole.
- Aucune conclusion clinique, aucune interpretation d'un variant particulier.

---

## 14. Suite

**Le test temporel — recommande, et rien n'en est entame.** C'est vraisemblablement le
discriminant le plus propre des deux. Si PM5 est le moteur, une position qui acquiert un
pathogene doit voir les soumissions **ulterieures** au meme residu pencher vers pathogene :
une **asymetrie temporelle dirigee**. L'explication 2 ne predit rien de tel, la frequence
d'un variant ne changeant pas d'une version de ClinVar a l'autre. Les archives de versions
sont publiques sur le FTP du NCBI — le repertoire `vcf_GRCh38/archive_2.0/` a ete
consulte pour choisir la version de la phase 2 — et quelques instantanes annuels
suffiraient.

C'est une **extension de perimetre**, donc un arbitrage qui revient a Kevin. Rien n'en est
entame.

**Reprendre la phase 2 sur gnomAD.** Meme question, meme prediction, mais avec une
resolution de frequence qui rendrait H9 interpretable et donnerait a H8 la puissance qui
lui manque. C'est la suite la moins couteuse.

**Reprendre l'observation sur les conflits** (section 8) avec un appariement sur le nombre
de soumetteurs, qui est le confondant non controle.

---

## Reproduire

Depuis `analyse-03-pm5-contre-frequence/`, avec l'environnement de l'analyse 01 :

```powershell
.\run_all.ps1
```

```bash
./run_all.sh
```

Environ une heure et demie, dont quarante minutes de permutations sur 2,3 millions de
variants. Aucun GPU. Le script reutilise le ClinVar des analyses 01 et 02 et **s'arrete**
si son MD5 a change ; la phase 2 telecharge le VCF de la **meme** version et **s'arrete**
si son MD5 ne correspond pas a celui publie par le NCBI. Seeds fixes a 0.

`scripts/10_verifie_rapport03.py` exige, depuis le 2026-12-23, la **provenance** de chaque
nombre publie et non plus sa simple appartenance a `results/*.json` : `09_tables03.py` le
rattache a la cle dont il est la mise en forme, et le verificateur reparcourt cette cle,
relit la valeur et refait la mise en forme au lieu de croire le manifeste. **Il verifie
donc qu'un nombre vient de cette cle-la, jamais qu'elle designe la bonne grandeur pour la
phrase qui l'entoure.** Son controle negatif perturbe un chiffre tire au hasard, sous graine fixe, de chaque
nombre reel et exige qu'au moins 75 % des coquilles soient rejetees — un verificateur
qui accepte tout ne verifie rien.

| Fichier | Contenu |
|---|---|
| `results/census03.json` | recensement par classe et par niveau de preuve |
| `results/filtering03.json` | journal de filtrage et libelles rencontres |
| `results/composition.json` | composition observee, signatures H3 a H5 |
| `results/nulls03.json` | attendus sous nuls B et C |
| `results/pvaleurs.json` | p-valeurs des deux cotes, par classe |
| `results/h7_appariement.json` | H7 |
| `results/symetrie.json` | symetrie du regroupement |
| `results/frequences_provenance.json` | URL, MD5 et couverture du VCF de ClinVar |
| `results/test_frequence.json` | H8, H9, H10, strates et ex aequo |
| `results/sims_*.npy` | les 10 000 tirages bruts de chaque nul |
| `results/tables03.md` | les tableaux de ce rapport, generes |
