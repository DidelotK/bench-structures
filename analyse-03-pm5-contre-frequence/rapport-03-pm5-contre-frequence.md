# Rapport 03 — PM5 ou frequence ? Ce que ClinVar seul ne peut pas dire

**Date : 2026-12-19.** Pre-enregistrement : [`QUESTION.md`](QUESTION.md), commite avant
tout calcul resolu par position, amende (section 8) avant le calcul de H7.
Phase 1 : aucun modele, aucun GPU, aucune donnee nouvelle. Le fichier est celui des
analyses 01 et 02, MD5 verifie par script.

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

**La conclusion est structurelle et c'est le resultat du rapport** : aucune statistique
conditionnee a « la position porte un pathogene » ne peut separer les deux explications,
parce que ce conditionnement est un proxy de « le residu est critique » et que les deux
explications passent par cette meme variable. Deux choses seulement y echappent — le temps
et la frequence allelique. Ni l'une ni l'autre n'est dans cette phase.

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

| Classe | Observe | Attendu nul B | obs/att | p | Attendu nul C (25 residus) | obs/att | p |
|---|---:|---:|---:|---:|---:|---:|---:|
| pathogene | 42,89 % | 12,15 % | **3,530** | 0,0001 | 19,58 % | **2,191** | 0,0001 |
| benin | 0,84 % | 4,11 % | **0,205** | 0,0001 | 2,67 % | **0,316** | 0,0001 |
| VUS incertain | 40,22 % | 70,78 % | **0,568** | 0,0001 | 64,79 % | **0,621** | 0,0001 |
| VUS conflit | 16,05 % | 12,96 % | **1,238** | 0,0001 | 12,96 % | **1,238** | 0,0001 |
| VUS sans classement | 0,00 % | 0,00 % | **11,814** | 0,0001 | 0,00 % | **2,565** | 0,0001 |
| **VUS, toutes nuances** | 56,26 % | 83,74 % | **0,672** | 0,0001 | 77,75 % | **0,724** | 0,0001 |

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

![observe contre attendu, par classe](results/fig1_observe_vs_attendu03.png)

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

## 9. Verdicts pre-enregistres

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

## 11. Limites

- **Phase 1 seule.** Les frequences alleliques ne sont pas mesurees ici. La prediction
  centrale de l'explication 2 reste **non testee**.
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

## 12. Suite

**Phase 2, decidee mais non engagee.** Mesurer les frequences alleliques, par la source la
plus legere qui suffise : d'abord le VCF de ClinVar lui-meme et ses champs `AF_ESP`,
`AF_EXAC`, `AF_TGP` ; si la couverture est insuffisante, dbNSFP ou l'API GraphQL de gnomAD
en requetes ciblees. Les seuils seront ajoutes en amendement date **avant** le calcul.

Deux pieges y sont deja declares : **absence n'est pas rarete** — un variant sans frequence
rapportee peut l'etre par defaut de couverture de sequencage, et les deux cas seront
comptes separement — et la categorie VUS restera **decomposee**, jamais aggregee.

**Au-dela**, le test temporel sur les archives datees de ClinVar reste le discriminant le
plus propre, et le plus lourd.

---

## Reproduire

Depuis `analyse-03-pm5-contre-frequence/`, avec l'environnement de l'analyse 01 :

```powershell
.\run_all.ps1
```

```bash
./run_all.sh
```

Environ une heure, dont quarante minutes de permutations sur 2,3 millions de variants.
Aucun GPU. Le script reutilise le ClinVar des analyses 01 et 02 et **s'arrete** si son MD5
a change. Seeds fixes a 0.

`scripts/08_verifie_rapport03.py` reverifie que chaque nombre de ce rapport se retrouve
dans `results/*.json`, et embarque son propre controle negatif.

| Fichier | Contenu |
|---|---|
| `results/census03.json` | recensement par classe et par niveau de preuve |
| `results/filtering03.json` | journal de filtrage et libelles rencontres |
| `results/composition.json` | composition observee, signatures H3 a H5 |
| `results/nulls03.json` | attendus sous nuls B et C |
| `results/pvaleurs.json` | p-valeurs des deux cotes, par classe |
| `results/h7_appariement.json` | H7 |
| `results/symetrie.json` | symetrie du regroupement |
| `results/sims_*.npy` | les 10 000 tirages bruts de chaque nul |
| `results/tables03.md` | les tableaux de ce rapport, generes |
