# Rapport 02 — Pourquoi les positions mixtes sont-elles si rares dans ClinVar ?

**Date : 2026-12-19.** Pre-enregistrement : [`QUESTION.md`](QUESTION.md), commite avant tout
comptage, amende (section 8) avant le calcul du nul C.
Analyse **sans modele et sans GPU** : du comptage et des permutations sur un fichier
tabulaire public. C'est ce qui fait sa valeur — aucun resultat ici ne peut etre l'artefact
d'un predicteur.

---

## Resume

L'analyse 01 avait observe que, sur 14 genes du cancer, seules **12 positions proteiques
sur 1 425** portent a la fois un faux-sens pathogene et un faux-sens benin. Ce rapport
etend le recensement a **ClinVar entier** et, surtout, le compare a ce qu'on attendrait
« par hasard » — ce qui demande de dire lequel.

Trois resultats, dans l'ordre de ce qu'ils coutent a croire :

1. **La rarete n'est pas un artefact d'echantillonnage.** Si l'on repartissait les memes
   variants au hasard sur les memes proteines, on attendrait environ **six fois plus** de
   positions mixtes qu'on n'en observe. L'hypothese pre-enregistree H1 — « la rarete est
   mecanique » — est **rejetee**.
2. **A profondeur d'annotation identique, le deficit est massif.** En gardant exactement
   les positions etudiees et le nombre de variants par position, et en ne permutant que les
   etiquettes, on attendrait **environ vingt fois plus** de positions mixtes. Aucune des
   10 000 permutations n'approche l'observe. H2 et H3 sont **atteintes**.
3. **Le regroupement opere jusqu'a l'echelle du residu.** En confinant la permutation a des
   fenetres de 5 residus, le deficit diminue beaucoup mais **ne disparait pas** : meme entre
   voisins immediats, les deux classes evitent de se poser sur le meme acide amine.

**Ce que ce rapport ne tranche pas**, et c'est le point le plus important : deux
explications tres differentes predisent exactement ce motif, et ClinVar seul ne permet pas
de les separer. Voir la section 6. Toute lecture de ces chiffres comme une preuve de
circularite de curation serait une surinterpretation.

---

## 1. Ce qui est compte, et ce que cela veut dire

Pour Kevin, qui est developpeur : les quelques notions de biologie necessaires, et rien de
plus.

Une **proteine** est une chaine d'acides amines ; chaque maillon est une **position** (ou
residu), numerotee de 1 a la longueur de la proteine. Un **variant faux-sens** remplace un
maillon par un autre — a une position donnee, une arginine peut
ceder la place a un tryptophane, a une glutamine, ou a l'un des dix-sept autres acides
amines — 19 substitutions sont possibles.

**ClinVar** est le registre public ou les laboratoires d'analyse genetique deposent leurs
classements de variants : *pathogene*, *benin*, ou *de signification incertaine* (VUS).
Chaque soumission porte un **niveau de preuve** en etoiles, de 0 (aucun critere fourni) a 4
(recommandation de pratique clinique).

Une position est dite **mixte** quand elle porte a la fois au moins un faux-sens classe
pathogene et au moins un faux-sens classe benin. Ces positions sont les seules ou l'on
puisse poser la question *ce changement-ci est-il delétère ?* plutot que *cette position
est-elle importante ?* : ailleurs, connaitre la position suffit a deviner l'etiquette, et
tout predicteur peut obtenir un bon score sans rien savoir des substitutions.

C'est pour cette raison que leur nombre est la grandeur interessante. **Mais une fraction
seule ne veut rien dire** : une proteine de 3 418 residus sur laquelle 315 variants ont ete
etiquetes produira peu de collisions, quelle que soit la facon dont les etiquettes sont
attribuees. Il faut un attendu.

### Pourquoi « au hasard » demande d'etre precise

Deux lectures de « au hasard » menent a des conclusions opposees, et les confondre serait
l'erreur centrale de ce travail. Le pre-enregistrement en a donc fixe deux, plus une
troisieme ajoutee en amendement :

| Nul | Ce qu'il garde fixe | Ce qu'il teste |
|---|---|---|
| **A** | la longueur de la proteine, le nombre de pathogenes et de benins | la rarete est-elle la consequence mecanique de proteines longues faiblement echantillonnees ? |
| **B** | en plus : **quelles** positions sont etudiees, et **combien de fois** chacune | a profondeur d'annotation identique, les etiquettes se regroupent-elles par position ? |
| **C** | en plus : la composition locale en etiquettes, a l'echelle de W residus | a quelle **echelle spatiale** ce regroupement opere-t-il ? |

Le nul A a une forme close, verifiee par simulation. Les nuls B et C sont des tests de
permutation.

---

## 2. Le recensement

Source : le **meme** `variant_summary.txt.gz` que l'analyse 01, MD5
`2695614285848a7e59f03cce90280fc3`, verifie par script et non retelecharge — ClinVar est un
fichier vivant, et en prendre une version plus recente romprait la comparabilite. Longueurs
de proteines : proteome humain UniProt *reviewed* (Swiss-Prot), telecharge par script.

### Tableau 1 — recensement

| Niveau de preuve | Genes | Variants | Pathogenes | Benins | Positions etiquetees | Positions mixtes | Fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus | 14 762 | 187 049 | 58 188 | 128 861 | 167 622 | **302** | 0,180 % |
| 2 etoiles et plus | 7 068 | 62 666 | 24 655 | 38 011 | 56 623 | **52** | 0,092 % |
| 3 etoiles et plus | 127 | 4 703 | 3 319 | 1 384 | 3 782 | **15** | 0,397 % |

Le niveau primaire, fixe a l'avance, est **2 etoiles et plus**, pour rester comparable a
l'analyse 01.

Deux choses a noter dans ce tableau. D'abord, les benins sont **plus nombreux** que les
pathogenes a 1 et 2 etoiles, et moins nombreux a 3 et plus — les panels d'experts se
constituent autour de genes de maladie, ou l'enjeu est pathogene. Ensuite, la fraction de
positions mixtes ne diminue pas quand on resserre la preuve : elle est **plus elevee** a
3 etoiles qu'a 1 etoile. On y revient en section 7.

### Tableau 2 — journal de filtrage (toutes lignes de ClinVar)

| Etape | Lignes |
|---|---:|
| lignes lues dans variant_summary.txt.gz | 9 364 263 |
| assemblage different de GRCh38 | 4 715 923 |
| type different de single nucleotide variant | 352 499 |
| pas de notation p.Xaa###Yaa | 1 618 668 |
| non-sens, synonyme ou codon stop | 101 459 |
| **faux-sens identifies** | 2 575 714 |
| niveau de preuve exclu (0 etoile ou conflicting) | 222 550 |
| classification ambigue (P et B melanges) | 2 |
| ni pathogene ni benin (VUS, reponse au traitement...) | 2 149 409 |
| symbole de gene absent de Swiss-Prot | 1 414 |
| position au-dela de la sequence canonique | 844 |
| residu sauvage discordant avec UniProt | 12 931 |
| **retenus avant deduplication** | 188 564 |
| doublons fusionnes (meme substitution) | 1 515 |
| **variants faux-sens uniques retenus** | 187 049 |

La moitie des lignes de ClinVar (50,4 %) est ecartee des la premiere etape parce qu'elles
decrivent le meme variant sur l'assemblage GRCh37. Parmi les faux-sens identifies, la grande
majorite des rejets est le fait des **VUS** : 2 149 409 lignes ni pathogenes ni benignes.
C'est le fond du probleme de tout benchmark sur ClinVar, et pas une particularite de ce
travail.

### 2.1 Verification croisee contre l'analyse 01

Avant d'interpreter quoi que ce soit, il faut verifier que ce pipeline retrouve l'analyse
precedente. Il part pourtant d'une autre source de longueurs proteiques et d'un autre code.

### Tableau 3 — verification croisee contre l'analyse 01

| Grandeur, sur le panel de 14 genes a >= 2 etoiles | Analyse 01 | Analyse 02 |
|---|---:|---:|
| variants etiquetes | 2 002 | 2 002 |
| positions etiquetees | 1 425 | 1 425 |
| positions mixtes | 12 | 12 |

Les deux pipelines sont independants : l'analyse 01 part d'accessions UniProt figees gene par gene, l'analyse 02 du proteome Swiss-Prot entier (20 429 entrees, regle de la sequence la plus longue). Ils tombent sur les memes 12 positions mixtes.

### Tableau 4 — detail des genes du panel de l'analyse 01

| Gene | Longueur (aa) | Pathogenes | Benins | Positions etiquetees | Positions mixtes |
|---|---:|---:|---:|---:|---:|
| APC | 2 843 | 14 | 42 | 51 | 0 |
| ATM | 3 056 | 73 | 33 | 94 | 0 |
| BRCA1 | 1 863 | 158 | 185 | 246 | 3 |
| BRCA2 | 3 418 | 99 | 216 | 273 | 0 |
| CDH1 | 882 | 15 | 76 | 80 | 0 |
| KRAS | 189 | 35 | 0 | 21 | 0 |
| MLH1 | 756 | 138 | 32 | 113 | 2 |
| MSH2 | 934 | 116 | 59 | 129 | 0 |
| PIK3CA | 1 068 | 49 | 3 | 39 | 0 |
| PTEN | 403 | 187 | 6 | 102 | 0 |
| RB1 | 928 | 17 | 34 | 48 | 0 |
| STK11 | 433 | 21 | 2 | 17 | 0 |
| TP53 | 393 | 205 | 75 | 150 | 6 |
| VHL | 213 | 104 | 8 | 62 | 1 |
| **total** | — | — | — | **1 425** | **12** |

Les trois grandeurs coincident exactement. Les 12 positions mixtes de l'analyse 01 se
repartissent sur quatre genes seulement : TP53, BRCA1, MLH1, VHL. Dix genes du panel sur
quatorze n'en ont aucune.

---

## 3. Nul A — la rarete n'est pas mecanique

Si l'on reprend les memes variants et qu'on les repartit **uniformement au hasard** sur les
memes proteines, combien de positions mixtes attend-on ?

La forme close est
`E = L * [1 - (1 - 1/L)^n_p] * [1 - (1 - 1/L)^n_b]`, sommee sur les genes. Elle a ete
verifiee par simulation independante (10 000 tirages, seed 0) : l'ecart entre formule et
simulation est de **0,06 %** au niveau primaire. L'algebre est juste.

### Tableau 5 — observe contre attendu, nuls A et B

| Niveau | Observe | Attendu nul A | obs/att A | Attendu nul B | obs/att B | p (nul B) |
|---|---:|---:|---:|---:|---:|---:|
| 1 etoile et plus | 302 | 1 548,6 | **0,195** | 3 566,2 | **0,085** | 0,0001 |
| 2 etoiles et plus | 52 | 311,2 | **0,167** | 1 086,6 | **0,048** | 0,0001 |
| 3 etoiles et plus | 15 | 58,2 | **0,258** | 171,4 | **0,087** | 0,0001 |

Au niveau primaire, on attend **311,2** positions mixtes et on en observe **52**, soit un
rapport de **0,167**. Le seuil pre-enregistre de H1 etait 0,90. **H1 est rejetee**, et pas
de peu : l'echantillonnage epars de proteines longues n'explique qu'une petite part de la
rarete.

Un detail du nul A merite d'etre releve, parce qu'il annonce la suite. Sous placement
aleatoire, les 62 666 variants du niveau primaire se repartiraient sur **60 724,6**
positions distinctes ; dans ClinVar ils n'en occupent que **56 623**. Les variants etiquetes
s'empilent donc sur les memes positions **plus** qu'au hasard. Ce n'est pas surprenant —
on reseque les residus deja suspects — mais cela veut dire que le nul A est trop
indulgent : il sous-estime les occasions de collision. D'ou le nul B.

---

## 4. Nul B — a profondeur d'annotation identique, le deficit est massif

Le nul B garde **exactement** les variants etiquetes, leurs positions, et le nombre de
variants par position ; il ne permute que les etiquettes pathogene/benin a l'interieur de
chaque gene, en preservant les effectifs de chaque classe. Il conditionne donc sur
l'ascertainment — quelles positions ont ete etudiees, et combien de fois — et ne laisse
subsister que l'association entre position et etiquette.

Au niveau primaire, le calcul ne porte que sur les **797 genes** qui portent les deux
classes et ont au moins une position a plusieurs variants : ailleurs, aucune permutation ne
peut produire une position mixte. Les ecarter est exact, pas une approximation, et le script
verifie que les 52 positions mixtes observees sont toutes dans le perimetre retenu.

Resultat : on attend **1 086,6 ± 22,5** positions mixtes, on en observe **52**. Rapport
**0,048**. Les 10 000 permutations donnent un intervalle de **1 042** a **1 132** ; **aucune
n'atteint l'observe**, d'ou p = 0,0001, la valeur plancher pour 10 000 tirages.

Le seuil pre-enregistre de H2 etait 0,80 et celui de H3 p < 0,01. **H2 et H3 sont
atteintes**, tres largement.

Noter que le nul B attend **plus** de positions mixtes que le nul A (1 086,6 contre 311,2),
alors qu'il est plus contraint. La raison est celle de la section precedente : en gardant
l'empilement reel des variants sur les positions, on garde aussi les occasions reelles de
collision, qui sont nombreuses. Le nul B est le nul exigeant.

![observe contre attendu sous les trois nuls](results/fig2_observe_vs_attendu.png)

---

## 5. Nul C — a quelle echelle le regroupement opere-t-il ?

**C'est ici que le rapport pourrait deraper, et c'est pourquoi cette etape a ete declaree
avant d'etre calculee** ([`QUESTION.md`](QUESTION.md) section 8).

Le nul B permute les etiquettes sur **tout le gene**. Or pathogenes et benins n'occupent
pas les memes regions d'une proteine : les pathogenes se concentrent dans les domaines
fonctionnels, tandis qu'une grande partie des benins vient de la frequence allelique en
population et se repartit ailleurs. Une segregation purement **regionale** — pathogenes dans
le domaine de liaison, benins au dehors — suffirait donc a produire tout le deficit du nul
B, **sans aucun regroupement au residu pres**. Conclure a une contagion d'etiquette sur le
seul nul B serait une erreur.

Le nul C est la meme permutation, mais confinee a des **fenetres de W residus** : les
etiquettes ne circulent qu'entre variants proches. Une position porteuse de plusieurs
variants tombe toujours entierement dans une seule fenetre, donc les positions testees sont
exactement les memes qu'en B.

### Tableau 6 — nul C, echelle de permutation (niveau 2 etoiles et plus)

| Echelle W | Bins actifs | Variants permutes | Attendu | Ecart-type | obs/att | p |
|---|---:|---:|---:|---:|---:|---:|
| 5 residus | 167 | 635 | 117,3 | 5,64 | **0,443** | 0,0001 |
| 10 residus | 269 | 1 298 | 182,6 | 7,40 | **0,285** | 0,0001 |
| 25 residus | 504 | 3 281 | 323,8 | 10,74 | **0,161** | 0,0001 |
| 50 residus | 729 | 6 366 | 482,0 | 13,61 | **0,108** | 0,0001 |
| 100 residus | 936 | 11 137 | 673,9 | 16,69 | **0,077** | 0,0001 |
| 200 residus | 998 | 16 811 | 848,6 | 19,09 | **0,061** | 0,0001 |
| 500 residus | 959 | 24 630 | 1 019,5 | 21,50 | **0,051** | 0,0001 |
| gene entier (= nul B) | — | — | 1 086,6 | — | **0,048** | 0,0001 |

![echelle du deficit](results/fig1_nul_local_echelle.png)

**Piege declare d'avance** : quand W diminue, le nul se rapproche mecaniquement de l'observe
et le rapport tend vers 1 **par construction**, non par evidence. Le resultat n'est donc pas
un chiffre isole mais la **forme de la courbe**.

Elle dit deux choses a la fois :

- **Une grande part du deficit du nul B est regionale.** Le rapport passe de 0,048 (gene
  entier) a 0,443 (5 residus) : l'essentiel de l'ecart au nul B vient de ce que les deux
  classes occupent des regions differentes, ce qui n'a rien d'un mystere.
- **Mais il reste un deficit a l'echelle du residu.** A 5 residus, on attend encore **117,3**
  positions mixtes pour **52** observees, et aucune des 10 000 permutations n'atteint
  l'observe. A cette echelle, le calcul ne porte plus que sur **167 fenetres** et **635
  variants** — les seuls voisinages de 5 residus qui contiennent effectivement les deux
  classes. **Meme la, les deux classes evitent le meme acide amine, d'un facteur deux.**

### Tableau 7 — nul C, verdict de l'amendement (QUESTION.md section 8)

| Critere declare a l'aveugle | Mesure | Issue |
|---|---:|---|
| rapport <= 0,50 a W = 25 -> deficit local au residu | 0,161 | **oui** |
| rapport > 0,80 des W = 200 -> segregation regionale | 0,061 | **non** |

Le critere pre-enregistre de « deficit local au residu » (rapport ≤ 0,50 a W = 25) est
atteint — il l'est meme tres largement, a 0,161 — et celui de « segregation regionale
suffisante » (rapport > 0,80 des W = 200) ne l'est pas. Conformement a la lecture decidee a
l'aveugle, **le deficit a une composante locale qui n'est pas reductible a la segregation
regionale**.

### Tableau 8 — nul C aux trois niveaux de preuve, rapport obs/att

| Echelle W | 1 etoile et plus | 2 etoiles et plus | 3 etoiles et plus |
|---|---:|---:|---:|
| 5 residus | 0,468 | 0,443 | 0,499 |
| 10 residus | 0,316 | 0,285 | 0,380 |
| 25 residus | 0,192 | 0,161 | 0,232 |
| 50 residus | 0,145 | 0,108 | 0,172 |
| 100 residus | 0,113 | 0,077 | 0,128 |
| 200 residus | 0,097 | 0,061 | 0,108 |
| 500 residus | 0,087 | 0,051 | 0,091 |
| gene entier (= nul B) | 0,085 | 0,048 | 0,087 |

La courbe a la meme forme aux trois niveaux de preuve, ce qui est rassurant : le resultat
ne tient pas a un choix de filtre.

![distributions de permutation](results/fig3_distribution_permutation.png)

---

## 6. Les deux explications que ces donnees ne separent pas

C'est la section la plus importante du rapport, et la moins spectaculaire.

Un deficit de co-occurrence au residu pres a **deux** explications qui predisent le meme
motif.

**Explication 1 — la regle de classification cree la structure.** Les criteres ACMG, qui
gouvernent la classification clinique, comportent le critere **PM5** : « variant faux-sens
nouveau a un residu ou un autre faux-sens pathogene a deja ete observe » est un argument
*en faveur* de pathogene. Une substitution arrivant a une position deja porteuse d'un
pathogene part donc avec un biais vers pathogene, ce qui tend a homogeneiser les etiquettes
par position. Si c'est le mecanisme dominant, alors le signal positionnel qu'un benchmark
comme l'analyse 01 mesure est en partie une **propriete de la regle de curation**, pas de la
biologie — et c'est une forme de circularite que les donnees publiques ne permettent pas de
corriger.

**Explication 2 — la definition meme de « benin ».** En pratique, un variant est classe
benin en grande partie parce qu'il est **frequent dans la population generale** (criteres
ACMG BA1/BS1 : une variation portee par beaucoup de gens en bonne sante ne peut pas causer
une maladie rare et grave). Or a un residu reellement critique, **toute** substitution a des
chances d'etre au moins legerement delétère, donc d'etre contre-selectionnee, donc de rester
rare, donc de ne jamais atteindre le seuil de frequence qui justifie un classement benin :
elle restera VUS. Une position mixte exige donc la conjonction rare d'un residu ou une
substitution est a la fois **toleree** et **devenue frequente**. Sous cette explication, le
deficit est de la **biologie vue a travers le filtre de la definition du benin**, sans
aucune circularite de curation.

**Ces donnees ne permettent pas de choisir.** `variant_summary.txt.gz` ne contient ni le
detail des criteres ACMG invoques — on ne peut donc pas verifier si PM5 a ete utilise — ni
aucune colonne de frequence allelique. Le rapport s'arrete donc ici, et ne conclut ni a la
circularite ni a la contrainte biologique.

Un element, et un seul, est deja disponible. Si le deficit etait surtout l'effet d'une
application relachee de PM5 par des soumetteurs isoles, on l'attendrait plus faible au
niveau des panels d'experts, qui reexaminent les preuves. Il ne l'est pas : le rapport sous
nul B vaut **0,085** a 1 etoile et plus, **0,087** a 3 etoiles et plus. C'est un argument
contre la version « curation negligente » de l'explication 1 — mais pas contre une
application **systematique** de PM5, qui produirait exactement la meme stabilite.

---

## 7. Profondeur d'annotation et niveau de preuve

### Tableau 9 — H4, Spearman profondeur d'annotation / fraction mixte

| Niveau | Tous genes | n | Genes portant les deux classes | n |
|---|---:|---:|---:|---:|
| 1 etoile et plus | 0,181 | 14 762 | 0,285 | 3 197 |
| 2 etoiles et plus | 0,117 | 7 068 | 0,171 | 1 850 |
| 3 etoiles et plus | 0,273 | 127 | 0,271 | 108 |

> **H4 etait mal specifiee, et je le declare plutot que de la corriger apres coup.** Son
> intitule affirme que « l'effet n'est pas qu'une affaire de profondeur », mais son seuil
> demande un Spearman **superieur** a 0,50 entre profondeur et fraction mixte. Or un
> Spearman **eleve** signifierait que la profondeur explique **bien** la variation entre
> genes — c'est-a-dire exactement le contraire de l'intitule. Le seuil et l'etiquette
> pointent en sens inverse, et la note de lecture du pre-enregistrement (« si <= 0,50, la
> profondeur n'explique pas la variation ») suit le seuil, pas l'etiquette. **Quelle que
> soit l'issue, on pouvait donc raconter la meme histoire** : l'hypothese n'etait pas
> falsifiable telle qu'ecrite. Le defaut a ete trouve par une relecture adverse,
> apres publication. Le seuil n'est pas deplace ; la mesure est rapportee ci-dessous pour
> ce qu'elle vaut, sans verdict.

**La mesure.** Le Spearman entre le nombre de variants etiquetes par gene et la fraction de
positions mixtes vaut **0,117** au niveau primaire, contre un seuil pre-enregistre de 0,50.
Lecture honnete : la correlation est positive et faible. Elle est faible en
grande partie parce que la fraction vaut **zero pour l'immense majorite des genes** — la
mesure est ecrasee par les ex aequo, et un Spearman est mal adapte a une variable aussi
degeneree. Ce qu'on peut dire sans se tromper, c'est que la profondeur d'annotation seule ne
classe pas les genes : elle est **necessaire** (un gene a deux variants etiquetes ne peut
pas avoir de position mixte) sans etre **suffisante**.

**H5 est atteinte**, avec un rapport de **0,454** entre la fraction a 1 etoile (0,180 %) et
celle a 3 etoiles et plus (0,397 %) — le seuil etait < 0,5 ou > 2,0. Le sens est contre-
intuitif : **resserrer la preuve augmente la fraction de positions mixtes**, de plus du
double.

L'explication n'est pas que les experts seraient plus enclins a classer les deux classes au
meme residu, mais que les 127 genes couverts a 3 etoiles sont les genes les plus etudies au
monde, avec beaucoup de variants par position. C'est un effet de profondeur, pas de
severite. La preuve en est que le rapport **conditionne** sur la profondeur — le rapport
observe/attendu sous nul B — est **plat** d'un niveau a l'autre (tableau 5 : 0,085 / 0,048 /
0,087). Autrement dit : **le filtre de preuve change la fraction brute, pas le deficit.**

---

## 8. Verdicts pre-enregistres

### Tableau 10 — verdicts pre-enregistres (niveau primaire 2 etoiles et plus)

| # | Hypothese | Seuil pre-enregistre | Mesure | Verdict |
|---|---|---|---:|---|
| **H1** | La rarete est mecanique (nul A) | ratio obs/att >= 0,90 | **0,167** | **rejetee** |
| **H2** | Sous-representation active (nul B) | ratio obs/att <= 0,80 | **0,048** | atteint |
| **H3** | H2 statistiquement etablie | p < 0,01 | **0,0001** | atteint |
| **H4** | L'effet n'est pas qu'une affaire de profondeur | Spearman > 0,50 | **0,117** | **mal specifiee** (section 7) |
| **H5** | Le resultat depend du niveau de preuve | rapport > 2,0 ou < 0,5 | **0,454** | atteint |

Trois atteintes, une rejetee, une mal specifiee. Aucun seuil n'a ete deplace apres coup ; les seuils figurent
dans [`QUESTION.md`](QUESTION.md), commite avant le premier comptage
(`git log` le date).

Le pre-enregistrement prevoyait explicitement deux issues. L'issue « H1 atteint et H2
rejetee », qui aurait signifie que la rarete est mecanique et qui **obligeait a revoir la
formulation de l'analyse 01**, ne s'est pas produite : c'est l'inverse exact qui est
observe.

---

## 9. Ce que cela change pour l'analyse 01

L'analyse 01 avait signale que son test de substitution — le seul qui isole l'effet du
changement d'acide amine de l'effet de la position — reposait sur **12 positions et 21
paires**, et qu'a cette taille aucun predicteur n'est distinguable d'un autre. Elle
presentait le denominateur lui-meme comme le resultat.

Ce rapport **confirme et precise** ce constat, sans le contredire :

- Le petit denominateur n'est **pas** un accident de panel ni un effet de proteines longues.
  Il se retrouve a l'echelle de ClinVar entier, et il est six a vingt fois plus petit que
  tout attendu raisonnable.
- Il ne sera donc **pas** resolu en elargissant le panel de genes. Le panel de 14 genes de
  l'analyse 01 a une fraction de positions mixtes de **0,842 %**, soit environ **neuf fois**
  celle de ClinVar entier au meme niveau de preuve (0,092 %) : ces genes sont deja les mieux
  places. Chercher ailleurs donnera moins, pas plus.
- La phrase « ClinVar est trop epars pour tester l'effet de substitution » reste vraie, mais
  elle etait incomplete. L'epars n'est pas la cause principale.

Aucune correction n'est donc a apporter a l'analyse 01. Son perimetre et ses reserves
tiennent tels quels.

---

## 10. Limites

- **Une seule version de ClinVar.** Aucune tendance temporelle n'est mesurable et aucune
  n'est suggeree. Tester la contagion d'etiquette *dans le temps* — une position devient
  mixte, ou cesse de l'etre, a mesure que les soumissions arrivent — demanderait les
  archives datees de ClinVar et constituerait une autre etude. C'est probablement le test le
  plus direct de l'explication 1.
- **Le nul B ne prouve aucun mecanisme**, et le nul C non plus. Ils etablissent une
  association entre position et etiquette, et son echelle. Voir la section 6.
- **Aucune frequence allelique.** `variant_summary.txt.gz` n'en contient pas. L'explication 2
  reste donc entierement non testee ici.
- **Le nul C a petit W porte sur peu de donnees.** A 5 residus, 167 fenetres et 635 variants.
  Le p-value est net, mais la grandeur comparee n'est plus la meme population de positions
  qu'a grand W.
- **Isoformes.** Une seule sequence canonique par symbole de gene, la plus longue parmi les
  accessions Swiss-Prot revues ; 58 symboles ont plusieurs accessions. Les variants annotes
  sur une autre isoforme sont ecartes par le controle de residu sauvage (12 931 lignes), pas
  rattrapes.
- **Symboles de genes.** 1 414 lignes portent un symbole absent de Swiss-Prot ; elles sont
  ecartees, pas resolues.
- **Le label « benin » est heterogene**, et le label « pathogene » aussi : ClinVar agrege des
  soumissions faites a des dates et selon des pratiques differentes.
- Aucune conclusion clinique, aucune interpretation d'un variant particulier. Ce travail
  porte sur la structure d'une base de donnees, pas sur des personnes.

---

## 11. La prochaine etape, et pourquoi c'est celle-la

Une seule experience separe les explications 1 et 2, et elle est faisable avec des donnees
publiques : **recroiser les positions mixtes avec les frequences alleliques gnomAD**.

L'explication 2 predit que les faux-sens benins des positions mixtes sont
**systematiquement frequents** — c'est par la qu'ils ont obtenu leur etiquette — et que les
positions a un seul pathogene sont celles ou aucune substitution n'a atteint la frequence
requise. L'explication 1 ne predit pas cela. Mesurer la distribution de frequence des benins
aux positions mixtes contre celle des benins ailleurs est un test direct, et il ne demande
qu'un telechargement.

La seconde experience, plus lourde, est l'etude temporelle sur les archives datees de
ClinVar decrite en section 10.

Les deux restent a decider ; aucune n'est engagee.

---

## Reproduire

Depuis `analyse-02-positions-mixtes/`, avec l'environnement de l'analyse 01 :

```powershell
.\run_all.ps1
```

```bash
./run_all.sh
```

Environ 20 minutes, dont 12 de permutations. Aucun GPU. Le script reutilise le ClinVar de
l'analyse 01 et **s'arrete** si son MD5 a change. Seeds fixes a 0 : les deux executions
faites pour ce rapport donnent des resultats identiques au bit pres, hors champs de
chronometrage.

`scripts/07_verifie_rapport.py` exige, depuis le 2026-12-23, la **provenance** de chaque
nombre publie et non plus sa simple appartenance a `results/*.json` : `06_tables.py` le
rattache a la cle dont il est la mise en forme, et le verificateur reparcourt cette cle,
relit la valeur et refait la mise en forme au lieu de croire le manifeste. **Il verifie
donc qu'un nombre vient de cette cle-la, jamais qu'elle designe la bonne grandeur pour la
phrase qui l'entoure.** Son controle negatif perturbe un chiffre tire au hasard, sous graine fixe, de chaque
nombre reel et exige qu'au moins 75 % des coquilles soient rejetees — un verificateur
qui accepte tout ne verifie rien.

| Fichier | Contenu |
|---|---|
| `results/census.json` | recensement aux trois niveaux de preuve |
| `results/filtering.json` | journal de filtrage compte |
| `results/nulls.json` | nuls A et B, Spearman, verdicts H1 a H5 |
| `results/null_local.json` | nul C, toutes echelles, tous niveaux |
| `results/nul*.npy` | les 10 000 tirages bruts de chaque nul |
| `results/tables.md` | les tableaux de ce rapport, generes |
| `results/provenance.json` | URL, tailles et MD5 des sources |
