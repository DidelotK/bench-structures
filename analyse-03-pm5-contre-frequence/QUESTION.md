# Analyse 03 — PM5 ou frequence ? Departager les deux explications de l'analyse 02

**Pre-enregistrement redige et commite le 2026-12-19, AVANT tout calcul resolu par position.**

Seuls chiffres connus a l'ecriture : l'inventaire des libelles de `ClinicalSignificance`
parmi les faux-sens (combien de « Uncertain significance », de « Conflicting », etc.) et
deux moyennes globales de `NumberSubmitters` par classe. Rien qui porte sur les positions,
c'est-a-dire rien qui porte sur une des hypotheses ci-dessous.

Etude distincte des analyses 01 et 02, qui restent closes telles quelles.

---

## 1. Le probleme dont on herite

L'analyse 02 a etabli que les positions **mixtes** — portant a la fois un faux-sens
pathogene et un faux-sens benin — sont 6 a 20 fois plus rares que sous toute hypothese
nulle raisonnable, et que ce regroupement des etiquettes persiste jusqu'a l'echelle du
residu. Elle s'est explicitement arretee devant deux explications qui predisent le meme
motif :

> **Explication 1 — la regle de curation cree la structure.** Le critere ACMG **PM5**
> (« faux-sens nouveau a un residu ou un **autre** faux-sens pathogene a deja ete observe »)
> apporte un argument *moderate* en faveur de pathogene. Les etiquettes s'homogeneisent
> donc par position parce que la regle le prevoit.
>
> **Explication 2 — « benin » est largement une etiquette de frequence.** Les criteres
> BA1/BS1 font qu'un variant est classe benin surtout parce qu'il est **frequent** en
> population. A un residu reellement contraint, toute substitution est contre-selectionnee,
> donc rare, donc jamais classee benigne : elle reste **VUS**.

---

## 2. Une objection au discriminant propose, et ce qu'elle change

Le decoupage suggere est : a une position portant deja un pathogene, recenser ce que
deviennent les **autres** substitutions — pathogene, benin, ou VUS. Une predominance de
pathogenes pencherait pour l'explication 1, une predominance de VUS pour l'explication 2.

**La premiere moitie de cette lecture ne tient pas.** Les deux explications predisent un
enrichissement en pathogenes aux positions deja porteuses d'un pathogene :

- sous l'explication 1, parce que PM5 y pousse les classements ;
- sous l'explication 2, **parce que le residu est reellement critique** — si une
  substitution y est delétère, les autres ont de bonnes chances de l'etre aussi, et seront
  classees pathogenes des que la preuve existe.

« Position portant un pathogene » est un proxy de « residu fonctionnellement critique ».
C'est exactement le confondant qui a rendu l'analyse 02 indecidable ; il ne disparait pas
parce qu'on regarde la composition.

**Ce test reste a faire, mais il est asymetriquement informatif**, et le rapport devra le
dire :

| Issue | Ce qu'on peut en conclure |
|---|---|
| les VUS dominent largement | **informatif** : PM5 ne convertit pas les voisins en pathogenes a grande echelle, donc la contagion est faible |
| les pathogenes dominent | **non informatif** : compatible avec PM5 **et** avec une contrainte biologique reelle |

### Le discriminant qu'il manque, et qui ne coute rien non plus

PM5 n'est pas seulement une pression vers *pathogene* : c'est **un critere de preuve
gratuit**. Un faux-sens arrivant a un residu deja porteur d'un pathogene recoit un argument
*moderate* qu'il n'aurait pas eu ailleurs. Il doit donc atteindre le meme verdict avec
**moins de preuve propre**. La contrainte biologique, elle, ne donne rien de gratuit : un
variant a un residu critique a besoin d'autant de preuve qu'ailleurs pour etre classe.

D'ou trois signatures mesurables, sur des colonnes deja presentes dans
`variant_summary.txt.gz` :

1. **Force du classement.** Un critere *moderate* supplementaire fait plus souvent basculer
   vers *Likely pathogenic* que vers *Pathogenic*. Les pathogenes « seconds » a un residu
   devraient donc pencher vers *Likely pathogenic*.
2. **Quantite de preuve.** `NumberSubmitters` devrait etre plus bas pour les pathogenes
   « seconds ».
3. **Niveau de preuve.** La part a >= 2 etoiles devrait etre plus basse pour eux.

**Confondant a declarer d'emblee, et il joue contre ces trois signatures** : les residus
« chauds » attirent plus d'attention clinique, donc plus de soumetteurs et de meilleurs
niveaux de preuve. Si on observe malgre tout *moins* de preuve pour les pathogenes seconds,
la mesure est **conservatrice** : le confondant aurait du masquer l'effet.

**Hypothese de travail du point 1, declaree comme telle** : que PM5, critere *moderate*,
produise plus souvent *Likely pathogenic* que *Pathogenic* decoule des regles de
combinaison ACMG telles que je les comprends. Cette lecture n'a pas ete verifiee contre le
texte original des regles ; si elle est fausse, H3 perd son sens et le rapport devra le
dire plutot que d'inverser l'interpretation apres coup.

---

## 3. Perimetre et criteres d'inclusion

**Source** : le meme `variant_summary.txt.gz`, MD5 `2695614285848a7e59f03cce90280fc3`,
verifie par script, **non retelecharge**. Memes longueurs proteiques (Swiss-Prot humain
reviewed, sequence la plus longue par symbole).

**Criteres d'inclusion** identiques a l'analyse 02 — SNV, GRCh38, faux-sens
`p.Xaa###Yaa`, residu sauvage concordant avec UniProt, deduplication en gardant le niveau
de preuve le plus eleve — **avec deux departs deliberes** :

1. Les **VUS sont gardes**. Ils sont l'objet de l'etude, alors que les analyses 01 et 02 les
   ecartaient.
2. Le statut `criteria provided, conflicting classifications` est **garde** et compte pour
   1 etoile. L'analyse 02 l'excluait parce qu'il ne fournit pas d'etiquette binaire ; ici,
   le conflit est lui-meme une information.

**Niveau primaire : >= 1 etoile.** Les VUS n'atteignent presque jamais 2 etoiles, et les
ecarter viderait l'etude de son objet. Le niveau >= 2 etoiles est rapporte en controle.

### Taxonomie des etiquettes, figee ici

Les libelles composes sont coupes au premier `;` et le premier element est classe.

| Classe | `ClinicalSignificance` |
|---|---|
| `P` | Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic, Pathogenic low penetrance, Likely pathogenic low penetrance |
| `B` | Benign, Likely benign, Benign/Likely benign |
| `VUS_incertain` | Uncertain significance, Uncertain significance/Uncertain risk allele, Uncertain risk allele, VUS-low, VUS-mid, VUS-high |
| `VUS_conflit` | Conflicting classifications of pathogenicity |
| `VUS_absent` | `-`, not provided, no classification for the single variant, no classifications from unflagged records |
| `autre` | drug response, risk factor, association, Affects, protective, other, Likely risk allele |

La classe `autre` est **comptee puis ecartee** des statistiques : ce sont des assertions qui
ne portent pas sur la pathogenicite germinale.

---

## 4. La mesure, et son attendu

Pour chaque position portant **au moins un `P`** et **au moins deux variants annotes**, on
retire **un** `P` (l'ancre) et on recense la composition des variants restants. Le retrait
est deterministe : le `P` au plus haut niveau de preuve, les egalites tranchees par ordre
alphabetique de la substitution.

**Attendu** : permutation des etiquettes **a positions fixees**, a l'interieur de chaque
gene, en preservant les effectifs de chaque classe — le nul B de l'analyse 02, generalise a
cinq classes. 10 000 permutations, seed 0. La meme permutation confinee a des **fenetres de
25 residus** (nul C de l'analyse 02) sert de controle regional.

---

## 5. Hypotheses pre-enregistrees et seuils, decides a l'aveugle

| # | Signature | Mesure | Seuil |
|---|---|---|---|
| **H1** | **contrainte** : les autres substitutions restent VUS | part de VUS parmi les « autres », observe / attendu sous nul B | **>= 1,05** |
| **H2** | *non discriminant, mesure quand meme* | part de `P` parmi les « autres », observe / attendu sous nul B | **>= 1,50** |
| **H3** | **PM5** : classement moins ferme | part de *Likely pathogenic* parmi les `P`, aux positions a >= 2 `P` / aux positions a 1 seul `P` | **>= 1,20** |
| **H4** | **PM5** : moins de preuve propre | `NumberSubmitters` median, meme rapport | **<= 0,85** |
| **H5** | **PM5** : niveau de preuve plus bas | part a >= 2 etoiles, meme rapport | **<= 0,90** |
| **H6** | le resultat de H1 n'est pas regional | part de VUS, observe / attendu sous **nul C a W = 25** | **>= 1,05** |

### Lecture decidee a l'aveugle

| Issue | Conclusion |
|---|---|
| H1 et H6 atteintes, H3 a H5 rejetees | la **contrainte** domine ; PM5 ne laisse pas de trace mesurable |
| H3 a H5 atteintes, H1 rejetee | **PM5** laisse une trace ; la curation contribue au motif de l'analyse 02 |
| les deux groupes atteints | **les deux mecanismes contribuent**, et le rapport donnera les deux amplitudes sans en privilegier une |
| aucun des deux | ces donnees ne separent pas les explications ; le rapport dira pourquoi et ce qu'il faudrait |

**Les quatre issues sont publiables.** Ce pre-enregistrement s'interdit de prejuger laquelle
survient, et s'interdit surtout de forcer une conclusion : la section 6 de l'analyse 02 dit
que ces donnees pourraient ne pas trancher, et ce reste une issue acceptable.

---

## 6. Seconde phase — les frequences alleliques

Elle n'est pas engagee en meme temps. Sa prediction est claire : sous l'explication 2, les
VUS situes aux positions porteuses de pathogenes sont **rares ou absents** en population,
alors que les benins des positions mixtes sont **frequents**.

**Source, par ordre de legerete** : d'abord le VCF de ClinVar lui-meme (`clinvar.vcf.gz`,
champs `AF_ESP`, `AF_EXAC`, `AF_TGP`) ; si sa couverture est insuffisante, dbNSFP ou l'API
GraphQL de gnomAD en requetes ciblees. Le choix sera fait **sur la couverture mesuree**, et
la couverture reelle sera rapportee.

**Deux pieges a traiter separement, jamais confondus** :

- **Absence n'est pas rarete.** Un variant sans frequence rapportee peut l'etre par defaut
  de couverture de sequencage. Les deux cas seront comptes et rapportes a part, et aucune
  conclusion ne sera tiree d'une absence seule.
- **La categorie VUS est heterogene** : `VUS_incertain`, `VUS_conflit` et `VUS_absent` sont
  distingues partout, jamais aggreges en « VUS ».

Les seuils de cette phase seront ajoutes **en amendement date et commite avant son calcul**,
comme l'a ete le nul C de l'analyse 02.

---

## 7. Garde-fous

- Aucun chiffre du rapport ecrit a la main ; un script le verifie, controle negatif inclus.
- Seeds fixes a 0, 10 000 permutations.
- Aucun modele, aucun GPU pour la premiere phase.
- Rien publie en ligne, aucun compte cree.
- Aucune conclusion clinique, aucune interpretation d'un variant particulier. Ce travail
  porte sur la structure d'une base de donnees.

---

## 8. Amendement du 2026-12-19 — pourquoi la phase 1 ne peut pas suffire

Ecrit apres les mesures de H3 a H5, avant le calcul de H7. Les attendus sous permutation
(H1, H2, H6) n'etaient pas connus a l'ecriture.

### Ce qu'on observe, et pourquoi ca ne conclut pas

Les trois signatures PM5 ne sont pas seulement rejetees, elles sont **inversees** : les
pathogenes « seconds » a un residu reposent sur **plus** de preuve propre (H4 = 2,000),
sont plus souvent a >= 2 etoiles (H5 = 1,442) et sont plus fermement classes *Pathogenic*
plutot que *Likely pathogenic* (H3 = 0,809).

Deux precisions s'imposent, et elles vont dans le sens de la prudence.

**D'abord, H3, H4 et H5 ne sont pas trois resultats independants.** Plus de soumetteurs
signifie plus de preuve, donc un classement plus ferme et un meilleur niveau de preuve.
H3 et H5 decoulent largement de H4. Le rapport presentera **une** observation, pas trois.

**Ensuite, cette inversion est exactement la direction du confondant declare en
section 2** : les residus « chauds » attirent l'attention clinique. Le pre-enregistrement
disait qu'observer les signatures aurait ete conservateur ; la reciproque n'est pas vraie,
et **ne pas les observer ne refute pas PM5**. Le rapport ne le pretendra pas.

### Le probleme est structurel, pas une question de raffinement

Toute statistique conditionnee a « la position porte un pathogene » est confondue, parce
que ce conditionnement est un proxy de « le residu est fonctionnellement critique », et que
**les deux explications passent par cette meme variable** : PM5 par la regle, la contrainte
par la biologie. Raffiner la statistique ne defait pas le conditionnement.

Deux choses seulement echappent a ce piege, et aucune n'est dans la phase 1 :

1. **Le temps.** PM5 exige que l'autre pathogene soit **deja connu** au moment du
   classement ; la contrainte biologique est indifferente a l'ordre d'arrivee. C'est le
   discriminant le plus propre, et il demande les archives datees de ClinVar.
2. **La frequence allelique.** La contrainte fait une prediction quantitative sur la
   frequence en population ; PM5 n'en fait aucune. C'est la phase 2.

Le rapport de phase 1 defendra donc cette these : **aucune statistique conditionnee a la
position ne separe les deux explications**, et la phase 2 n'est pas un complement mais
le seul discriminant accessible sans donnees nouvelles d'archives.

### H7 — la verification de cette these, plutot que son affirmation

Une these pareille se teste au lieu de s'asserter. On apparie donc sur l'attention, en se
restreignant aux variants de **preuve minimale** — exactement 1 soumetteur et exactement
1 etoile — ou l'attention clinique est tenue a peu pres constante.

Pour chaque variant `v` de ce sous-ensemble, `autre_P(v)` vaut vrai si **un autre** variant
du meme residu est classe `P`.

| # | Mesure | Seuil |
|---|---|---|
| **H7** | part des variants classes `P` (plutot que `VUS_incertain`) parmi les variants a preuve minimale, aux positions ou `autre_P` est vrai / la ou il est faux | **>= 1,50** |

**Lecture decidee a l'aveugle, et elle est dissymetrique a dessein :**

- **H7 atteinte** : l'association survit a l'appariement sur l'attention. Cela **n'etablit
  pas** PM5 — le confondant « residu critique » demeure, intact — mais la piste reste
  ouverte et le rapport le dira ainsi.
- **H7 rejetee** : la voie par la preuve est epuisee, et la these ci-dessus est confirmee
  par l'echec d'une tentative serieuse plutot que par decret.

### Observation post-hoc declaree : le taux de conflits

A >= 1 etoile, la part de `VUS_conflit` parmi les « autres » vaut 16,05 % aux positions
portant un pathogene contre 8,48 % ailleurs. C'est une observation **non pre-enregistree**,
rapportee comme descriptive et sans verdict.

Son interet : une application **systematique** de PM5 devrait **reduire** le desaccord
entre soumetteurs a ces positions, pas le doubler. Mais plus de soumetteurs offre aussi
plus d'occasions de diverger, et ce confondant n'est pas controle. L'observation est donc
suggestive et rien de plus.

A noter : a >= 2 etoiles, `VUS_conflit` est structurellement **vide** — ClinVar attribue
1 etoile au statut *conflicting classifications*. Toute lecture de la classe conflit au
niveau >= 2 etoiles serait un artefact du filtre, et le rapport le signalera.

---

## 9. Amendement du 2026-12-19 — phase 2, les frequences alleliques

**Redige et commite AVANT tout calcul de frequence**, et avant meme le telechargement de
la source. Aucune distribution n'a ete regardee.

### Pourquoi la frequence echappe au piege de la phase 1

La phase 1 a etabli qu'aucune statistique conditionnee a « la position porte un pathogene »
ne separe les deux explications : ce conditionnement est un proxy de « le residu est
critique », et PM5 y passe par la regle quand la contrainte y passe par la biologie.

La frequence allelique echappe parce qu'elle est **mesuree dans la population generale,
hors du circuit de curation**. C'est une observation sur des gens, pas une etiquette
produite par la grille ACMG.

**Limite a declarer d'emblee, et elle est reelle** : la frequence n'est pas *par nature*
exterieure a la grille. Les criteres **BA1 et BS1** la font entrer directement dans le
classement du **benin** — un variant frequent est classe benin *parce qu'il* est frequent.
Pour les **VUS** et les **pathogenes**, en revanche, la frequence n'est pas un critere de
classement. Le test ci-dessous ne porte que sur des **VUS**, ce qui suffit ; mais il serait
faux de presenter la frequence comme une variable independante par nature, et ce rapport
ne le fera pas.

### La prediction discriminante

> Sous l'**explication 2** (contrainte), les VUS situes aux residus porteurs d'un pathogene
> sont **systematiquement plus rares** en population que les VUS de residus non porteurs,
> a profondeur d'annotation appariee : c'est precisement parce qu'aucune substitution n'y
> atteint le seuil de frequence qu'elles restent VUS.
>
> Sous l'**explication 1** (PM5), la regle reclasse sans jamais regarder la frequence. Il
> n'y a donc **aucune raison** d'observer ce decalage.

### Perimetre, fige ici

- **Classe testee** : `VUS_incertain` seulement. `VUS_conflit` et `VUS_absent` sont exclus
  et comptes a part — la categorie VUS reste decomposee, jamais aggregee.
- **Niveau de preuve** : >= 1 etoile, le niveau primaire de l'analyse 03.
- **Positions retenues** : celles portant **au moins deux variants annotes**, dans les deux
  groupes, pour que la comparaison soit possible des deux cotes.
- **Groupe A** : VUS a une position portant au moins un `P`.
  **Groupe B** : VUS a une position n'en portant aucun.
- **Appariement sur la profondeur** : strates figees par nombre de variants annotes a la
  position — **2, 3, 4, 5-6, 7 et plus**. Toute statistique est calculee **a l'interieur**
  d'une strate, puis mise en commun.

### Source, et regle d'arret

Par ordre de legerete : d'abord le **VCF de ClinVar** (`clinvar.vcf.gz`) et ses champs
`AF_ESP`, `AF_EXAC`, `AF_TGP`, joint par `VariationID`. Si la couverture est insuffisante,
dbNSFP ou l'API GraphQL de gnomAD en requetes ciblees.

**La couverture est mesuree et rapportee avant tout verdict.** Regle d'arret decidee ici :
si **moins de 10 %** des VUS testables portent une frequence rapportee, la source est
declaree insuffisante, aucun verdict H8/H9 n'est rendu sur elle, et le rapport le dit au
lieu de publier un rapport calcule sur une poignee de variants.

### Absence contre rarete

Un variant sans frequence rapportee ne l'est pas forcement parce qu'il est rare : il peut
manquer par defaut de couverture de sequencage des cohortes. **Les deux sont comptes
separement et ne sont jamais melanges.** H8 et H9 ne portent que sur les variants ayant une
frequence rapportee.

**Consequence a declarer d'avance** : si le groupe A est reellement plus rare, ses variants
les plus rares sont aussi les plus souvent absents, donc les plus souvent ecartes de H8.
Le biais joue donc **vers l'absence d'effet**, et un H8 atteint serait **conservateur**.
Le taux d'absence lui-meme est rapporte comme descriptif, et **jamais** utilise comme
preuve de rarete.

### Hypotheses et seuils, decides a l'aveugle

| # | Mesure | Seuil |
|---|---|---|
| **H8** | probabilite, **a l'interieur d'une strate de profondeur**, qu'un VUS du groupe A soit plus rare qu'un VUS du groupe B, mise en commun sur les strates (0,50 = aucune difference) | **>= 0,60** |
| **H9** | rapport des frequences medianes, groupe A sur groupe B, mis en commun sur les strates | **<= 0,50** |
| **H10** | part des VUS testables portant une frequence rapportee dans la source retenue | **>= 0,10**, sinon aucun verdict |

**Lecture decidee a l'aveugle :**

| Issue | Conclusion |
|---|---|
| H10 non atteinte | la source ne permet pas le test ; on le dit et on s'arrete la pour cette source |
| H8 et H9 atteintes | la **contrainte** laisse une trace que PM5 ne predit pas : premier element qui departage reellement |
| H8 atteinte, H9 non (ou l'inverse) | effet present mais d'amplitude discutable ; rapporte comme tel, sans trancher |
| ni H8 ni H9 | la contrainte ne laisse pas la trace attendue ; **PM5 n'est pas confirme pour autant**, et le rapport dira ce qui reste |

Aucune de ces issues n'autorise a conclure que PM5 est le mecanisme : ce test peut
etayer l'explication 2, il ne peut pas etayer l'explication 1, qui ne predit rien ici.
Cette dissymetrie est voulue et declaree.

### Le test temporel — recommande, non entame

C'est vraisemblablement le discriminant le plus propre des deux : si PM5 est le moteur, une
position qui acquiert un pathogene doit voir les soumissions **ulterieures** au meme residu
pencher vers pathogene — une **asymetrie temporelle dirigee**. L'explication 2 ne predit
rien de tel, la frequence d'un variant ne changeant pas d'une version de ClinVar a l'autre.
Les archives de versions sont publiques sur le FTP du NCBI et quelques instantanes annuels
suffiraient.

C'est une **extension de perimetre**. Elle est notee comme suite recommandee et **rien n'en
est entame**.
