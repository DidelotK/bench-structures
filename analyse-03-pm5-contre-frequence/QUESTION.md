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
