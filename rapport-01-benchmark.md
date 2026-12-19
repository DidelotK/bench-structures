# Rapport 01 — ESM-2 en zero-shot sur les variants faux-sens de genes du cancer

**Date** : 2026-12-19 · **Statut** : resultats preliminaires, non revus par les pairs
**Pre-enregistrement** : [`QUESTION.md`](QUESTION.md), commite avant tout calcul (`76cd8cb`)
**Tous les chiffres** proviennent de `results/*.json`, produits par `scripts/`. Aucun n'est
ecrit a la main. `.\run_all.ps1` rejoue l'ensemble.

> **Avertissement.** Ce travail evalue des **modeles**, pas des patients. Rien ici ne
> constitue un avis medical, et aucun variant particulier ne doit etre interprete a partir
> de ce rapport. Les VUS sont analyses de maniere purement descriptive : aucun seuil de
> reclassement n'est propose ni valide.

---

## Resume

Sur 2 002 variants faux-sens de 14 genes du cancer, filtres a >= 2 etoiles dans ClinVar,
**ESM-2 650M atteint une AUROC poolee de 0,910 [0,897–0,923]**. Il domine tres largement
les lignes de base sans modele (+0,231 [0,207–0,256] sur BLOSUM62) et le null d'identite de
gene (+0,110 [0,088–0,131]). Aucune valeur publiee n'est directement comparable : contrairement
a ce qu'affirmait une version anterieure de ce rapport, **ProteinGym ne publie pas d'AUROC
clinique pour ESM-2** (section 3).

Mais **trois des cinq hypotheses pre-enregistrees sont rejetees**, et ce sont elles qui
portent l'information :

1. **La performance n'est pas heterogene entre genes** (etendue 0,089 ; seuil 0,15). Sur
   les six genes evaluables, ESM-2 est remarquablement uniforme. C'est l'hypothese
   centrale du travail, et elle est fausse.
2. **Le signal d'ESM-2 est presque entierement positionnel.** Une ablation qui ignore
   *quelle* substitution est en jeu et ne retient que « cette position est-elle
   contrainte ? » atteint deja 0,890. Le log-odds complet n'ajoute que
   **+0,020 [0,011–0,029]**, soit **95 % du pouvoir discriminant au-dessus du hasard
   qui est purement positionnel**. Le modele sait *ou* les mutations comptent, a peine
   *lesquelles*.
3. **Passer de 650M a 3B n'apporte aucun gain** : la mediane intra-gene bouge de −0,014.
   Deja connu sur des essais DMS ; ce travail l'etend aux etiquettes cliniques en
   intra-gene.

Un test post-hoc precise le point 2 en neutralisant la position : **sur 1 425 positions
etiquetees, 12 seulement (0,8 %) portent a la fois un variant pathogene et un variant
benin**. La question clinique « ce changement-ci est-il delétère ? » est donc a peine
testable avec ClinVar, independamment de tout modele — et les 21 paires disponibles ne
permettent de departager aucun predicteur.

Resultat supplementaire, independant de tout modele : **8 genes du panel sur 14 ne sont
pas evaluables**, faute de variants benins annotes — dont les deux oncogenes (84
pathogenes pour **3** benins au total). Les predicteurs sont utilises en diagnostic sur
ces genes alors qu'aucun benchmark ClinVar ne peut les y evaluer.

---

## 1. Ce qui est mesure, et pourquoi

Un variant **faux-sens** remplace un acide amine par un autre dans une proteine. Dans un
**suppresseur de tumeur** comme TP53 ou BRCA1, casser la proteine favorise la tumeur ;
dans un **oncogene** comme KRAS, c'est au contraire l'activer de force qui pose probleme.
Savoir lesquels de ces remplacements cassent la proteine est un probleme central, et
largement non resolu.

**ESM-2** est un modele de langage de proteines. Il a ete entraine uniquement a reconstituer
des acides amines masques dans des millions de sequences naturelles (UniRef) — jamais sur
une etiquette clinique. Pour scorer un variant, on masque la position concernee, on fait
une passe avant, et on lit :

```
score = log p(acide amine mutant) - log p(acide amine sauvage)
```

Un score tres negatif signifie « ce residu n'apparait pour ainsi dire jamais a cette
position dans la nature ». C'est le **log-odds masque**, et c'est du *zero-shot* : aucun
reentrainement, aucune etiquette.

Le choix d'ESM-2 comme premier modele n'est pas un choix de commodite : c'est le seul type
de predicteur pour lequel un benchmark ClinVar garde un sens direct, puisqu'il ne peut pas
avoir memorise les etiquettes qu'on lui demande de retrouver (voir section 6).

---

## 1 bis. Etat de l'art, et ce que ce travail revendique

Deux preprints de 2026 occupent ce terrain. Les deux ont ete relus directement pour ce
rapport, et les citations ci-dessous sont verbatim.

**(a) « Gene identity, not variant effect, dominates ClinVar benchmarks of missense
pathogenicity predictors »**, bioRxiv `10.64898/2026.08.21.746180` (aout 2026). Etablit
qu'un **null n'utilisant aucune information sur le variant** — seulement la fraction
pathogene de son gene — atteint **AUROC 0,921 [0,915–0,927]** en validation croisee a
10 plis, et que les predicteurs supervises ne le depassent que de 0,036 a 0,044. L'evaluation
intra-gene renverse les classements. Implementation publiee sous le nom `genenull`.

Leur analyse large (intra-gene sur 1 860 genes, intersection a 1 055 genes) porte sur
AlphaMissense, VARITY, gMVP, PolyPhen-2 et SIFT. **ESM-2 n'en fait pas partie** :
« The test is small: 133 evaluable genes against 1,860 in the main analysis, *because
ESM-2 was scored only on the mitochondrial and control sets* » — 6 839 variants, 890 genes,
133 evaluables — et les auteurs jugent ce test « far too small to reproduce the reversal ».

**(b) « An openly licensed benchmark and per-gene calibration map for missense pathogenicity
predictors on activating cancer drivers »** (Lee 2026b), bioRxiv
`10.64898/2026.07.16.739080` (juillet 2026). Benchmark de 49 predicteurs sur 768 genes du
Cancer Gene Census, avec des negatifs tires de gnomAD. Ses AUROC sont **poolees par outil** ;
son analyse par gene porte sur des **seuils** de decision (Youden's J, 118 genes), pas sur
des AUROC par gene. Il evalue **ESM1b**, pas ESM-2.

### Revendication, formulee etroitement

Ce travail n'etablit **ni** que le confondant d'identite de gene existe (c'est (a)), **ni**
que les predicteurs peinent sur les oncogenes (c'est (b)). Il apporte trois choses
qu'aucun des deux ne contient :

1. l'**AUROC intra-gene d'ESM-2 zero-shot sur un panel cancer**, confrontee a un null
   d'identite de gene re-implemente independamment ;
2. une **ablation separant la contrainte de position de l'effet de substitution**
   (section 5) — absente des deux papiers ;
3. un **axe d'echelle 650M / 3B** — egalement absent des deux.

### Reserve de verification, declaree

Les noms TP53, BRCA1, BRCA2, ATM, MLH1 et MSH2 n'apparaissent nulle part dans le texte de
(a) qui a ete lu (caracteres 0 a 119 778, en trois passes), et son jeu ESM-2 y est decrit
comme mitochondrial plus un controle apparie de 955 genes. Cela ne permet pas d'**exclure**
que certains de mes genes figurent dans ce controle : il faudrait inspecter leur table S4,
ce qui n'a pas ete fait. **Le recouvrement exact est donc inconnu**, et c'est ecrit ici
plutot que passe sous silence.

Signalons enfin que (a) et (b) sont des preprints non relus par les pairs, (b) a auteur
unique et avec de legeres incoherences internes (AlphaMissense rapporte a 0,868 puis 0,870).
Ils sont cites comme travaux a situer, pas comme autorites.

## 2. Le jeu d'evaluation

Construit par `scripts/02_build_dataset.py`, journal complet dans
`results/dataset_filtering.json`.

| Etape | Lignes restantes |
|---|---|
| ClinVar `variant_summary.txt.gz` (MD5 `2695614285848a7e59f03cce90280fc3`) | 9 364 263 |
| dans le panel de 14 genes | 231 607 |
| GRCh38, SNV, faux-sens `p.Xaa###Yaa` | 48 906 |
| classification non ambigue (ni *conflicting*, ni P et B melanges) | 34 832 |
| **niveau de preuve >= 2 etoiles** | 16 098 |
| residu sauvage concordant avec la sequence UniProt canonique | 16 074 (99,85 %) |
| apres deduplication et mise de cote des VUS | **2 002 etiquetes + 13 834 VUS** |

**1 231 pathogenes / 771 benins**, prevalence 0,615, desequilibre 1,6:1 au global — mais
tres inegal selon les genes, ce qui est le point important ci-dessous. Les 24 discordances
de residu (0,15 %) viennent de variants annotes sur une isoforme differente de la
canonique ; ils sont ecartes plutot que forces.

**Les VUS sont mis de cote** et n'entrent dans aucune metrique : un variant de
signification incertaine n'a pas d'etiquette de verite, on ne peut rien calculer dessus.
Ils sont 13 834, soit **6,9 fois plus nombreux que les variants etiquetes**.

### 2.1 Le trou d'evaluabilite : un resultat en soi

`results/oncogene_gap.json`. Seuls **6 genes sur 14** atteignent 20 variants par classe :

| Role | Genes | Pathogenes | Benins | Fraction de benins | Evaluables |
|---|---|---|---|---|---|
| suppresseur de tumeur | 10 | 893 | 677 | 43,1 % | 4 |
| reparation des mesappariements | 2 | 254 | 91 | 26,4 % | 2 |
| **oncogene** | 2 | 84 | **3** | **3,4 %** | **0** |

KRAS compte **35 pathogenes et 0 benin**. PIK3CA, 49 contre 3.

L'explication tentante est « oncogenes contre suppresseurs », mais **elle ne survit pas aux
donnees** : PTEN (187/6), VHL (104/8) et STK11 (21/2) sont des suppresseurs et sortent eux
aussi. Le facteur qui discrimine semble etre **le mode de recours au test genetique**. Les
genes explores en panel large chez des personnes peu selectionnees (BRCA1/2, ATM, MLH1,
MSH2) accumulent naturellement des variants benins ; ceux qu'on ne sequence que sur
suspicion clinique forte, ou en contexte tumoral, n'en accumulent presque pas. Un
laboratoire ne depose pas « benin » sur un variant qu'il n'a jamais eu l'occasion de voir
chez des sujets non atteints.

**Consequence, et ce qu'elle n'est pas.** Les predicteurs sont employes en diagnostic sur
KRAS et PIK3CA, mais **avec des etiquettes ClinVar seules** on ne peut rien y mesurer. Ce
n'est pas un defaut du filtrage : c'est un defaut de l'archive, invisible tant qu'on agrege
tous les genes ensemble.

Il ne faut pas en conclure qu'aucun benchmark n'est possible sur ces genes — une version
anterieure de ce rapport le disait, a tort. **Lee (2026b)** contourne l'obstacle en changeant
de source d'etiquettes : positifs issus des residus hotspots, de CIViC ou d'une recurrence
COSMIC >= 10 echantillons, et surtout **negatifs issus de la frequence populationnelle**
(« Negatives were ClinVar benign/likely-benign or gnomAD common variants (AF >= 0.001)
lacking any positive signal »). gnomAD fournit les negatifs la ou ClinVar est muet.

Lee etablit en outre, sur 768 genes du Cancer Gene Census et 49 predicteurs, que **42
d'entre eux (86 %) obtiennent une AUROC plus faible sur les variants d'oncogenes que de
suppresseurs** (ecart moyen 0,030, test du signe p = 3,6x10-7). **La difficulte des
predicteurs sur les oncogenes n'est donc pas un resultat de ce travail**, et il ne la
revendique pas.

Ce que ce rapport ajoute ici est plus etroit : la mesure de l'**ampleur du deficit
d'etiquettes ClinVar a >= 2 etoiles** sur un panel restreint (3 benins pour 84 pathogenes),
et la demonstration chiffree qu'abaisser le seuil d'evaluabilite pour compenser produit du
bruit (ci-dessous).

**Pourquoi ne pas abaisser le seuil a 3 par classe ?** Parce que le resultat devient du
bruit. En relachant le seuil on recupere 12 genes sur 14, et l'etendue des AUROC passe de
0,089 a **0,497** :

| Gene | AUROC | IC 95 % | Benins |
|---|---|---|---|
| PTEN | **1,000** | [1,000–1,000] | 6 |
| PIK3CA | **0,503** | [0,163–0,857] | 3 |

Un intervalle de confiance large de 0,69, et une AUROC parfaite sur six points. Ces deux
lignes ne mesurent rien. Elles sont rapportees ici **a titre de demonstration du piege**,
et sont exclues de la metrique primaire (`per_gene_weak` dans les JSON, toujours separe).

---

## 3. Resultats globaux

`results/metrics_esm2_t33_650M_UR50D.json`. IC a 95 % par bootstrap stratifie, **10 000
reechantillonnages, seed 0**.

| Predicteur | AUROC | IC 95 % | AUPRC | AUPRC au hasard |
|---|---|---|---|---|
| **ESM-2 650M (log-odds masque)** | **0,910** | [0,897–0,923] | 0,940 | 0,615 |
| ESM-2 3B (log-odds masque) | 0,909 | [0,896–0,922] | 0,937 | 0,615 |
| *entropie de position ESM-2 650M (ablation)* | *0,890* | *[0,875–0,904]* | *0,923* | 0,615 |
| **null d'identite de gene** (VC 10 plis) | **0,800** | [0,780–0,819] | 0,859 | 0,615 |
| BLOSUM62 (naif) | 0,678 | [0,654–0,702] | 0,733 | 0,615 |
| distance de Grantham (naif) | 0,658 | [0,633–0,682] | 0,738 | 0,615 |
| variation d'hydrophobicite (naif) | 0,649 | [0,624–0,673] | 0,733 | 0,615 |

Les AUPRC sont toujours donnees avec leur ligne de base (la prevalence), sans quoi elles
ne veulent rien dire : 0,733 pour BLOSUM62 peut sembler bon, mais le hasard donne deja
0,615 sur un jeu a 61,5 % de pathogenes.

### Comparaison aux valeurs publiees — et une citation corrigee

**ProteinGym ne publie aucune AUROC clinique pour ESM-2.** Une version anterieure de ce
rapport citait « ProteinGym, volet clinique, ESM-2 650M ~0,88 ». C'est faux, et la
verification merite d'etre detaillee parce que l'erreur est instructive.

La table A17 de ProteinGym (« Clinical substitution benchmark — Ranking based on AUROC
between model prediction and ClinVar benign/pathogenic annotation ») contient **29 modeles,
et aucun ESM-2**. Le modele de langage proteique le mieux place y est **ESM-1b, AUROC
0,892** (rang 16), derriere ClinPred 0,981 et REVEL 0,928.

ESM-2 n'apparait que dans la table des **DMS**, dont l'en-tete est
« Ranking Model Type **Spearman** Std. error » : ESM2 (650M) = **0,414**, et non une AUROC.
C'est exactement le nombre qui circulait comme « AUROC clinique » : une correlation de
Spearman sur un benchmark experimental, reetiquetee en chemin.

| Source | Metrique et jeu | ESM-2 650M |
|---|---|---|
| ProteinGym, table A17 (clinique) | AUROC vs ClinVar, 29 modeles | **ESM-2 absent** (ESM-1b : 0,892) |
| ProteinGym, table DMS | **Spearman** moyen sur ~250 essais | 0,414 — *pas une AUROC* |
| arXiv 2405.06729 (fine-tuning ESM, 2024) | auROC sur **son propre** jeu ClinVar, 114 221 variants / 11 298 proteines | 0,884 |
| **Ce travail** | AUROC, 2 002 variants, 14 genes du cancer, >= 2 etoiles | **0,910 [0,897–0,923]** |

Le seul point de comparaison reel est donc arXiv 2405.06729, et il n'est **pas comparable
terme a terme** : jeu ClinVar distinct, filtres d'inclusion differents, niveaux de preuve
et equilibre de classes differents. Un benchmark ne se compare qu'a un benchmark defini sur
le meme perimetre. L'ecart de +0,026 entre 0,884 et 0,910 est donc **ininterpretable** en
l'etat, et ce rapport n'en tire rien.

**H1 est atteint** (0,910 contre un seuil de 0,80). Ce seuil avait ete fixe a l'aveugle et
tient par lui-meme : il ne dependait pas de l'ancrage externe, et la correction de citation
ci-dessus ne le deplace pas. En revanche, la clause de H1 qui prevoyait « de rapporter
l'ecart aux ~0,88 publies » n'a plus d'objet, puisque cette valeur de reference n'existe pas
pour ESM-2.

---

## 4. Par gene : l'hypothese centrale est rejetee

![AUROC par gene](results/fig1_auroc_par_gene.png)

AUROC intra-gene, ESM-2 650M, six genes a >= 20 variants par classe :

| Gene | Role | n | Patho | Benin | Prevalence | AUROC | IC 95 % |
|---|---|---|---|---|---|---|---|
| MLH1 | reparation MMR | 170 | 138 | 32 | 0,81 | 0,867 | [0,784–0,935] |
| ATM | suppresseur | 106 | 73 | 33 | 0,69 | 0,890 | [0,825–0,944] |
| BRCA2 | suppresseur | 315 | 99 | 216 | 0,31 | 0,894 | [0,842–0,940] |
| MSH2 | reparation MMR | 175 | 116 | 59 | 0,66 | 0,918 | [0,862–0,963] |
| TP53 | suppresseur | 280 | 205 | 75 | 0,73 | 0,934 | [0,902–0,960] |
| BRCA1 | suppresseur | 343 | 158 | 185 | 0,46 | 0,956 | [0,930–0,978] |

**Etendue : 0,089.** Le seuil pre-enregistre etait 0,15. **H2 est rejetee.**

C'etait l'hypothese centrale du travail : je m'attendais a ce que la stratification par
gene revele de fortes disparites, et ce n'est pas le cas. Sur ces six genes, ESM-2 est
uniforme, et les intervalles de confiance se chevauchent tous largement. Le seul ecart
qui resiste a l'oeil est BRCA1 (0,956) contre MLH1 (0,867), et meme la les IC se touchent.

Ce resultat negatif a une portee limitee qu'il faut enoncer clairement : **les six genes
evaluables sont tous des genes a perte de fonction**. L'uniformite observee est une
uniformite *entre suppresseurs de tumeur et genes de reparation*, pas entre mecanismes.
Comme la section 2.1 le montre, les donnees ne permettent pas de tester l'autre moitie de
la question. C'est precisement la raison pour laquelle le perimetre annonce a ete resserre
(amendement `26920a2`) plutot que la conclusion elargie.

---

## 5. Le resultat principal : un signal presque entierement positionnel

C'est l'ablation H5 qui apporte l'information la plus utile de ce travail.

Le log-odds masque melange deux informations : **« cette position est-elle contrainte ? »**
et **« cette substitution precise est-elle deletere ? »**. On peut les separer sans cout,
dans la meme passe avant, en calculant l'**entropie** de la distribution predite sur les 20
acides amines a la position masquee. Une entropie faible signifie « le modele n'accepte
qu'un ou deux residus ici » — c'est une mesure de contrainte **qui ignore completement
quel variant est considere**.

| | ESM-2 650M | ESM-2 3B |
|---|---|---|
| log-odds complet | 0,910 | 0,909 |
| entropie de position seule | 0,890 | 0,879 |
| **apport specifique a la substitution** | **+0,020 [0,011–0,029]** | **+0,029 [0,020–0,039]** |

Seuil pre-enregistre : 0,05. **H5 est rejetee aux deux tailles.**

L'apport est statistiquement distinguable de zero (p > 0 = 1,000 sur 10 000
reechantillonnages) mais tres faible. Pour le quantifier il faut raisonner **au-dessus du
hasard** : une AUROC de 0,5 ne discrimine rien, donc le rapport brut 0,890/0,910
surestimerait la part positionnelle. En normalisant,
(0,890 − 0,5) / (0,910 − 0,5) = **95,2 %** pour le 650M, **92,8 %** pour le 3B
(`part_positionnelle_au_dessus_du_hasard` dans `results/verdicts.json`).

**Comment lire ce 95,2 %, et comment ne pas le lire.** Entropie et log-odds sortent de la
**meme distribution masquee** : ce n'est pas une ligne de base independante mais une
**ablation emboitee**. Une position tres contrainte produit mecaniquement un log-odds
important pour *n'importe quelle* substitution, si bien que les deux quantites sont
couplees par construction. L'enonce defendable est donc : **une statistique derivee de la
seule position recupere 95 % du pouvoir discriminant au-dessus du hasard** — et non
« 95 % du signal est positionnel » au sens d'une decomposition propre. La difference n'est
pas cosmetique, et la section suivante la tranche par une mesure qui ne souffre pas de ce
couplage.

**Pourquoi cela compte au-dela de la metrique.** Un laboratoire de diagnostic ne demande
jamais « cette position est-elle importante ? » — il demande « **ce changement-ci
est-il delétère ?** ». C'est precisement la part du signal ou ESM-2 n'apporte presque rien
sur ce panel. Un modele peut donc afficher une AUROC de 0,910 tout en etant peu informatif
sur la question reellement posee.

Deux autres consequences. D'abord, pour seulement **trier des positions**, un calcul
d'entropie suffit et coute la meme passe avant. Ensuite, cela **affaiblit l'argument**
selon lequel un modele de langage de proteines apporterait une comprehension fine de l'effet
d'un variant : sur ce panel, ce qu'il apporte ressemble beaucoup a une mesure de
conservation positionnelle apprise. Le lien avec la circularite est direct (section 6.3).

### Le test qui tranche : isoler le signal de substitution

**Analyse descriptive et post-hoc**, ajoutee apres avoir vu les resultats de H5. Elle ne
teste aucune hypothese pre-enregistree et ne deplace aucun seuil (amendement, QUESTION.md
section 11). `scripts/07_substitution_signal.py`.

L'idee est simple. On se restreint aux **positions portant a la fois un variant pathogene
et un variant benin** etiquetes, et on ne compare que des paires issues de **la meme
position**. L'information positionnelle y est alors **constante par construction** : meme
residu sauvage, meme contexte, meme entropie. Tout pouvoir discriminant qui subsiste est du
**signal de substitution pur**. Controle de coherence du code : l'entropie de position y
vaut exactement **0,500**, comme elle le doit.

**Le resultat principal est le denominateur, pas l'AUROC.**

| | |
|---|---|
| positions etiquetees sur le panel | **1 425** |
| positions portant les **deux** classes | **12** (0,8 %) |
| variants concernes | 33 sur 2 002 (1,6 %) |
| paires pathogene/benin exploitables | **21** |

**Sur 1 425 positions etiquetees, 12 seulement permettent de poser la question clinique.**
Autrement dit, la question « ce changement-ci est-il delétère ? », par opposition a « cette
position est-elle importante ? », est **a peine testable avec ClinVar** a >= 2 etoiles, et
cela ne depend d'aucun modele. C'est une limite de l'archive, pas des predicteurs.

**Ce qu'on ne peut pas conclure sur les modeles.** Sur ces 21 paires :

| Predicteur | AUROC intra-position | IC 95 % (bootstrap sur les positions) |
|---|---|---|
| ESM-2 650M | 1,000 | [1,000 ; 1,000] |
| ESM-2 3B | 0,905 | [0,762 ; 1,000] |
| BLOSUM62 | 0,952 | [0,824 ; 1,000] |
| Grantham | 0,857 | [0,647 ; 0,967] |
| entropie de position | **0,500** | [0,500 ; 0,500] *(controle)* |

Ces chiffres **ne permettent aucune comparaison entre predicteurs**. L'intervalle
[1,000 ; 1,000] d'ESM-2 650M n'est pas une marque de precision : il signifie que le modele
ordonne correctement les 21 paires dans chaque reechantillonnage, ce qu'un bootstrap sur
12 positions ne peut pas distinguer du hasard. BLOSUM62, qui n'utilise ni position ni
proteine, atteint 0,952 sur les memes paires. Et le 650M (1,000) contre le 3B (0,905) sur
des paires identiques est du bruit pur. **A ce n, le benchmark ne tranche rien.**

**Biais d'ascertainment, a declarer.** ClinVar concentre ses etiquettes sur quelques
positions tres etudiees — les hotspots de TP53, par exemple. L'entropie seule peut donc
bien fonctionner simplement parce que le jeu etiquete est concentre sur des positions
notoirement contraintes, ou toute substitution est delétère. Le test ci-dessus y repond en
partie, en neutralisant la position ; mais il n'y repond qu'a hauteur de 12 positions.

**Ce qu'il faut en retenir.** Le 95,2 % de H5 dit qu'une statistique positionnelle suffit a
reproduire presque tout le classement. Le test ci-dessus dit pourquoi on ne peut pas
facilement aller plus loin : **les donnees cliniques publiques ne contiennent presque pas
le contraste qu'il faudrait** pour mesurer le signal de substitution. Les deux se
completent, et le second est le plus utile a qui voudrait concevoir un meilleur benchmark.

### L'echelle n'aide pas

| | 650M | 3B | ecart |
|---|---|---|---|
| AUROC poolee | 0,910 | 0,909 | −0,001 |
| mediane intra-gene | 0,906 | 0,892 | **−0,014** |

Seuil pre-enregistre : +0,02. **H6 est rejetee** — et l'ecart est *negatif*. Un modele
4,6 fois plus gros, 2,3 fois plus lent (445 s contre 196 s) et 3,5 fois plus gourmand en
VRAM (5,69 contre 1,62 Gio) ne fait pas mieux ici, il fait legerement moins bien en
intra-gene.

**Ce n'est pas une decouverte, c'est une replication — dans un domaine nouveau.** Que
650M egale ou depasse 3B et 15B en prediction d'effet de variant est **deja rapporte** :
un preprint de 2025 sur le passage a l'echelle des modeles de langage proteiques
(`10.1101/2025.04.25.650688`) le constate en Spearman, et des travaux de 2026 situent le
pic de la famille entre 650M et 3B. La litterature decrit un **plateau avec legere baisse**,
l'*inverse scaling* franc ne valant guere que pour 15B.

La formulation prudente est donc : **aucun gain au-dela de 650M**, et non « le 3B fait
moins bien ». Mon −0,014 intra-gene est coherent avec un plateau, pas avec une degradation.
Ce que ce travail ajoute est etroit mais reel : ces resultats portent sur des **essais
DMS**, alors qu'il s'agit ici d'**etiquettes cliniques evaluees en intra-gene**. C'est une
**extension de domaine** d'un resultat connu.

ProteinGym le montre d'ailleurs sur sa propre table DMS :

| Modele | Spearman moyen (ProteinGym DMS) | Rang |
|---|---|---|
| ESM2 (650M) | **0,414** | 15 |
| ESM2 (3B) | 0,406 | 18 |
| ESM2 (15B) | 0,401 | 19 |
| ESM2 (150M) | 0,387 | 25 |

La performance **ne progresse pas** de 650M a 15B. Conclusion pratique, et c'est la seule
que ces chiffres autorisent : **au-dela de 650M, agrandir ESM-2 ne sert pas la prediction
d'effet de variant** — ni sur des essais DMS, ni sur des etiquettes cliniques en intra-gene.
Pour un budget VRAM donne, le 650M (1,62 Gio) est le bon choix face au 3B (5,69 Gio). **H7 est atteinte** : le verdict de H3 est identique aux deux tailles, donc la
conclusion « ESM-2 bat largement les bases naives » ne depend pas de la taille choisie.

À noter tout de même, le 3B deplace la repartition du signal : son apport specifique a la
substitution est plus grand (+0,029 contre +0,020), et son entropie de position seule est
plus faible (0,879 contre 0,890). L'echelle semble donc acheter un peu de finesse sur la
substitution, mais pas assez pour compenser ailleurs.

---

## 6. Circularite : le piege central

Si un modele a vu ClinVar a l'entrainement, le benchmark ne mesure rien. Trois niveaux,
du plus connu au plus insidieux.

### 6.1 Circularite de type 1 et 2 — ecartee par construction

Le meme variant, ou la meme proteine, present a la fois dans l'entrainement et dans le
test. **ESM-2 en est exempt** : il est entraine sur UniRef, des sequences proteiques
seules, sans aucune etiquette clinique, et son objectif est la reconstruction d'acides
amines masques. Il ne peut pas avoir memorise une etiquette ClinVar qui n'a jamais fait
partie de son signal d'apprentissage. C'est la raison du choix de ce modele en premier.

Une nuance subsiste : ESM-2 a certainement vu les sequences **sauvages** de TP53, BRCA1 et
de leurs homologues. Mais c'est le mecanisme meme de la methode, pas une fuite : la
contrainte evolutive observee sur les homologues *est* le signal. Aucune information sur
la classification clinique des variants humains n'y transite.

### 6.2 Confusion par l'identite du gene — mesuree et controlee

Un preprint d'aout 2026 a etabli qu'un predicteur **n'utilisant aucune information sur le
variant** — seulement la fraction de pathogenes de son gene — atteint une AUROC de **0,921**
sur ClinVar entier, et que les predicteurs supervises ne le depassent que de 0,036 a 0,044.
Autrement dit, une grande part des scores publies mesure « dans quel gene sommes-nous »
plutot que « ce variant est-il delétère ».

Ce null est implemente ici (`gene_null`, validation croisee a 10 plis, seed 0) :

- **Sur ce panel, il atteint 0,800 [0,780–0,819]**, soit nettement moins que les 0,921
  rapportes a l'echelle de ClinVar entier. C'est attendu et coherent : 14 genes portent
  beaucoup moins d'information de gene que 13 195. Le confondant est donc **plus faible
  ici**, ce qui rend ce panel plus favorable a une mesure honnete.
- **ESM-2 le depasse de +0,110 [0,088–0,131]** (H4 atteint, seuil 0,03).

  Ce +0,110 appelle une comparaison tentante, qu'il faut poser **avec sa reserve**. Chez
  eux, verbatim : « Every method lies between 0.036 and 0.044 above the null » — pour des
  predicteurs **supervises**, entraines sur des etiquettes cliniques. Ici, un modele qui
  n'a **jamais vu ClinVar** depasse le null de deux a trois fois plus.

  **Ce qu'on ne peut pas en conclure.** Les deux marges ne sont pas comparables terme a
  terme, et pas seulement parce que les panels different. La raison est mecanique : mon
  null est **plus faible** (0,800 contre 0,921), parce que 14 genes portent bien moins
  d'information de gene que 13 195. Une marge se mesure au-dessus d'un plancher, et mon
  plancher est plus bas ; une partie de l'ecart de +0,110 n'est donc qu'un effet de
  cadrage. Les plafonds different aussi.

  **Ce qu'on peut en dire.** ESM-2 ne *peut pas* avoir appris la fraction pathogene par
  gene, puisqu'aucune etiquette clinique n'est entree dans son entrainement : sa marge
  au-dessus du null est acquise autrement que par ce raccourci. L'hypothese qu'une
  supervision sur ClinVar **couterait** de l'information propre au variant, en apprenant
  l'identite du gene a la place, est compatible avec ces chiffres mais **n'est pas testee
  ici** : il faudrait evaluer supervises et non-supervises sur le *meme* panel, ce que ce
  travail ne fait pas. C'est note comme piste, pas comme resultat.
- Surtout, la **metrique primaire est l'AUROC intra-gene**, dans laquelle la base de
  pathogenicite du gene est constante par construction et ne peut donc rien apporter. Les
  chiffres de la section 4 sont immunises contre ce confondant.

### 6.3 Circularite par les criteres ACMG — reelle, et non corrigeable ici

C'est celle dont on parle le moins, et c'est la plus genante. Les laboratoires qui deposent
dans ClinVar appliquent les criteres ACMG/AMP, qui comprennent **PP3** (« preuve
computationnelle en faveur d'un effet delétère ») et **BP4** (son inverse). Une partie des
etiquettes de ClinVar a donc ete etablie **en s'appuyant sur des predicteurs in silico**.

Aucun filtre sur `review_status` n'elimine cela : un variant 3 etoiles peut parfaitement
avoir ete classe avec PP3 dans son faisceau d'arguments. Et `variant_summary.txt.gz` ne
contient pas le detail des criteres invoques, donc **le biais n'est ni mesurable ni
corrigeable avec les donnees publiques utilisees ici**. Il affecte ce benchmark comme il
affecte tous les benchmarks ClinVar.

Deux attenuations, et une aggravation :

- *Attenuation.* ESM-2 n'est pas lui-meme un des predicteurs couramment invoques pour PP3
  (ce sont plutot REVEL, CADD, PolyPhen-2, SIFT). La contamination est indirecte.
- *Attenuation.* Les criteres ACMG plafonnent le poids de PP3 a « supporting », et un
  variant 2 etoiles ou plus repose en principe sur plusieurs lignes de preuve.
- **Aggravation, et c'est le point serieux.** Les predicteurs invoques pour PP3 reposent
  massivement sur la **conservation positionnelle**. Or la section 5 montre que le signal
  d'ESM-2 sur ce panel est lui-meme **presque entierement positionnel**. Les deux ne sont
  donc pas independants : ESM-2 et les outils qui ont contribue a etiqueter ces variants
  mesurent largement la meme chose. Une partie de l'AUROC de 0,910 pourrait refleter cet
  accord entre methodes plutot qu'un accord avec la biologie.

**Ce que cela implique.** L'AUROC rapportee ici doit etre lue comme une borne
**superieure** de la performance reelle. Une validation non circulaire exigerait des
etiquettes d'origine experimentale — des campagnes de mutagenese a saturation (DMS) sur
ces memes genes — et non des classifications cliniques. C'est la suite logique de ce
travail.

---

## 7. Les VUS, en descriptif seulement

`results/vus_descriptive.json`. Les 13 834 VUS n'entrent dans aucune metrique. Situer leur
distribution reste instructif (ESM-2 650M, log-odds masque, mediane et quartiles) :

| Classe | n | Mediane | Q1 | Q3 |
|---|---|---|---|---|
| benin | 771 | −0,82 | −2,82 | +0,07 |
| **VUS** | **13 834** | **−1,31** | **−4,63** | **−0,13** |
| pathogene | 1 231 | −9,18 | −11,03 | −6,69 |

![Distributions](results/fig2_distributions.png)

La distribution des VUS est **beaucoup plus proche des benins que des pathogenes** :
41,1 % d'entre eux ont un score superieur ou egal a la mediane des benins, contre 6,7 %
qui atteignent la mediane des pathogenes. C'est coherent avec l'idee que la masse des VUS
est constituee de variants rares et sans effet marque, pour lesquels la preuve clinique
manque simplement.

**Ce que ce tableau ne dit pas.** Il ne permet de reclasser aucun variant. Aucun seuil
n'est propose ni valide, la calibration du modele n'a pas ete evaluee, et un score agrege
sur 13 834 variants ne porte aucune information sur l'un d'eux en particulier.

---

## 8. Verdicts pre-enregistres

`results/verdicts.json`. Les seuils ont ete fixes avant tout calcul.

| # | Hypothese | Seuil | Obtenu (650M) | Verdict |
|---|---|---|---|---|
| H1 | AUROC poolee >= 0,80 | 0,80 | **0,910** | atteint |
| H2 | etendue de l'AUROC par gene > 0,15 | 0,15 | **0,089** | **rejetee** |
| H3 | ESM-2 bat la meilleure base naive de >= 0,10 | 0,10 | **+0,231** [0,207–0,256] | atteint |
| H4 | ESM-2 bat le null d'identite de gene de >= 0,03 | 0,03 | **+0,110** [0,088–0,131] | atteint |
| H5 | log-odds bat l'entropie de position de >= 0,05 | 0,05 | **+0,020** [0,011–0,029] | **rejetee** |
| H6 | 3B bat 650M de >= 0,02 en intra-gene | 0,02 | **−0,014** | **rejetee** |
| H7 | verdict de H3 identique aux deux tailles | — | identique | atteint |

**Trois rejets sur sept.** Les hypotheses confirmees (H1, H3, H4) sont les moins
informatives : elles disent qu'ESM-2 fonctionne a peu pres comme annonce. Les rejets (H2,
H5, H6) sont le contenu de ce rapport.

### Ecarts au pre-enregistrement, declares

1. **Bootstrap porte de 2 000 a 10 000 reechantillonnages.** Meme estimateur, IC plus
   serres, aucun seuil de decision modifie. Consigne reprise de l'environnement de travail,
   notee dans `results/environment.json`.
2. **Ajout d'ESM-2 3B** (H6, H7) : amendement `c905e01`, ecrit apres que le scoring 650M a
   tourne mais **avant toute AUROC**. Le fait que le scoring avait deja tourne est declare
   dans l'amendement pour qu'un lecteur puisse juger lui-meme.
3. **Resserrement du perimetre annonce** aux 6 genes evaluables : amendement `26920a2`,
   ecrit apres lecture des **effectifs** mais avant toute AUROC. Les seuils H1–H7 sont
   inchanges.

Aucun seuil n'a ete deplace apres avoir vu un resultat.

---

## 9. Limites

**Les donnees.**
- 2 002 variants etiquetes seulement, et **6 genes evaluables**. C'est peu, et les IC par
  gene s'en ressentent (largeur typique 0,10 a 0,16).
- Les six genes evaluables sont **tous a perte de fonction**. Aucune conclusion de ce
  rapport ne porte sur les oncogenes, ni sur les genes a faible penetrance.
- Le filtre a >= 2 etoiles ecarte 18 734 variants faux-sens pour preuve insuffisante.
  C'est voulu, mais cela selectionne aussi les variants les plus etudies, donc
  probablement les plus faciles.
- Une seule isoforme canonique par gene. Les 24 variants annotes sur d'autres isoformes
  sont ecartes.

**La methode.**
- Pas de vraie ligne de base de **conservation** issue d'un alignement multiple
  d'orthologues. BLOSUM62, Grantham et l'hydrophobicite n'utilisent aucune information de
  position ; l'entropie de position d'ESM-2 n'est pas independante du modele teste. C'est
  le comparateur le plus important qui manque, et il faudrait un alignement reel pour
  trancher si ESM-2 fait mieux qu'une conservation classique.
- Pas de **calibration** evaluee (ECE, Brier). Seules des metriques de rang sont
  rapportees, ce qui ne dit rien de la fiabilite d'un score pris isolement.
- L'ablation de H5 est **emboitee** (entropie et log-odds viennent de la meme
  distribution), et le test qui la corrige ne dispose que de **12 positions**. La part
  positionnelle est donc solidement etablie comme *suffisante pour reproduire le
  classement*, mais la taille du signal de substitution **n'est pas mesurable ici**.
- L'inference fp16 n'est pas reproductible au bit pres entre systemes d'exploitation
  (ecart maximal 8,2e-02 sur les log-odds, 6,8e-06 sur l'AUROC poolee). Sans consequence
  sur les verdicts, mais a savoir avant de comparer des chiffres a la sixieme decimale.
- Un seul modele teste, en deux tailles. AlphaMissense, ESM-1v, EVE et les modeles de
  structure (Boltz, OpenFold) ne sont pas evalues — notamment parce que les predicteurs
  supervises poseraient le probleme de circularite de la section 6.1, qu'ESM-2 evite.
- Les proteines de plus de 1 022 residus sont scorees par **fenetre centree** sur la
  mutation (APC, ATM, BRCA1, BRCA2, PIK3CA). Le contexte lointain est donc perdu pour
  elles ; l'effet de ce choix n'a pas ete quantifie.

**La portee.**
- La circularite ACMG (section 6.3) n'est pas corrigeable avec ces donnees et rend
  l'AUROC rapportee une **borne superieure**.
- Resultats preliminaires, non revus par les pairs. **Aucune conclusion clinique.**

---

## 10. Suites possibles

Par ordre d'interet decroissant, de mon point de vue :

1. **Validation sur des etiquettes experimentales (DMS)** plutot que cliniques, sur TP53,
   BRCA1 et PTEN qui disposent de campagnes de mutagenese a saturation publiees. C'est la
   seule facon de sortir de la circularite ACMG, et donc la suite la plus utile.
2. **Une vraie ligne de base de conservation** a partir d'un alignement d'orthologues, pour
   trancher la question que la section 5 laisse ouverte : ESM-2 fait-il mieux qu'une mesure
   de conservation classique, ou reproduit-il surtout celle-ci ? C'est le comparateur
   manquant le plus important, et le seul qui soit independant du modele teste.
3. **Un jeu d'evaluation concu pour le signal de substitution.** Le test de la section 5
   montre que ClinVar n'offre que 12 positions a deux classes sur 1 425. Les campagnes DMS,
   qui mesurent *toutes* les substitutions a *chaque* position, fournissent ce contraste par
   construction : c'est la source naturelle pour mesurer ce que ce rapport ne peut que
   borner.
4. **Recuperer les oncogenes par des negatifs gnomAD**, selon la recette de Lee 2026b
   (negatifs = benins ClinVar **ou** frequence allelique gnomAD >= 0,001 sans signal
   positif). Cela restaurerait la diversite de mecanisme perdue (section 2.1) et rendrait
   KRAS et PIK3CA evaluables. **Ecarte ici volontairement** : l'idee est arrivee apres le
   calcul des premieres AUROC, et changer le jeu d'evaluation a ce stade aurait ete de la
   flexibilite post-hoc, precisement ce que le pre-enregistrement interdit. Cela demande
   aussi d'assumer un decalage d'ascertainment entre positifs somatiques et negatifs
   germinaux, que Lee reconnait lui-meme comme une limite. A faire proprement, en
   pre-enregistrant a nouveau.
5. **Etendre le panel** aux genes a forte annotation hors cancer, pour tester si
   l'uniformite observee (H2 rejetee) tient au-dela de six genes a perte de fonction.
6. **Stratifier par domaine proteique** plutot que par gene — par exemple le domaine de
   liaison a l'ADN de TP53 contre ses regions desordonnees. C'est la stratification que les
   effectifs actuels ne permettent pas, et celle ou une heterogeneite serait la plus
   plausible.

---

## Reproduire

```powershell
.\run_all.ps1
```

Environnement, seeds et versions : `results/environment.json`, `requirements.txt`,
[`SETUP.md`](SETUP.md). Provenance des donnees et MD5 : `results/data_provenance.json`.
Le chemin GPU des metriques est valide contre un chemin CPU en float64 avant toute
production de chiffres (`python -I scripts/metrics.py`).

**Reproduction croisee Windows / WSL2.** Le harnais a ete rejoue sous WSL2 (Ubuntu 24.04,
memes versions epinglees). Il faut distinguer deux regimes, et le second est une limite
reelle qu'il serait malhonnete de taire.

*Ce qui est identique octet pour octet* (apres normalisation des fins de ligne) : la
construction du jeu de donnees — journal de filtrage des 9 364 263 lignes de ClinVar,
composition par gene, et MD5 de `variants.csv` (`91ec5a96141c4e054043990f1b36b23a`) — ainsi
que toutes les metriques calculees a partir de scores donnes, bootstrap GPU a 10 000
reechantillonnages compris (ecart maximal **0,00e+00**). Sous Linux, le test de concordance
recoupe en plus les metriques avec scikit-learn (0,00e+00 sur AUROC et AUPRC), controle
impossible sous Windows.

*Ce qui ne l'est pas* : **l'inference ESM-2 en fp16 n'est pas reproductible au bit pres
d'un systeme a l'autre.** En rejouant le scoring du 650M sous Linux, 3,9 % seulement des
log-odds sont strictement identiques, l'ecart median est de 3,9e-03 et l'ecart maximal de
**8,2e-02**. C'est le comportement attendu : le choix des noyaux cuBLAS et l'ordre des
reductions different, et le fp16 n'a pas la marge pour absorber cela.

L'inference reste en revanche **deterministe sur un meme systeme** : rejouer le scoring
sous Windows redonne des metriques strictement identiques. La variabilite est
inter-plateforme, pas aleatoire.

*Ce que cela change aux conclusions : rien de mesurable.* L'AUROC poolee passe de
0,909685586676 a 0,909692435262, soit **6,8e-06** d'ecart ; l'ecart maximal sur une AUROC
par gene est de 6,8e-04 et la mediane intra-gene bouge de 4,7e-05. La marge la plus serree
entre un resultat et son seuil pre-enregistre est de **0,0202** (H2 a 3B), soit environ
**2 000 fois** la variabilite inter-plateforme. Aucun verdict ne bascule. Les chiffres
publies dans ce rapport sont ceux de l'execution Windows ; la troisieme decimale est
stable, la sixieme ne l'est pas, et aucune conclusion ne repose sur la sixieme.

**Materiel.** RTX 5090 (Blackwell sm_120), 211 TFLOPS fp16 mesures sous Windows,
196 TFLOPS sous WSL2. Scoring de 9 651
positions masquees : **196 s** pour le 650M (1,62 Gio de VRAM), **445 s** pour le 3B
(5,69 Gio). Le benchmark entier tient tres largement dans 32 Go — c'est ClinVar qui
limite ce travail, pas le GPU.
