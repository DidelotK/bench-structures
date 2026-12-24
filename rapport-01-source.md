# Rapport 01 — ESM-2 en zero-shot sur les variants faux-sens de genes du cancer

**Date** : 2026-12-19 · **Statut** : resultats preliminaires, non revus par les pairs
**Pre-enregistrement** : [`QUESTION.md`](QUESTION.md), commite avant tout calcul (`76cd8cb`)
**Tous les chiffres** proviennent de `results/*.json`, produits par `scripts/`, **a une
exception pres, declaree** : le temps de scoring de 196 s du 650M, cite ici et dans
`QUESTION.md` et `SETUP.md`, est celui de l'execution Windows d'origine et ne figure plus
dans aucun fichier de `results/`, une re-execution ulterieure y ayant inscrit 159,1 s (voir
la section « Reproduire »). `.\run_all.ps1` rejoue l'ensemble.

Ce depot n'a pas de verificateur automatique qui confronte chaque nombre publie a sa cle de
fichier : l'exception ci-dessus a ete trouvee par relecture, et rien ne garantit qu'elle soit
la seule.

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

Mais **trois hypotheses sur sept sont rejetees** — dont deux des cinq pre-enregistrees (H2
et H5), la troisieme (H6) ayant ete ajoutee par amendement — et ce sont elles qui portent
l'information :

1. **L'etendue de l'AUROC par gene est de 0,089, sous le seuil pre-enregistre de 0,15.**
   H2 est donc rejetee sur son critere. **Mais la lecture que ce rapport en donnait —
   « la performance n'est pas heterogene » — etait fausse, et la section 8bis la corrige :**
   le seuil n'etait pas calibre, et les vrais tests d'heterogeneite ne soutiennent pas
   l'homogeneite. A 3B ils soutiennent **l'heterogeneite**.
2. **Le signal d'ESM-2 est presque entierement positionnel.** Une ablation qui ignore
   *quelle* substitution est en jeu et ne retient que « cette position est-elle
   contrainte ? » atteint deja 0,890. Le log-odds complet n'ajoute que
   **+0,020** : **une statistique derivee de la seule position recupere 95 % du pouvoir
   discriminant au-dessus du hasard**. Ce n'est pas une decomposition propre du signal —
   entropie et log-odds sortent de la meme distribution masquee, voir la section 3 — et
   l'enoncer comme « 95 % du signal est purement positionnel » n'est pas defendable. Le
   modele sait *ou* les mutations comptent, a peine *lesquelles*.
   *(L'intervalle publie ici, [0,011–0,029], etait trop etroit : groupe par gene comme le
   pre-enregistrement l'annoncait, il devient [−0,003 ; 0,048] et **inclut
   zero**. Voir 8bis. Le rapport 0,890 / 0,910, lui, ne bouge pas.)*
3. **Passer de 650M a 3B n'apporte aucun gain** : la mediane intra-gene bouge de −0,014.
   Deja connu sur des essais DMS ; ce travail l'etend aux etiquettes cliniques en
   intra-gene.

Un test post-hoc precise le point 2 en neutralisant la position : **sur 1 425 positions
etiquetees, 12 seulement (0,8 %) portent a la fois un variant pathogene et un variant
benin**. La question clinique « ce changement-ci est-il delétère ? » est donc a peine
testable avec ClinVar, independamment de tout modele — et les 21 paires disponibles ne
permettent de departager aucun predicteur.

Resultat supplementaire, independant de tout modele : **8 genes du panel sur 14 ne sont
pas evaluables** au seuil de 20 variants par classe. **Cinq** le sont faute de variants
benins annotes — dont les deux oncogenes (84 pathogenes pour **3** benins au total), ainsi
que PTEN (187 pour 6) et VHL (104 pour 8). Les **trois** autres sortent par l'autre bout,
faute de variants *pathogenes* : APC (14 pathogenes pour 42 benins), CDH1 (15 pour 76) et
RB1 (17 pour 34), qui sont justement les trois plus fortes fractions de benins du panel.
Les predicteurs sont utilises en diagnostic sur ces genes alors qu'aucun benchmark ClinVar
ne peut les y evaluer.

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
<!-- @couvert 2 : Le jeu d'evaluation -->

Construit par `scripts/02_build_dataset.py`, journal complet dans
`results/dataset_filtering.json`.

| Etape | Lignes restantes |
|---|---|
| ClinVar `variant_summary.txt.gz` (MD5 `{{P.clinvar.md5|s}}`) | {{F.00_lignes_brutes|n}} |
| dans le panel de {{C.n_genes|n}} genes | {{F.03_dans_panel|n}} |
| GRCh38, SNV, faux-sens `p.Xaa###Yaa` | {{F.08_faux_sens|n}} |
| classification non ambigue (ni *conflicting*, ni P et B melanges) | {{F.08_faux_sens - F.09_ambigu - F.10_autre_classification|n}} |
| **niveau de preuve >= 2 etoiles** | {{F.12_preuve_suffisante|n}} |
| residu sauvage concordant avec la sequence UniProt canonique | {{F.15_retenu_avant_dedup|n}} ({{F.15_retenu_avant_dedup / F.12_preuve_suffisante|%2}}) |
| apres deduplication et mise de cote des VUS | **{{C.n_variants_etiquetes|n}} etiquetes + {{C.n_vus|n}} VUS** |

**{{C.n_pathogene|n}} pathogenes / {{C.n_benin|n}} benins**, prevalence {{C.prevalence_pathogene_globale|3}}, desequilibre {{C.ratio_desequilibre|1}}:1 au global — mais
tres inegal selon les genes, ce qui est le point important ci-dessous. Les {{F.14_residu_discordant|n}} discordances
de residu ({{F.14_residu_discordant / F.12_preuve_suffisante|%2}}) viennent de variants annotes sur une isoforme differente de la
canonique ; ils sont ecartes plutot que forces.

**Les VUS sont mis de cote** et n'entrent dans aucune metrique : un variant de
signification incertaine n'a pas d'etiquette de verite, on ne peut rien calculer dessus.
Ils sont {{C.n_vus|n}}, soit **{{G.ratio_vus_global|1}} fois plus nombreux que les variants etiquetes**.

### 2.1 Le trou d'evaluabilite : un resultat en soi

`results/oncogene_gap.json`. Seuls **{{G.n_evaluables_20|n}} genes sur {{G.n_genes_panel|n}}** atteignent 20 variants par classe :

| Role | Genes | Pathogenes | Benins | Fraction de benins | Evaluables |
|---|---|---|---|---|---|
| suppresseur de tumeur | {{G.par_role.suppresseur.n_genes|n}} | {{G.par_role.suppresseur.n_pathogene|n}} | {{G.par_role.suppresseur.n_benin|n}} | {{G.par_role.suppresseur.fraction_benins|%1}} | {{G.par_role.suppresseur.n_evaluables_20|n}} |
| reparation des mesappariements | {{G.par_role.reparation MMR.n_genes|n}} | {{G.par_role.reparation MMR.n_pathogene|n}} | {{G.par_role.reparation MMR.n_benin|n}} | {{G.par_role.reparation MMR.fraction_benins|%1}} | {{G.par_role.reparation MMR.n_evaluables_20|n}} |
| **oncogene** | {{G.par_role.oncogene.n_genes|n}} | {{G.par_role.oncogene.n_pathogene|n}} | **{{G.par_role.oncogene.n_benin|n}}** | **{{G.par_role.oncogene.fraction_benins|%1}}** | **{{G.par_role.oncogene.n_evaluables_20|n}}** |

{{G.par_gene.5.gene|s}} compte **{{G.par_gene.5.n_pathogene|n}} pathogenes et {{G.par_gene.5.n_benin|n}} benin**. {{G.par_gene.8.gene|s}}, {{G.par_gene.8.n_pathogene|n}} contre {{G.par_gene.8.n_benin|n}}.

L'explication tentante est « oncogenes contre suppresseurs », mais **elle ne survit pas aux
donnees** : PTEN ({{C.par_gene.PTEN.n_pathogene|n}}/{{C.par_gene.PTEN.n_benin|n}}), VHL ({{C.par_gene.VHL.n_pathogene|n}}/{{C.par_gene.VHL.n_benin|n}}) et STK11 ({{C.par_gene.STK11.n_pathogene|n}}/{{C.par_gene.STK11.n_benin|n}}) sont des suppresseurs et sortent eux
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
d'etiquettes ClinVar a >= 2 etoiles** sur un panel restreint ({{G.par_role.oncogene.n_benin|n}} benins pour {{G.par_role.oncogene.n_pathogene|n}} pathogenes),
et la demonstration chiffree qu'abaisser le seuil d'evaluabilite pour compenser produit du
bruit (ci-dessous).

**Pourquoi ne pas abaisser le seuil a 3 par classe ?** Parce que le resultat devient du
bruit. En relachant le seuil on recupere {{C.genes_evaluables_3_par_classe|c}} genes sur {{C.n_genes|n}}, et l'etendue des AUROC passe de
{{V.H2_t33.obtenu|3}} a **{{M.intra_gene_weak.score_esm.etendue|3}}** :

| Gene | AUROC | IC 95 % | Benins |
|---|---|---|---|
| PTEN | **{{M.per_gene_weak.PTEN.predicteurs.score_esm.auroc|3}}** | [{{M.per_gene_weak.PTEN.predicteurs.score_esm.ci_low|3}}–{{M.per_gene_weak.PTEN.predicteurs.score_esm.ci_high|3}}] | {{M.per_gene_weak.PTEN.n_benin|n}} |
| PIK3CA | **{{M.per_gene_weak.PIK3CA.predicteurs.score_esm.auroc|3}}** | [{{M.per_gene_weak.PIK3CA.predicteurs.score_esm.ci_low|3}}–{{M.per_gene_weak.PIK3CA.predicteurs.score_esm.ci_high|3}}] | {{M.per_gene_weak.PIK3CA.n_benin|n}} |

Un intervalle de confiance large de {{M.per_gene_weak.PIK3CA.predicteurs.score_esm.ci_high - M.per_gene_weak.PIK3CA.predicteurs.score_esm.ci_low|2}}, et une AUROC parfaite sur six points. Ces deux
lignes-la ne mesurent rien. Elles sont rapportees ici **a titre de demonstration du piege**,
et sont exclues de la metrique primaire (`per_gene_weak` dans les JSON, toujours separe).

*(Correction du 2026-12-22 : les deux lignes ci-dessus sont le maximum et le minimum du
sous-ensemble relache, choix que rien dans le pre-enregistrement ne prevoyait. Le
sous-ensemble en compte **douze**, et les voici tous, puisque n'en montrer que les deux
extremes rend le piege plus spectaculaire qu'il n'est : APC {{M.per_gene_weak.APC.predicteurs.score_esm.auroc|3}} · ATM {{M.per_gene_weak.ATM.predicteurs.score_esm.auroc|3}} · BRCA1 {{M.per_gene_weak.BRCA1.predicteurs.score_esm.auroc|3}}
· BRCA2 {{M.per_gene_weak.BRCA2.predicteurs.score_esm.auroc|3}} · CDH1 {{M.per_gene_weak.CDH1.predicteurs.score_esm.auroc|3}} · MLH1 {{M.per_gene_weak.MLH1.predicteurs.score_esm.auroc|3}} · MSH2 {{M.per_gene_weak.MSH2.predicteurs.score_esm.auroc|3}} · PIK3CA {{M.per_gene_weak.PIK3CA.predicteurs.score_esm.auroc|3}} · PTEN {{M.per_gene_weak.PTEN.predicteurs.score_esm.auroc|3}} · RB1 {{M.per_gene_weak.RB1.predicteurs.score_esm.auroc|3}}
· TP53 {{M.per_gene_weak.TP53.predicteurs.score_esm.auroc|3}} · VHL {{M.per_gene_weak.VHL.predicteurs.score_esm.auroc|3}}. Leur mediane vaut **{{M.intra_gene_weak.score_esm.mediane|3}}**, soit presque celle du jeu primaire
({{M.intra_gene.score_esm.mediane|3}}) : les dix lignes qui n'etaient pas montrees ne ressemblent donc pas a du bruit, et
l'argument de cette section vaut pour les deux genes a tres peu de benins, non pour le
sous-ensemble entier. `QUESTION.md` promettait par ailleurs un tableau separe pour ces
genes ; il n'avait pas ete ecrit.)*
<!-- @fin 2 -->

---

## 3. Resultats globaux
<!-- @couvert 3 : Resultats globaux -->

`results/metrics_esm2_t33_650M_UR50D.json`. IC a 95 % par bootstrap stratifie, **{{M.n_boot|n}}
reechantillonnages, seed {{M.seed|n}}**.

| Predicteur | AUROC | IC 95 % | AUPRC | AUPRC au hasard |
|---|---|---|---|---|
| **ESM-2 650M (log-odds masque)** | **{{M.pooled.score_esm.auroc|3}}** | [{{M.pooled.score_esm.ci_low|3}}–{{M.pooled.score_esm.ci_high|3}}] | {{M.pooled.score_esm.auprc|3}} | {{M.pooled.score_esm.auprc_baseline|3}} |
| ESM-2 3B (log-odds masque) | {{N.pooled.score_esm.auroc|3}} | [{{N.pooled.score_esm.ci_low|3}}–{{N.pooled.score_esm.ci_high|3}}] | {{N.pooled.score_esm.auprc|3}} | {{N.pooled.score_esm.auprc_baseline|3}} |
| *entropie de position ESM-2 650M (ablation)* | *{{M.pooled.score_pos_entropy.auroc|3}}* | *[{{M.pooled.score_pos_entropy.ci_low|3}}–{{M.pooled.score_pos_entropy.ci_high|3}}]* | *{{M.pooled.score_pos_entropy.auprc|3}}* | {{M.pooled.score_pos_entropy.auprc_baseline|3}} |
| **null d'identite de gene** (VC 10 plis) | **{{M.pooled.score_gene_null.auroc|3}}** | [{{M.pooled.score_gene_null.ci_low|3}}–{{M.pooled.score_gene_null.ci_high|3}}] | {{M.pooled.score_gene_null.auprc|3}} | {{M.pooled.score_gene_null.auprc_baseline|3}} |
| BLOSUM62 (naif) | {{M.pooled.score_blosum62.auroc|3}} | [{{M.pooled.score_blosum62.ci_low|3}}–{{M.pooled.score_blosum62.ci_high|3}}] | {{M.pooled.score_blosum62.auprc|3}} | {{M.pooled.score_blosum62.auprc_baseline|3}} |
| distance de Grantham (naif) | {{M.pooled.score_grantham.auroc|3}} | [{{M.pooled.score_grantham.ci_low|3}}–{{M.pooled.score_grantham.ci_high|3}}] | {{M.pooled.score_grantham.auprc|3}} | {{M.pooled.score_grantham.auprc_baseline|3}} |
| variation d'hydrophobicite (naif) | {{M.pooled.score_hydropathy.auroc|3}} | [{{M.pooled.score_hydropathy.ci_low|3}}–{{M.pooled.score_hydropathy.ci_high|3}}] | {{M.pooled.score_hydropathy.auprc|3}} | {{M.pooled.score_hydropathy.auprc_baseline|3}} |

Les AUPRC sont toujours donnees avec leur ligne de base (la prevalence), sans quoi elles
ne veulent rien dire : {{M.pooled.score_blosum62.auprc|3}} pour BLOSUM62 peut sembler bon, mais le hasard donne deja
{{M.pooled.score_blosum62.auprc_baseline|3}} sur un jeu a {{M.prevalence|%1}} de pathogenes.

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
| **Ce travail** | AUROC, {{M.n_variants|n}} variants, {{C.n_genes|n}} genes du cancer, >= 2 etoiles | **{{M.pooled.score_esm.auroc|3}} [{{M.pooled.score_esm.ci_low|3}}–{{M.pooled.score_esm.ci_high|3}}]** |

Le seul point de comparaison reel est donc arXiv 2405.06729, et il n'est **pas comparable
terme a terme** : jeu ClinVar distinct, filtres d'inclusion differents, niveaux de preuve
et equilibre de classes differents. Un benchmark ne se compare qu'a un benchmark defini sur
le meme perimetre. L'ecart de +0,026 entre 0,884 et {{M.pooled.score_esm.auroc|3}} est donc **ininterpretable** en
l'etat, et ce rapport n'en tire rien.

**H1 est atteint** ({{V.H1_t33.obtenu|3}} contre un seuil de {{V.H1_t33.seuil|2}}). Ce seuil avait ete fixe a l'aveugle et
tient par lui-meme : il ne dependait pas de l'ancrage externe, et la correction de citation
ci-dessus ne le deplace pas. En revanche, la clause de H1 qui prevoyait « de rapporter
l'ecart aux ~0,88 publies » n'a plus d'objet, puisque cette valeur de reference n'existe pas
pour ESM-2.
<!-- @fin 3 -->

---

## 4. Par gene : l'hypothese centrale est rejetee
<!-- @couvert 4 : Par gene -->

![AUROC par gene](results/fig1_auroc_par_gene.png)

AUROC intra-gene, six genes a >= 20 variants par classe. La colonne 3B est donnee ici aussi,
parce que c'est sur elle que la section 8bis conclut a une heterogeneite soutenue :

| Gene | Role | n | Patho | Benin | Prevalence | AUROC 650M | IC 95 % (650M) | AUROC 3B |
|---|---|---|---|---|---|---|---|---|
| MLH1 | {{M.per_gene.MLH1.role|s}} | {{M.per_gene.MLH1.n|n}} | {{M.per_gene.MLH1.n_pathogene|n}} | {{M.per_gene.MLH1.n_benin|n}} | {{M.per_gene.MLH1.prevalence|2}} | {{M.per_gene.MLH1.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.MLH1.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.MLH1.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.MLH1.predicteurs.score_esm.auroc|3}} |
| ATM | {{M.per_gene.ATM.role|s}} | {{M.per_gene.ATM.n|n}} | {{M.per_gene.ATM.n_pathogene|n}} | {{M.per_gene.ATM.n_benin|n}} | {{M.per_gene.ATM.prevalence|2}} | {{M.per_gene.ATM.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.ATM.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.ATM.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.ATM.predicteurs.score_esm.auroc|3}} |
| BRCA2 | {{M.per_gene.BRCA2.role|s}} | {{M.per_gene.BRCA2.n|n}} | {{M.per_gene.BRCA2.n_pathogene|n}} | {{M.per_gene.BRCA2.n_benin|n}} | {{M.per_gene.BRCA2.prevalence|2}} | {{M.per_gene.BRCA2.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.BRCA2.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.BRCA2.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.BRCA2.predicteurs.score_esm.auroc|3}} |
| MSH2 | {{M.per_gene.MSH2.role|s}} | {{M.per_gene.MSH2.n|n}} | {{M.per_gene.MSH2.n_pathogene|n}} | {{M.per_gene.MSH2.n_benin|n}} | {{M.per_gene.MSH2.prevalence|2}} | {{M.per_gene.MSH2.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.MSH2.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.MSH2.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.MSH2.predicteurs.score_esm.auroc|3}} |
| TP53 | {{M.per_gene.TP53.role|s}} | {{M.per_gene.TP53.n|n}} | {{M.per_gene.TP53.n_pathogene|n}} | {{M.per_gene.TP53.n_benin|n}} | {{M.per_gene.TP53.prevalence|2}} | {{M.per_gene.TP53.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.TP53.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.TP53.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.TP53.predicteurs.score_esm.auroc|3}} |
| BRCA1 | {{M.per_gene.BRCA1.role|s}} | {{M.per_gene.BRCA1.n|n}} | {{M.per_gene.BRCA1.n_pathogene|n}} | {{M.per_gene.BRCA1.n_benin|n}} | {{M.per_gene.BRCA1.prevalence|2}} | {{M.per_gene.BRCA1.predicteurs.score_esm.auroc|3}} | [{{M.per_gene.BRCA1.predicteurs.score_esm.ci_low|3}}–{{M.per_gene.BRCA1.predicteurs.score_esm.ci_high|3}}] | {{N.per_gene.BRCA1.predicteurs.score_esm.auroc|3}} |

**Etendue : {{V.H2_t33.obtenu|3}} a 650M, {{V.H2_t36.obtenu|3}} a 3B.** Le seuil pre-enregistre etait {{V.H2_t33.seuil|2}}. **H2 est
rejetee aux deux tailles**, mais l'etendue du 3B en est nettement plus proche, et c'est elle
que la section 8bis reprend.

C'etait l'hypothese centrale du travail : je m'attendais a ce que la stratification par
gene revele de fortes disparites. Le seul ecart qui resiste a l'oeil est BRCA1 ({{M.per_gene.BRCA1.predicteurs.score_esm.auroc|3}})
contre MLH1 ({{M.per_gene.MLH1.predicteurs.score_esm.auroc|3}}), et les IC se touchent.

> **Correction.** Ce rapport concluait ici que « sur ces six genes, ESM-2 est uniforme ».
> **Cette conclusion n'etait pas justifiee**, et la section 8bis la remplace. L'etendue
> max − min sur six genes n'a ni esperance nulle connue ni distribution tabulee ; la
> comparer a un seuil choisi a l'avance ne distingue pas l'homogeneite reelle du manque
> de puissance. Le verdict « H2 rejetee » tient sur son critere ; **l'interpretation qui
> en etait tiree, non**.

Ce resultat a une portee limitee qu'il faut enoncer clairement : **les six genes
evaluables sont tous des genes a perte de fonction**. Ce qui est observe l'est donc
*entre suppresseurs de tumeur et genes de reparation*, pas entre mecanismes.
Comme la section 2.1 le montre, les donnees ne permettent pas de tester l'autre moitie de
la question. C'est precisement la raison pour laquelle le perimetre annonce a ete resserre
(amendement `26920a2`) plutot que la conclusion elargie.
<!-- @fin 4 -->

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
| *le meme, IC groupe par gene (8bis)* | *[−0,003 ; 0,048]* | *[0,015 ; 0,058]* |

Seuil pre-enregistre : 0,05. **H5 est rejetee aux deux tailles.**

L'apport est tres faible. Il etait annonce comme « distinguable de zero » sur la foi
d'une part de 1,000 des 10 000 reechantillonnages au-dessus de zero — une **part de
tirages positifs**, et non une p-valeur, que la redaction d'origine (« p > 0 = 1,000 »)
laissait lire a l'envers. **La section 8bis retire cette affirmation** : sous le bootstrap
correct, groupe par gene, l'IC de cet ecart a 650M inclut zero. Pour le quantifier il faut raisonner **au-dessus du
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
| hydrophobicite | 0,857 | [0,647 ; 1,000] |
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
4,6 fois plus gros, 2,8 fois plus lent (445 s contre 159 s, les deux releves actuellement
dans `results/` ; 2,3 fois si l'on retient les 196 s de l'execution Windows d'origine, voir
la note de la section « Reproduire ») et 3,5 fois plus gourmand en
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
<!-- @couvert 7 : Les VUS, en descriptif seulement -->

`results/vus_descriptive.json`. Les {{U.esm2_t33_650M_UR50D.vus.n|n}} VUS n'entrent dans aucune metrique. Situer leur
distribution reste instructif (ESM-2 650M, log-odds masque, mediane et quartiles) :

| Classe | n | Mediane | Q1 | Q3 |
|---|---|---|---|---|
| benin | {{U.esm2_t33_650M_UR50D.benin.n|n}} | {{U.esm2_t33_650M_UR50D.benin.mediane|2}} | {{U.esm2_t33_650M_UR50D.benin.q1|2}} | {{U.esm2_t33_650M_UR50D.benin.q3|+2}} |
| **VUS** | **{{U.esm2_t33_650M_UR50D.vus.n|n}}** | **{{U.esm2_t33_650M_UR50D.vus.mediane|2}}** | **{{U.esm2_t33_650M_UR50D.vus.q1|2}}** | **{{U.esm2_t33_650M_UR50D.vus.q3|+2}}** |
| pathogene | {{U.esm2_t33_650M_UR50D.pathogene.n|n}} | {{U.esm2_t33_650M_UR50D.pathogene.mediane|2}} | {{U.esm2_t33_650M_UR50D.pathogene.q1|2}} | {{U.esm2_t33_650M_UR50D.pathogene.q3|+2}} |

![Distributions](results/fig2_distributions.png)

La distribution des VUS est **beaucoup plus proche des benins que des pathogenes** :
{{U.esm2_t33_650M_UR50D.fraction_vus_au_dessus_mediane_benin|%1}} d'entre eux ont un score superieur ou egal a la mediane des benins, contre {{U.esm2_t33_650M_UR50D.fraction_vus_sous_mediane_pathogene|%1}}
qui atteignent la mediane des pathogenes. C'est coherent avec l'idee que la masse des VUS
est constituee de variants rares et sans effet marque, pour lesquels la preuve clinique
manque simplement.

**Ce que ce tableau ne dit pas.** Il ne permet de reclasser aucun variant. Aucun seuil
n'est propose ni valide, la calibration du modele n'a pas ete evaluee, et un score agrege
sur {{U.esm2_t33_650M_UR50D.vus.n|n}} variants ne porte aucune information sur l'un d'eux en particulier.
<!-- @fin 7 -->

---

## 8. Verdicts pre-enregistres
<!-- @couvert 8 : Verdicts pre-enregistres -->

`results/verdicts.json`. Les seuils ont ete fixes avant tout calcul.

| # | Hypothese | Seuil | Obtenu (650M) | Obtenu (3B) | Verdict |
|---|---|---|---|---|---|
| H1 | AUROC poolee >= {{V.H1_t33.seuil|2}} | {{V.H1_t33.seuil|2}} | **{{V.H1_t33.obtenu|3}}** | {{V.H1_t36.obtenu|3}} | atteint |
| H2 | etendue de l'AUROC par gene > {{V.H2_t33.seuil|2}} | {{V.H2_t33.seuil|2}} | **{{V.H2_t33.obtenu|3}}** | **{{V.H2_t36.obtenu|3}}** | **rejetee**, mais voir 8bis |
| H3 | ESM-2 bat la meilleure base naive de >= {{V.H3_t33.seuil|2}} | {{V.H3_t33.seuil|2}} | **{{V.H3_t33.ic_ecart_poole.delta|+3}}** [{{V.H3_t33.ic_ecart_poole.ci_low|3}}–{{V.H3_t33.ic_ecart_poole.ci_high|3}}] | {{V.H3_t36.ic_ecart_poole.delta|+3}} | atteint |
| H4 | ESM-2 bat le null d'identite de gene de >= {{V.H4_t33.seuil|2}} | {{V.H4_t33.seuil|2}} | **{{V.H4_t33.ic.delta|+3}}** [{{V.H4_t33.ic.ci_low|3}}–{{V.H4_t33.ic.ci_high|3}}] | {{V.H4_t36.ic.delta|+3}} | atteint, **fragilise par 8bis** |
| H5 | log-odds bat l'entropie de position de >= {{V.H5_t33.seuil|2}} | {{V.H5_t33.seuil|2}} | **{{V.H5_t33.ic.delta|+3}}** [{{V.H5_t33.ic.ci_low|3}}–{{V.H5_t33.ic.ci_high|3}}] | {{V.H5_t36.ic.delta|+3}} | **rejetee** |
| H6 | 3B bat 650M de >= {{V.H6.seuil|2}} en intra-gene — la grandeur mesuree est une **difference entre les deux tailles**, que ni l'une ni l'autre colonne ne recouvre : **{{V.H6.obtenu|+3}}** | {{V.H6.seuil|2}} | — | — | **rejetee** |
| H7 | verdict de H3 identique aux deux tailles | — | identique | identique | atteint |

**Trois rejets sur sept.** Les hypotheses confirmees (H1, H3, H4, H7) sont les moins
informatives : elles disent qu'ESM-2 fonctionne a peu pres comme annonce. Les rejets (H2,
H5, H6) sont le contenu de ce rapport.

Les IC indiques dans ce tableau sont ceux initialement publies, calcules par un bootstrap
stratifie **par etiquette**. La section 8bis montre qu'ils sont trop etroits et donne les
intervalles corrects.

*(Correction du 2026-12-24 : la colonne « Obtenu (3B) » de H3 annonçait
{{V.H3_t33.ic_ecart_poole.delta|+3}}, qui est la valeur de la colonne 650M
({{V.H3_t33.ic_ecart_poole.delta|5}}) recopiee d'une colonne a l'autre. La cle qui porte la
grandeur du 3B vaut {{V.H3_t36.ic_ecart_poole.delta|5}}, soit
{{V.H3_t36.ic_ecart_poole.delta|+3}}. **Le verdict n'est pas touche** : les deux depassent le
seuil de {{V.H3_t36.seuil|2}}. L'ecart a ete trouve en cablant la provenance de ce rapport par
cle declaree, et il est desormais refuse par `scripts/verifie_rapport01.py`.)*
<!-- @fin 8 -->

---

## 8bis. Correction post-publication

Cette section est **posterieure a la publication du rapport**. Elle a ete declenchee par une
relecture adverse, qui a identifie deux defauts de specification touchant des
chiffres deja affiches comme conclusions. Les deux sont reels, je les ai verifies, et ils
sont corriges ici. **Aucun seuil pre-enregistre n'est deplace** et les verdicts d'origine
restent affiches tels quels.

### A. Le seuil de H2 n'etait pas calibre

H2 comparait l'**etendue** (max − min) de l'AUROC par gene a un seuil de 0,15. Cette
statistique n'a ni esperance nulle connue ni distribution tabulee, et elle **croit avec le
nombre de genes**. Rien ne garantissait que 0,15 separe l'homogeneite de l'heterogeneite.

#### Tableau C1 — le seuil pre-enregistre de H2 n'etait pas calibre

| Predicteur | Etendue, 650M | Etendue, 3B | Franchit le seuil 0,15 ? |
|---|---:|---:|---|
| ESM-2 (log-odds masque) | 0,0895 | 0,1238 | non |
| entropie de position (ablation) | 0,1429 | 0,2363 | **oui**, a 3B |
| hydrophobicite | 0,1338 | 0,1338 | non |
| BLOSUM62 | 0,1627 | 0,1627 | **oui**, a 650M et 3B |
| Grantham | 0,1817 | 0,1817 | **oui**, a 650M et 3B |

**2 des 4 predicteurs de comparaison franchissent le seuil a 650M**, le modele primaire pre-enregistre (BLOSUM62, Grantham), **et 3 a 3B** (entropie de position, BLOSUM62, Grantham), sur le meme jeu de 6 genes. L'entropie de position n'est pas un predicteur « naif » mais une **ablation** du modele teste, dont elle n'est pas independante. Cela ne change pas l'argument : personne ne soutiendrait que BLOSUM62 ou Grantham mesurent une performance « homogene entre genes », et le seuil ne separait donc pas ce qu'il pretendait separer.

*(Correction du 2026-12-22 : la version anterieure annonçait « 3 des 4 predicteurs naifs »,
un compte qui prenait l'**union des deux tailles** sans le dire — il ne valait donc pas sur
le modele primaire — et qui rangeait l'ablation parmi les predicteurs naifs.
`scripts/10_tables_correction.py` compte desormais par taille.)*

### B. Ce que disent de vrais tests

Deux instruments remplacent le seuil : une **distribution nulle de l'etendue elle-meme**,
simulee en faisant varier chaque gene autour d'une valeur commune avec sa propre variance
d'echantillonnage ; et le **Q de Cochran** avec son I², dont la p-valeur est obtenue par
Monte-Carlo pour ne dependre d'aucune loi tabulee.

#### Tableau C2 — distribution nulle de l'etendue, et test d'heterogeneite

| Modele | Etendue observee | Etendue mediane sous homogeneite | IC 95 % du nul | p | I² | p du Q de Cochran |
|---|---:|---:|---:|---:|---:|---:|
| ESM-2, 650M | 0,0895 | 0,0633 | [0,0259 ; 0,1257] | 0,1796 | 0,550 | 0,0512 |
| ESM-2, 3B | 0,1238 | 0,0642 | [0,0257 ; 0,1294] | 0,0347 | 0,803 | 0,0001 |
| entropie de position, 650M | 0,1429 | 0,0699 | [0,0284 ; 0,1352] | 0,0156 | 0,807 | 0,0000 |
| entropie de position, 3B | 0,2363 | 0,0833 | [0,0325 ; 0,1687] | 0,0006 | 0,914 | 0,0000 |
| hydrophobicite (independant du modele) | 0,1338 | 0,0986 | [0,0425 ; 0,1824] | 0,1895 | 0,437 | 0,1194 |
| BLOSUM62 (independant du modele) | 0,1627 | 0,0961 | [0,0408 ; 0,1822] | 0,0583 | 0,734 | 0,0028 |
| Grantham (independant du modele) | 0,1817 | 0,0991 | [0,0415 ; 0,1892] | 0,0337 | 0,656 | 0,0119 |

Le nul simule des genes qui ne different **pas**, chacun avec sa propre variance d'echantillonnage. **L'etendue observee a 650M est superieure a la mediane du nul**, pas inferieure : 0,0895 est ce que l'homogeneite produit deja, et un peu plus. Le raisonnement « 0,089 < 0,15 donc homogene » etait donc faux dans son principe meme.

**Ce que les lignes des predicteurs de comparaison ajoutent**, et qui n'etait pas montre
jusqu'au 2026-12-22 : BLOSUM62 et Grantham ne franchissent pas le seuil par accident. Leur Q
de Cochran est significatif (p = 0,0028 et p = 0,0119), c'est-a-dire que leur performance est
**reellement heterogene entre genes**. Le seuil de 0,15 ne produisait donc pas un faux
positif sur eux ; il signalait une heterogeneite qui existe, pour des predicteurs dont
personne n'attend une performance homogene. L'argument de C1 reste que le seuil ne separait
pas ce qu'il pretendait separer, mais la raison en est que l'heterogeneite entre genes est la
regle sur ce jeu, et non que le seuil se trompait.

**Le raisonnement d'origine etait faux dans son principe.** L'etendue observee a 650M
(0,0895) est **superieure** a la mediane de ce que l'homogeneite produit (0,0633) : elle
n'est pas « petite », elle est ordinaire. Et a 3B, l'heterogeneite est **statistiquement
soutenue** — I² = 0,803, p = 0,0001.

> **Conclusion corrigee de H2.** A 650M, ces donnees **ne tranchent pas** : p = 0,1796 sur
> l'etendue, I² = 0,550 avec p = 0,0512 sur le Q, soit une heterogeneite suggeree mais non
> etablie. A 3B, **l'heterogeneite est soutenue**. Ecrire que « la performance n'est pas
> heterogene entre genes » etait une confusion entre absence de preuve et preuve d'absence,
> que les IC par gene — larges de 0,10 a 0,16 — rendaient d'autant plus probable.

Un indice allait deja dans ce sens plus haut dans ce rapport : en relachant le seuil
d'effectif a 12 genes, l'etendue passe de 0,089 a **0,497**. Je l'avais presente comme du
bruit ; c'est au moins autant un signe que six genes ne suffisaient pas a voir la variation.

### C. Le bootstrap n'etait pas groupe par gene

[`QUESTION.md`](QUESTION.md) ligne 75 annonce des intervalles « stratifie par gene ».
L'implementation livree dans [`scripts/metrics.py`](scripts/metrics.py) reechantillonne les
**positifs et les negatifs** separement : elle est stratifiee par **etiquette**. Le
docstring de la fonction decrit fidelement ce qu'elle fait, mais ce n'est pas ce que le
pre-enregistrement annoncait, et **l'ecart n'avait pas ete declare**.

La consequence n'est pas cosmetique : les IC publies traitent 2 002 variants comme
independants, alors que **ce rapport etablit lui-meme que l'identite de gene porte 0,800
d'AUROC a elle seule** (H4). La grappe de gene sous-estime donc la variance.

#### Tableau C3 — intervalles de confiance : par etiquette contre par grappe de gene

| Quantite | IC 95 % par etiquette (publie) | Largeur | IC 95 % par grappe de gene | Largeur |
|---|---:|---:|---:|---:|
| AUROC poolee ESM-2 650M | [0,8967 ; 0,9226] | 0,0259 | [0,8397 ; 0,9483] | **0,1087** |
| H3 : ESM − meilleure base naive | [0,2065 ; 0,2561] | 0,0496 | [0,1458 ; 0,2861] | **0,1403** |
| H4 : ESM − null d'identite | [0,0878 ; 0,1313] | 0,0434 | [0,0236 ; 0,2188] | **0,1952** |
| H5 : ESM − entropie de position | [0,0107 ; 0,0290] | 0,0182 | [-0,0026 ; 0,0481] | **0,0507** |

14 genes reechantillonnes avec remise. Les IC publies traitaient 2 002 variants comme independants ; ce travail etablit pourtant lui-meme que l'identite de gene porte 0,800 d'AUROC a elle seule.

**Les intervalles corrects sont de 2,8 a 4,5 fois plus larges** selon la quantite : ×4,20
pour l'AUROC poolee, ×2,83 pour H3, ×4,50 pour H4 et ×2,79 pour H5. *(Correction du
2026-12-22 : la version anterieure annonçait « trois a quatre fois », ce qui etait faux pour
deux des quatre lignes de ce tableau.)*

#### Tableau C4 — ce que la correction change aux verdicts

| # | Verdict publie | Ce que la correction change |
|---|---|---|
| H1 | atteint | **inchange** : la borne basse par grappe reste au-dessus de 0,80 |
| **H2** | **rejetee** | **le verdict tient sur son seuil, mais sa lecture etait fausse.** Le seuil n'etait pas calibre, et les vrais tests ne soutiennent pas l'homogeneite : a 3B, I² = 0,803 et p = 0,0001 **soutiennent l'heterogeneite** |
| H3 | atteint | **inchange** : IC par grappe [0,1458 ; 0,2861], toujours au-dessus de 0,10 |
| **H4** | atteint | **fragilise** : la borne basse par grappe tombe a 0,0236, **sous le seuil de 0,03**. Le point reste au-dessus, l'intervalle non |
| **H5** | **rejetee** | verdict inchange, mais l'ecart n'est **plus distinguable de zero** a 650M : IC par grappe [-0,0026 ; 0,0481] |
| H6, H7 | rejetee / atteint | **inchanges** |

**Deux conclusions bougent.** H4 reste atteinte sur son estimation ponctuelle mais son
intervalle descend desormais **sous** le seuil : le verdict n'est plus robuste. Et l'ecart
de H5 a 650M n'est **plus distinguable de zero** — ce qui ne change pas son verdict, deja
un rejet, mais retire son appui a l'affirmation que le log-odds complet apporte un gain
mesurable sur l'ablation positionnelle. A 3B, cet ecart reste distinguable de zero.

Les scripts sont [`scripts/08_heterogeneite.py`](scripts/08_heterogeneite.py) et
[`scripts/09_bootstrap_grappe.py`](scripts/09_bootstrap_grappe.py) ; leurs sorties sont
dans `results/heterogeneite.json` et `results/bootstrap_grappe.json`.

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

4. **Le bootstrap n'etait pas groupe par gene, contrairement a ce qu'annoncait
   [`QUESTION.md`](QUESTION.md) ligne 75.** L'implementation stratifiait par **etiquette**.
   **Cet ecart n'avait pas ete declare** : il a ete trouve par une relecture adverse
   externe, apres publication. La section 8bis le corrige et donne les intervalles
   groupes par gene, de 2,8 a 4,5 fois plus larges.

Aucun seuil n'a ete deplace apres avoir vu un resultat. L'ecart 4 ci-dessus est en
revanche un manquement reel a la declaration, et non une decision : il est signale comme
tel.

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
5. **Etendre le panel** aux genes a forte annotation hors cancer. La section 8bis montre
   que six genes ne suffisaient pas a trancher l'heterogeneite — et qu'a 3B elle est deja
   soutenue. C'est desormais la suite la plus utile du lot.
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

> **A declarer** : les chiffres de cette comparaison Windows / WSL2 proviennent d'une
> execution croisee ponctuelle dont les artefacts **n'ont pas ete conservees dans
> `results/`**. Ils ne sont donc pas rejouables depuis ce depot, a la difference de tout
> le reste du rapport. Les deux releves d'environnement, eux, sont persistes
> (`results/gpu_check.json` pour WSL2, `results/gpu_check_windows.json` pour Windows).

*Ce que cela change aux conclusions : rien de mesurable.* L'AUROC poolee passe de
0,909685586676 a 0,909692435262, soit **6,8e-06** d'ecart ; l'ecart maximal sur une AUROC
par gene est de 6,8e-04 et la mediane intra-gene bouge de 4,7e-05. La marge la plus serree
entre un resultat et son seuil pre-enregistre est de **0.0206** (H5 a 3B), devant
0.0262 (H2 a 3B) — soit plus de mille fois la variabilite inter-plateforme ci-dessus.
Aucun verdict ne bascule pour cette raison. *(Le chiffre de 0,0202 attribue a H2 dans la
version d'origine n'existait dans aucun fichier de resultats ; il est corrige ici.)* Les chiffres
publies dans ce rapport sont ceux de l'execution Windows ; la troisieme decimale est
stable, la sixieme ne l'est pas, et aucune conclusion ne repose sur la sixieme.

**Materiel.** RTX 5090 (Blackwell sm_120), 211 TFLOPS fp16 mesures sous Windows,
196 TFLOPS sous WSL2. Scoring de 9 651
positions masquees : **196 s** pour le 650M (1,62 Gio de VRAM), **445 s** pour le 3B
*(note du 2026-12-22 : ces 196 s sont le releve de l'execution Windows d'origine. Le fichier
`results/scoring_esm2_t33_650M_UR50D.json` porte aujourd'hui 159,1 s a 60,67 positions/s,
valeur inscrite par une re-execution ulterieure, et qui ne correspond ni au releve Windows
— 49,3 positions/s — ni a celui de WSL2 — 65,7 positions/s — documentes dans `SETUP.md`. Le
fichier ne garde pas trace de la plateforme employee, de sorte que les 196 s ne sont plus
re-derivables. Le releve du 3B, lui, n'a pas bouge.)*
(5,69 Gio). Le benchmark entier tient tres largement dans 32 Go — c'est ClinVar qui
limite ce travail, pas le GPU.
