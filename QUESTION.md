# QUESTION — pre-enregistrement

**Redige et commite le 2026-12-19, AVANT d'avoir calcule le moindre score.**
Les seuils ci-dessous sont decides a l'aveugle. Tout ecart ulterieur sera signale
comme tel dans le rapport, jamais corrige en silence.

---

## 1. La biologie, en deux paragraphes

Une proteine est une chaine d'acides amines. Un variant **faux-sens** (*missense*)
remplace un acide amine par un autre a une position donnee — par exemple
`p.Arg273His` dans TP53 : l'arginine en position 273 devient une histidine. Selon la
position et la nature du remplacement, l'effet va de nul a la perte complete de fonction.
Dans les genes du cancer, perdre la fonction d'un **suppresseur de tumeur** (TP53, BRCA1,
PTEN) ou activer de force un **oncogene** (KRAS, PIK3CA) favorise la transformation
tumorale. Savoir predire quel variant casse la proteine est donc un probleme central.

**ClinVar** est l'archive publique du NIH ou les laboratoires de diagnostic deposent leur
interpretation clinique de chaque variant : *pathogenic*, *benign*, ou **VUS** (*variant of
uncertain significance*, signification incertaine). C'est la reference de fait pour evaluer
les predicteurs. **ESM-2** est un modele de langage de proteines : entraine uniquement a
predire des acides amines masques dans des millions de sequences naturelles (UniRef), sans
jamais voir la moindre etiquette clinique. On peut lui demander, sans reentrainement
(*zero-shot*), a quel point un acide amine donne est attendu a une position donnee : c'est
le **log-odds masque**, `log p(mutant) - log p(sauvage)`. Un score tres negatif signifie
« ce residu n'apparait jamais ici dans la nature », ce qui est un indice de contrainte
fonctionnelle.

---

## 2. Ce qui est deja publie (verifie sur le web le 2026-12-19)

| Travail | Ce qu'il etablit | Ce qu'il ne couvre pas |
|---|---|---|
| **ProteinGym** (Notin et al., NeurIPS 2023) | Benchmark de reference. Son volet clinique score les predicteurs en AUROC contre ClinVar, et **moyenne deja gene par gene** (« it is preferable to assess performance on a gene-by-gene basis »). ~62–78k variants, ~2 200–2 500 proteines. ESM-2 650M : AUROC clinique publiee ~0,88 ; Spearman DMS moyen 0,414. | Aucun decoupage par panel de genes. Pas de null d'identite de gene. Pas de traitement des VUS. Le volet clinique agrege des milliers de genes, dont la plupart ont tres peu de variants. |
| **« Gene identity, not variant effect, dominates ClinVar benchmarks »** (bioRxiv, aout 2026) | Resultat majeur : un **null qui n'utilise aucune information sur le variant** — seulement la fraction pathogene de son gene — atteint **AUROC 0,921** en validation croisee. Les predicteurs supervises ne le depassent que de 0,036 a 0,044. L'evaluation **intra-gene** renverse les classements. | Son volet ESM-2 ne porte que sur **133 genes evaluables / 6 839 variants** (genes mitochondriaux + controles), et les auteurs ecrivent eux-memes qu'il est « far too small ». **Aucun gene du cancer n'y est analyse** (TP53, BRCA1/2, PTEN, KRAS, PIK3CA, MLH1 sont absents). Leur contrainte « >= 3 variants par classe » les prive justement des genes les mieux annotes. |

**Le creux que ce travail occupe.** Le null d'identite de gene est un instrument de mesure
publie en 2026, mais il n'a jamais ete applique a ESM-2 sur les genes du cancer — qui sont
precisement les mieux annotes de ClinVar, donc les seuls ou une AUROC intra-gene est
estimable avec assez de variants pour etre stable. C'est aussi le panel de genes sur lequel
ces predicteurs sont reellement utilises en diagnostic. Angle retenu :
**stratification par gene sur un panel cancer, contre un null d'identite de gene et des
lignes de base sans modele.**

---

## 3. La question, en une phrase falsifiable

> Sur un panel de genes du cancer bien annotes dans ClinVar, le score zero-shot d'ESM-2
> (log-odds masque) separe les variants faux-sens pathogenes des benins avec une **AUROC
> intra-gene mediane >= 0,75**, et depasse d'au moins **0,10 d'AUROC** toute ligne de base
> naive sans modele.

Falsifiable dans les deux sens : si l'AUROC intra-gene mediane tombe sous 0,75, ou si
BLOSUM62 arrive a moins de 0,10 d'ESM-2, l'hypothese est rejetee et c'est le resultat.

---

## 4. Hypotheses pre-enregistrees et regles de decision

| # | Hypothese | Metrique | Seuil decide a l'aveugle | Si non atteint |
|---|---|---|---|---|
| **H1** | ESM-2 650M reproduit l'ordre de grandeur publie | AUROC poolee sur le panel | **>= 0,80** | On rapporte l'ecart aux ~0,88 publies et on cherche la cause (panel, filtres, scoring) avant toute autre conclusion |
| **H2** | La performance est **heterogene entre genes** — c'est l'hypothese centrale de stratification | etendue (max - min) de l'AUROC par gene, genes avec >= 20 variants par classe | **> 0,15** | Si l'etendue est <= 0,15, la performance est uniforme et la stratification par gene n'apporte rien : resultat negatif a publier tel quel |
| **H3** | ESM-2 bat nettement les lignes de base naives | AUROC poolee et mediane intra-gene, ESM-2 moins la meilleure base naive | **>= 0,10** | Si < 0,10, **c'est le resultat** : le modele n'apporte pas grand-chose sur un panel de substitutions physico-chimiques |
| **H4** | ESM-2 apporte de l'information au-dela de l'identite du gene | AUROC poolee ESM-2 moins AUROC du null d'identite de gene | **>= 0,03** | Si < 0,03, le benchmark poole ne mesure pas l'effet du variant : on ne rapporte alors que l'intra-gene |
| **H5** | Le signal n'est pas seulement positionnel | AUROC(log-odds complet) moins AUROC(entropie de position seule) | **>= 0,05** | Si < 0,05, le modele identifie les positions contraintes mais pas quelle substitution est deletere : nuance importante a rapporter |

**Metrique primaire** : AUROC intra-gene (mediane sur les genes evaluables).
**Metrique secondaire** : AUPRC par gene, rapportee **avec la prevalence de chaque gene**
(une AUPRC ne s'interprete pas sans sa ligne de base = fraction de positifs).
**Incertitude** : intervalles de confiance a 95 % par bootstrap, 2 000 reechantillonnages,
**seed fixe a 0**, stratifie par gene.

---

## 5. Construction du jeu d'evaluation — criteres figes a l'avance

**Source** : `variant_summary.txt.gz` de ClinVar (NCBI FTP), MD5 enregistre.

**Panel de genes** (14, choisis pour la qualite d'annotation et la diversite de mecanisme,
avant tout calcul) :
suppresseurs de tumeur — TP53, BRCA1, BRCA2, PTEN, RB1, VHL, APC, ATM, CDH1, STK11 ;
reparation des mesappariements — MLH1, MSH2 ; oncogenes — KRAS, PIK3CA.

**Inclusion** :
- type `single nucleotide variant`, consequence faux-sens (`p.Xaa###Yaa`, trois lettres) ;
- assemblage GRCh38 ;
- classification **sans ambiguite** : `Pathogenic`/`Likely pathogenic` sans aucun terme
  benin ou `Conflicting`, ou `Benign`/`Likely benign` sans aucun terme pathogene ;
- **niveau de preuve >= 2 etoiles** : `criteria provided, multiple submitters, no conflicts`,
  `reviewed by expert panel`, ou `practice guideline`. Sont **exclus** :
  `no assertion criteria provided`, `no assertion provided`, `no classification provided`,
  `criteria provided, single submitter`, `criteria provided, conflicting classifications`.
- le residu sauvage doit **correspondre a la sequence UniProt canonique** a cette position
  (accessions figees dans `scripts/genes.py`) ; taux de retention rapporte.

**Exclusion** : synonymes, non-sens, decalages du cadre de lecture, variants d'epissage,
indels, doublons (on garde le niveau de preuve le plus eleve).

**VUS** : extraits dans un fichier separe, **jamais** utilises pour calculer une metrique
(ils n'ont pas d'etiquette de verite). Ils servent a une analyse descriptive : ou se situe
la distribution des scores des VUS par rapport aux pathogenes et aux benins.

**Desequilibre des classes** : rapporte par gene, sans reequilibrage. L'AUROC y est
insensible ; l'AUPRC ne l'est pas, d'ou l'obligation de la lire avec sa prevalence.

---

## 6. Le piege principal : la circularite

Si un modele a vu ClinVar pendant son entrainement, le benchmark ne mesure plus rien.
Trois niveaux a distinguer, dont le troisieme est le plus insidieux :

1. **Circularite de type 1/2** (Grimm et al.) — le meme variant, ou la meme proteine, dans
   l'entrainement et dans le test. **ESM-2 en est exempt par construction** : il est
   entraine sur UniRef (sequences seules), sans aucune etiquette clinique. C'est la raison
   du choix d'ESM-2 comme premier modele : c'est un predicteur *never-trained*, le seul cas
   ou un benchmark ClinVar garde un sens direct.
2. **Confusion par l'identite du gene** — etablie par le preprint d'aout 2026 : le gene
   seul porte deja AUROC 0,921. **Controle ici** par le null d'identite de gene (base de
   pathogenicite du gene, en validation croisee a 10 plis, seed 0) et par l'AUROC
   intra-gene comme metrique primaire.
3. **Circularite par les criteres ACMG** — c'est celle dont on parle le moins. Les
   laboratoires qui deposent dans ClinVar appliquent les criteres ACMG/AMP, qui incluent
   **PP3** (« evidence computationnelle appuyant un effet delétère ») et **BP4** (l'inverse).
   Autrement dit, une partie des etiquettes de ClinVar a ete etablie *en s'appuyant sur des
   predicteurs in silico*. Aucun filtre sur `review_status` ne l'elimine : un variant
   3 etoiles peut parfaitement avoir ete classe avec PP3 dans son faisceau d'arguments.
   Cela affecte **tout** benchmark ClinVar, y compris celui-ci. Il n'est pas corrigeable
   avec les donnees publiques disponibles — `variant_summary.txt.gz` ne contient pas le
   detail des criteres invoques. **Ce sera declare comme limite, pas contourne.** La seule
   attenuation possible est que ESM-2 n'est pas lui-meme un des predicteurs couramment
   invoques pour PP3 (ce sont plutot REVEL, CADD, PolyPhen-2, SIFT) ; la correlation reste
   indirecte, via la conservation que tous captent.

---

## 7. Garde-fous

- Aucun chiffre du rapport ne sera ecrit a la main : tout sort de `scripts/05_evaluate.py`
  et de `results/*.json`, rejouables.
- Aucune interpretation clinique d'un variant particulier. Ce depot evalue des **modeles**,
  pas des patients, et ne constitue pas un avis medical.
- Un resultat negatif (ESM-2 ne battant pas les bases naives) est publie tel quel.

---

## 8. Amendement du 2026-12-19 — axe d'echelle (ajoute AVANT toute metrique)

**Horodatage honnete.** Cet amendement est ecrit apres que le scoring d'ESM-2 650M a
tourne (196 s, 9 651 positions), mais **avant qu'une seule AUROC ait ete calculee** :
aucun script d'evaluation n'avait encore ete lance, aucun score n'avait ete regarde.
L'ajout reste donc a l'aveugle vis-a-vis des resultats. C'est la seule raison pour
laquelle il est legitime ; ajoute apres la premiere AUROC, il aurait ete de la
flexibilite post-hoc et aurait abime le pre-enregistrement.

**Motif.** H3 demande si ESM-2 bat les lignes de base naives. Si l'ecart est faible, deux
explications tres differentes se confondent : (a) 650M manque de capacite, (b) l'approche
« sequence seule » plafonne sur ce panel, quelle que soit la taille. Un second point
d'echelle separe les deux. La question devient *« l'ecart aux lignes de base depend-il de
l'echelle du modele ? »*, ce qui n'est pas repondu par les travaux cites en section 2.

**Modele ajoute** : `facebook/esm2_t36_3B_UR50D`, meme protocole exactement (log-odds
masque, fenetre 1022, fp16, seed 0). 3B en fp16 = ~6 Gio de poids, soit tres large dans
les 31,8 Gio de la carte (le 650M a culmine a 1,6 Gio).

| # | Hypothese | Metrique | Seuil decide a l'aveugle | Si non atteint |
|---|---|---|---|---|
| **H6** | Passer a 3B ameliore la discrimination | AUROC intra-gene mediane, 3B moins 650M | **>= 0,02** | Si < 0,02, l'echelle n'aide pas sur ce panel : le facteur limitant n'est pas la capacite du modele |
| **H7** | Le verdict de H3 ne depend pas de l'echelle | ecart aux lignes de base naives, pour les deux tailles | **meme verdict H3 (atteint / non atteint) pour 650M et 3B** | Si les verdicts divergent, on rapporte les deux et on ne conclut pas sur « ESM-2 » en general, seulement par taille |

**Execution repartie : envisagee et ecartee, le 2026-12-19.** Un second poste equipe d'une
RTX 5090 (machine `RIPTIDE`) etait disponible pour scorer un modele en parallele. Ecarte,
pour une raison de methode et non de puissance : le 650M a pris **196 s** et **1,6 Gio** de
VRAM sur 31,8 ; le 3B tiendra dans la meme carte en une quinzaine de minutes. Repartir le
calcul sur deux machines ajouterait un second environnement a figer et a verifier, pour un
benchmark dont `SETUP.md` promet **une** procedure rejouable sur **une** machine. Le cout
de reproductibilite depasserait le gain de temps. Les deux modeles tournent donc sur la
meme carte, l'un apres l'autre.

---

## 9. Amendement du 2026-12-19 (2) — resserrement du perimetre annonce

**Horodatage honnete.** Ecrit apres avoir vu la **composition** du jeu de donnees
(`results/dataset_composition.json`, des effectifs), mais toujours **avant toute AUROC** :
aucun script d'evaluation n'a encore tourne. Ce qui suit est une correction de perimetre
dictee par les effectifs, pas par les resultats.

**Constat.** Le filtre a >= 2 etoiles laisse 2 002 variants etiquetes, mais seuls
**6 genes sur 14** atteignent 20 variants par classe : ATM, BRCA1, BRCA2, MLH1, MSH2,
TP53. Ce sont **tous** des suppresseurs de tumeur ou des genes de reparation, c'est-a-dire
tous des genes a **perte de fonction**. Les oncogenes sortent du sous-ensemble evaluable
faute de variants benins deposes : KRAS 35 pathogenes / **0 benin**, PIK3CA 49 / 3,
et cote suppresseurs a forte penetrance PTEN 187 / 6, VHL 104 / 8, STK11 21 / 2.

La diversite de mecanisme etait pourtant une justification explicite du panel en section 5.
Elle **n'existe plus** dans la partie du panel ou une mesure est possible. Il faut donc
corriger ce que ce travail annonce, plutot que de laisser la phrase de la section 3
promettre davantage que ce que les donnees portent.

**Correction de la phrase falsifiable (section 3).** « sur un panel de genes du cancer
bien annotes » devient : **sur les 6 genes du panel a perte de fonction qui atteignent
20 variants par classe dans ClinVar a >= 2 etoiles**. Les seuils de H1 a H7 sont
**inchanges** ; seule la portee annoncee du resultat l'est.

**Promotion d'un resultat.** L'impossibilite d'evaluer un predicteur sur les oncogenes
devient un resultat a part entiere du rapport, et non une note de bas de page. Il a une
explication mecanistique testable : un oncogene n'est sequence qu'en contexte tumoral, et
ses variants activateurs sont peu nombreux et recurrents (KRAS G12, PIK3CA E545/H1047), si
bien que presque aucun faux-sens benin n'est soumis a ClinVar avec des criteres. Autrement
dit : **les predicteurs sont utilises en diagnostic sur ces genes alors qu'aucun benchmark
ClinVar ne peut les y evaluer.** La statistique correspondante sera calculee par script
(`results/oncogene_gap.json`), par role de gene.

**Tentation ecartee.** Abaisser le seuil a >= 3 variants par classe recupererait 12 genes
sur 14, mais une AUROC sur 3 benins n'a pas d'intervalle de confiance exploitable : ce
serait du bruit deguise en couverture. Le seuil de la **metrique primaire reste 20 par
classe**. Les genes a >= 3 par classe sont rapportes dans un tableau **separe et
explicitement signale comme non fiable**, jamais melanges a la metrique primaire ni a la
mediane intra-gene.

---

## 10. Amendement du 2026-12-19 (3) — corrections de l'etat de l'art

**Les seuils H1 a H7 ne sont pas modifies.** Cet amendement ne corrige que la section 2
(« ce qui est deja publie »), dont deux affirmations se sont averees mal etayees apres
verification directe des sources. La section 2 est **laissee telle quelle** ci-dessus, pour
ne pas reecrire un pre-enregistrement apres coup ; les corrections sont ici, et la version
corrigee de l'etat de l'art se trouve en section 1 bis du rapport.

**Correction 1 — « ProteinGym : ESM-2 650M, AUROC clinique ~0,88 » est faux.** Verification
faite sur le PDF NeurIPS 2023 (49 pages, texte extrait et inspecte). La table A17
(« Clinical substitution benchmark — Ranking based on AUROC ») compte **29 modeles et ne
contient aucun ESM-2** ; le modele de langage proteique le mieux classe y est **ESM-1b a
0,892**. ESM-2 n'apparait que dans la table DMS, dont l'en-tete est
« Ranking Model Type **Spearman** Std. error », avec ESM2 (650M) = 0,414. Le 0,414 cite en
section 2 comme « Spearman DMS » etait donc correct ; c'est le « ~0,88 » attribue a
ProteinGym qui ne correspond a rien. La valeur 0,884 appartient a arXiv 2405.06729, sur
**son propre** jeu ClinVar, et n'est pas comparable terme a terme.

Consequence sur H1 : **le seuil de 0,80 reste inchange**, il avait ete decide a l'aveugle et
ne dependait pas de cette ancre. Seule tombe la clause « rapporter l'ecart aux ~0,88
publies », faute de valeur de reference existante.

**Correction 2 — le volet ESM-2 du preprint « Gene identity » (746180) : affirmation
confirmee, mais elle avait ete ecrite sans etre etayee.** La section 2 affirmait que ce
volet ne portait que sur 133 genes evaluables / 6 839 variants, sans gene du cancer. Apres
relecture directe (caracteres 0 a 119 778, en trois passes), c'est **verbatim exact** :
« The test is small: 133 evaluable genes against 1,860 in the main analysis, because ESM-2
was scored only on the mitochondrial and control sets », et « far too small to reproduce
the reversal ». Les cinq predicteurs de leur analyse a 1 055 genes sont AlphaMissense,
VARITY, gMVP, PolyPhen-2 et SIFT — ESM-2 n'en fait pas partie.

En revanche, l'affirmation « aucun gene du cancer n'y est analyse » est trop forte : ces
noms n'apparaissent nulle part dans le texte lu, mais leur jeu de controle compte 955 genes
apparies dont la liste n'a pas ete inspectee (table S4). Le recouvrement exact est **inconnu**,
et le rapport le declare.

**Correction 3 — le deficit d'etiquettes sur les oncogenes n'autorise pas a dire
qu'aucun benchmark n'est possible.** Lee (bioRxiv `10.64898/2026.07.16.739080`) construit
des negatifs a partir de la frequence populationnelle gnomAD (AF >= 0,001) la ou ClinVar est
muet, et etablit deja que 42 predicteurs sur 49 font moins bien sur les oncogenes. La
revendication du rapport est resserree en consequence, et cette voie est listee en travail
ulterieur plutot qu'ajoutee ici — elle aurait change le jeu d'evaluation apres les premieres
AUROC, ce que ce pre-enregistrement interdit.

---

## 11. Amendement du 2026-12-19 (4) — analyse post-hoc declaree

**Aucun seuil n'est modifie. Aucune hypothese pre-enregistree n'est ajoutee.**

Une analyse **descriptive et post-hoc** a ete ajoutee apres avoir vu les resultats de H5,
et elle est declaree comme telle plutot que presentee au meme rang que H1-H7 :
`scripts/07_substitution_signal.py`.

**Motif.** H5 compare le log-odds complet a l'entropie de la position masquee. Les deux
sortent de la **meme distribution** : c'est une **ablation emboitee**, pas une ligne de
base independante, puisqu'une position tres contrainte produit mecaniquement un log-odds
important pour n'importe quelle substitution. Le « 95,2 % » de H5 doit donc se lire
« une statistique derivee de la seule position recupere 95 % du pouvoir discriminant
au-dessus du hasard », et non « 95 % du signal est positionnel ».

**La mesure ajoutee.** Restriction aux positions portant **les deux classes**, et
comparaison des seules paires pathogene/benin de **la meme position**. L'information
positionnelle y est constante par construction, donc ce qui subsiste est du signal de
substitution pur. Controle de coherence : l'entropie de position y vaut exactement 0,500.

**Pourquoi cela ne contamine pas le pre-enregistrement.** Cette analyse ne redefinit ni le
jeu d'evaluation, ni une metrique primaire, ni un seuil. Elle ne peut faire basculer aucun
verdict H1-H7, qui restent calcules exactement comme prevu. Son resultat principal est
d'ailleurs un **denominateur** (12 positions exploitables sur 1 425), pas une performance
de modele : sur 21 paires, aucun predicteur n'est departageable, et le rapport le dit.

---

## Corrections posterieures a la publication (19 decembre 2026)

Declarees apres une relecture adverse qui a identifie deux defauts de
specification touchant des chiffres deja affiches comme conclusions. **Aucun seuil
pre-enregistre n'est deplace et aucun verdict n'est reecrit** : ce qui suit constate des
defauts et ajoute les instruments qui manquaient. La section 8bis du rapport les expose.

**1. Le seuil de H2 n'etait pas calibre.** H2 compare l'**etendue** (max − min) de l'AUROC
par gene a un seuil de 0,15. Cette statistique n'a ni esperance nulle connue ni
distribution tabulee et **croit avec le nombre de genes** ; rien ne garantissait que 0,15
separe l'homogeneite de l'heterogeneite. De fait, **trois des quatre predicteurs naifs
franchissent ce seuil sur le meme jeu de six genes** (le tableau C1 du rapport les
denombre). *(Note du 2026-12-22, ajoutee sans reecrire ce qui precede : ce compte de trois
prend l'**union des deux tailles**. A 650M, le modele primaire pre-enregistre, ils sont
**deux** — BLOSUM62 et Grantham ; le troisieme, l'entropie de position, ne franchit le seuil
qu'a 3B, et c'est une ablation du modele teste plutot qu'un predicteur naif. L'argument de
calibration du seuil tient sur deux comme sur trois.)* Conclure de « 0,089 < 0,15 » que
« la performance n'est pas heterogene entre genes » confondait absence de preuve et preuve
d'absence. `scripts/08_heterogeneite.py` ajoute une distribution nulle de l'etendue et un
Q de Cochran avec I² : a 650M ces donnees **ne tranchent pas**, a 3B elles **soutiennent
l'heterogeneite**. Le verdict « H2 rejetee » reste affiche tel quel ; son interpretation
est retiree.

**2. Le bootstrap n'etait pas groupe par gene.** La ligne 75 ci-dessus annonce des IC
« stratifie par gene ». L'implementation de `scripts/metrics.py` reechantillonne les
positifs et les negatifs separement : elle stratifie par **etiquette**. **Cet ecart
n'avait pas ete declare** dans la section des ecarts du rapport — c'est un manquement
reel, et non une decision. `scripts/09_bootstrap_grappe.py` refait les IC en
reechantillonnant les genes : ils sont **trois a quatre fois plus larges**. Deux
consequences sont rapportees : l'intervalle de H4 descend sous son seuil, et l'ecart de H5
a 650M n'est plus distinguable de zero.

**Ce qui reste inchange.** H1, H3, H6 et H7 tiennent sous les intervalles corriges. Les
chiffres publies restent rejouables a l'identique : `bootstrap_auroc` n'a pas ete modifiee,
seul son docstring l'a ete, pour qu'il decrive ce qu'elle fait reellement.
