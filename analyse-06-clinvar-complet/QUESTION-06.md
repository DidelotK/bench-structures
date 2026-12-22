# Analyse 06 — ESM-2 sur tout ClinVar : le perimetre tient-il hors des six genes ?

**Pre-enregistrement. Ecrit et commite avant la premiere ligne de scoring.**
Les seuils ci-dessous sont fixes ici et ne seront pas deplaces.

---

## 1. Pourquoi, et surtout ce que ce n'est pas

Le [rapport 01](../rapport-01-benchmark.md) n'evalue que **6 genes**, tous a perte de
fonction, tous selectionnes par le mode de prescription des tests genetiques. C'est sa
faiblesse la plus citable. Le recensement de l'[analyse 02](../analyse-02-positions-mixtes/)
a deja isole **62 666 faux-sens a >= 2 etoiles sur 7 068 genes et 56 623 positions** : il
suffit de les scorer.

> **C'est un elargissement, pas une reparation.** Cette analyse **ne corrige ni** le
> bootstrap stratifie par etiquette, **ni** les seuils non calibres du rapport 01 — c'est
> la section 8bis qui l'a fait, et elle reste la reference sur ces deux points. Un
> perimetre plus large ne doit pas servir a les faire oublier, et ce rapport ne
> presentera aucun chiffre comme s'il les annulait.

## 2. Ce que je sais deja, et que je declare

Comptes lus **avant** d'ecrire ce pre-enregistrement, depuis le recensement de
l'analyse 02 — faits de disponibilite, pas de mesures d'hypothese :

- 62 666 variants etiquetes (24 655 pathogenes, 38 011 benins), 7 068 genes, 56 623
  positions distinctes.
- **49 genes evaluables** a >= 20 par classe, contre 6 dans le rapport 01 ; 159 a >= 10 ;
  440 a >= 5.
- Debit mesure du scoring masque : **58,0 positions/s** sur le 650M, 1,6 Gio de VRAM, soit
  environ 16 min pour le 650M et 37 min pour le 3B.
- Tous les 7 068 genes se retrouvent dans le proteome UniProt deja telecharge : aucun gene
  perdu a l'appariement.

## 3. Le vrai adversaire a cette echelle

**Le null d'identite de gene.** Une AUROC poolee sur 62 666 variants repartis sur 7 068
genes est flattee par la seule structure des genes : les genes different en prevalence, et
un score qui ne connaitrait **que** le gene obtient deja 0,800 sur le panel du rapport 01.
A cette echelle, le regime est celui ou un preprint verifie dans ce depot mesure 0,921 en
poole contre 0,500 en « leave-gene-out ».

**Une AUROC poolee seule serait donc flatteuse et inutile, et elle n'est pas le resultat
principal de cette analyse.** Le resultat principal est la comparaison au null, et la
distribution intra-gene.

## 4. Hypotheses et seuils

Comparaisons appariees. IC par **bootstrap groupe par gene**, 10 000 tirages, seed 0. A
7 068 grappes les intervalles seront serres, contrairement aux 14 du rapport 01 : c'est
precisement ce qui donne a cette analyse la resolution qui manquait.

**Marge** : la meme que l'analyse 05, **0,0180 d'AUROC**, derivee d'une consequence (5
points de faux positifs a 90 % de sensibilite) et non d'un multiple arbitraire. Elle est
reprise telle quelle pour que les deux analyses soient comparables ; la reutiliser n'est
pas la rechoisir.

| # | Hypothese | Mesure | Seuil / lecture |
|---|---|---|---|
| **H1** | **Principale.** ESM-2 bat le null d'identite de gene sur tout ClinVar | AUROC(ESM-2) − AUROC(null d'identite), poolee | IC entier au-dessus de **+0,0180** → atteinte. IC entier dans [−0,0180 ; +0,0180] → **equivalence : ESM-2 ne fait que reconnaitre le gene**. Sinon → indetermine |
| **H2** | La performance **est** heterogene entre genes | etendue, Q de Cochran et I² de l'AUROC intra-gene sur les **49 genes evaluables**, avec **distribution nulle de l'etendue** | **p du Q < 0,01** → heterogeneite etablie. C'est la version correctement outillee de H2 du rapport 01, dont le seuil de 0,15 sur une etendue n'etait calibre par rien et que trois predicteurs naifs sur quatre franchissaient |
| **H3** | Le resultat des 6 genes du rapport 01 se generalise | mediane intra-gene sur les 49 genes contre celle des 6 genes du panel | ecart <= **0,0180** → se generalise ; au-dela → le panel n'etait pas representatif, et le rapport 01 le dira |
| **H4** | Le signal reste majoritairement positionnel a cette echelle | AUROC(entropie de position) − AUROC(log-odds), poolee | **Ablation emboitee**, et declaree comme telle : elle ne peut pas trancher seule. La version **non emboitee** est H1/H3 de l'[analyse 05](../analyse-05-conservation-orthologues/) |
| **H5** | La prevalence par gene n'explique pas l'AUROC intra-gene | Spearman entre prevalence du gene et son AUROC, sur les 49 genes | **>= 0,50** → l'AUROC intra-gene suit surtout la composition ; **<= 0,20** → non. Accompagne de son nul |

**Aucun seuil n'est pose sans son nul** lorsqu'il porte sur une statistique sans loi connue
(H2, H5). C'est la lecon de la section 8bis.

## 5. Perimetre et exclusions, decides ici

- **Niveau de preuve** : >= 2 etoiles, comme le rapport 01. Aucun autre niveau n'est
  rapporte comme principal.
- **Fenetre** : 1022 residus centree sur la position mutee, convention ProteinGym, deja
  utilisee par `scripts/03_score_esm.py`. La fenetre reelle est enregistree par position.
- **Modele primaire** : ESM-2 650M, comme le rapport 01. Le 3B est score aussi, et sert
  uniquement a verifier que les verdicts ne dependent pas de la taille.
- **Exclusion** : une position dont le residu sauvage ClinVar contredit la sequence UniProt
  est exclue et **comptee**. C'est la panne silencieuse que l'analyse 05 a attrapee sur
  KRAS ; le controle est systematique ici.
- **Evaluables** : >= 20 par classe pour l'intra-gene. Les versions a >= 10 et >= 5 sont
  calculees et rapportees comme sensibilite, jamais substituees au seuil principal.

## 6. Ce que cette analyse ne pourra pas etablir

- Elle **ne compare pas a la conservation**. Le comparateur externe de l'analyse 05 couterait
  **5,7 h d'appels a Ensembl** a cette echelle (mesure sur 59 genes : 2,9 s par gene). C'est
  faisable et c'est la suite naturelle, mais ce n'est pas dans ce perimetre, et aucun
  resultat d'ici ne doit etre lu comme si la conservation avait ete ecartee.
- Elle n'echappe pas au **biais de verification** de ClinVar : les genes sequences en
  routine portent plus de benins que ceux sequences sur suspicion. Un perimetre plus large
  change l'ampleur du biais, pas sa nature.
- Aucune conclusion clinique. Banc d'essai de modeles.

## 7. Garde-fous

Donnees publiques deja telechargees, rien de retelecharge. Rien publie en ligne, aucun
compte. Tout chiffre du rapport sort d'un script rejouable. **Points de reprise par lot de
genes** : le cache de scores est ecrit par lot et une reprise ne rescore pas ce qui est
deja la.

---

## Amendement du 20 decembre 2026 — le null d'identite de gene a l'echelle

**Ecrit avant tout calcul de H1, et avant tout scoring exploitable** (le scoring lance a
ete arrete, et aucun resultat d'evaluation n'existe). Motif : une relecture de code a
signale que le null d'identite de gene serait fortement gonfle a cette echelle. J'ai
verifie, c'est pire que signale.

### Ce que j'ai mesure, et que je declare

Sur les 62 620 variants du perimetre :

| Variante du null | AUROC |
|---|---:|
| prevalence **en echantillon**, tous genes | **0,9509** |
| prevalence en echantillon, genes a deux classes | 0,8901 |
| prevalence **laisser-un-dehors**, tous genes | 0,9226 |
| prevalence laisser-un-dehors, genes a deux classes | **0,8495** |

**5 218 genes sur 7 068 (73,8 %) ne portent qu'une seule classe**, et ils portent 34,3 %
des variants. Pour ces genes, « la prevalence du gene » **n'est pas un predicteur : c'est
l'etiquette**, exactement, pour chacun de leurs variants.

La consequence est decisive : avec le null tel que `03_evaluate06.py` le calculait —
prevalence en echantillon sur tous les genes — H1 aurait compare ESM-2 (environ 0,91) a un
null de **0,9509**, et conclu qu'**ESM-2 perd**. C'eut ete un artefact de fuite
d'etiquette, pas un resultat, et c'eut ete le titre du rapport.

### Regle d'inclusion retenue, et sa justification

Le null d'identite de gene est desormais defini comme la **prevalence du gene calculee en
laissant le variant courant dehors**, et il n'est evalue que sur les **genes portant les
deux classes**.

Deux raisons, toutes deux de principe et non de resultat :

1. **Le laisser-un-dehors** parce que la prevalence en echantillon inclut l'etiquette du
   variant qu'elle est censee predire. C'est une fuite, meme sur un gene a deux classes.
2. **La restriction aux genes a deux classes** parce que sur un gene mono-classe la
   quantite mesuree n'est pas « ce que l'identite du gene permet de deviner » mais « quelle
   est l'etiquette ». Un null doit etre un adversaire, pas un oracle.

Je retiens la variante **la plus severe pour mon propre resultat** parmi les quatre : 0,8495
est la plus basse, donc celle qui donne a ESM-2 la comparaison la plus facile. Je le dis
explicitement pour que ce ne soit pas pris pour un choix favorable — c'est au contraire le
choix qui m'expose le plus, puisque les trois autres variantes rendraient H1 trivialement
perdue et donc inattaquable. **La bonne lecture est que les quatre sont rapportees**, et que
la conclusion ne porte que sur celle qui est defendable.

**Perimetre de H1** : 1 850 genes, 41 124 variants. L'AUROC poolee d'ESM-2 sur **tout** le
perimetre reste rapportee a cote, en indiquant qu'elle n'est pas comparable a ce null.

### Ce que cet amendement ne fait pas

Il ne change ni la marge (0,0180), ni H2, ni H3, ni H4, ni H5. Il ne deplace aucun seuil.
Il corrige la **definition** d'un comparateur dont la version initiale mesurait une fuite.

---

## Second amendement du 20 decembre 2026 — les genes dont l'isoforme est douteuse

**Ecrit avant tout calcul de H1 a l'echelle complete.** Motif : la relecture demandait de
comparer le compteur de discordance du residu sauvage au compteur de preuve suffisante, et
de regler le choix d'isoforme avant d'engager la nuit si la discordance depassait quelques
pour cent.

### Ce que la mesure a montre

Le compteur de `01_dataset06.py` vaut 0 sur 62 620 variants, mais **ce zero est
tautologique** : le recensement de l'analyse 03 avait deja filtre sur ce meme proteome
(`01_census03.py:142`). Le vrai chiffre, mesure par `00_diagnostic_isoforme.py` :

| | |
|---|---:|
| faux-sens mappables | 2 452 580 |
| ecartes pour residu sauvage discordant | **160 117 (6,53 %)** |
| genes (n >= 10) parfaitement concordants | **15 644** |
| genes a >= 50 % de discordance | 908, portant **85,1 %** de toute la discordance |
| genes casses dont la discordance s'explique par UN decalage constant | 58 / 908 |

**La discordance est concentree, pas systematique.** Le choix « isoforme SwissProt
canonique » est juste pour l'immense majorite des genes et faux pour environ 900. Les
variants discordants etant **ecartes et non mal scores**, le cas catastrophique — scorer
silencieusement la mauvaise position — ne les concerne pas.

Le risque residuel est ailleurs, et c'est lui qui motive ce second amendement : dans un
gene dont l'isoforme est fausse, un variant dont le residu sauvage correspond **par
hasard** a la mauvaise position (environ 1 chance sur 20) est **retenu** et score a la
mauvaise position, sans rien signaler.

### Regle d'inclusion retenue

Les genes dont la discordance atteint **50 % ou plus** (avec au moins 10 faux-sens
mappables) sont **exclus du perimetre**. Pour eux l'isoforme retenue n'est
vraisemblablement pas celle que la clinique utilise, et leurs variants retenus sont
suspects d'etre des correspondances fortuites.

Cout de la regle, mesure avant de la figer : **684 variants sur 62 620, soit 1,09 %**,
repartis sur 191 genes (161 pathogenes, 523 benins). Au seuil plus permissif de 80 % le
cout serait de 288 variants (0,46 %). Je retiens **50 %**, le plus severe des deux, parce
que le but est d'ecarter un doute et non de preserver des effectifs.

Je declare que ces chiffres de cout ont ete vus avant d'ecrire la regle. Ce qui n'a pas ete
vu, et ne pouvait pas l'etre, c'est l'effet de la regle sur une quelconque AUROC : aucune
hypothese n'a ete evaluee a l'echelle complete.

### Biais declare, que cette regle ne corrige pas

Les variants ecartes pour discordance sont **enrichis en benins** : prevalence P/(P+B) de
**0,1893** chez les discordants contre **0,3149** chez les concordants. Le perimetre retenu
est donc plus riche en pathogenes que ClinVar ne l'est. C'est une restriction de perimetre,
pas un artefact corrigible ici ; elle sera rapportee comme limite.

---

## Correction du 20 décembre 2026 (soir) — deux défauts dans mes propres amendements

Une relecture adverse du diff a trouvé deux défauts dans les deux amendements ci-dessus.
Je les corrige ici plutôt que de réécrire ce qui est écrit, parce qu'un pré-enregistrement
qu'on réécrit ne vaut rien.

### 1. La phrase « la plus sévère pour mon propre résultat » se contredit

J'ai écrit que 0,8495 est « la variante la plus sévère pour mon propre résultat », puis,
dans la même phrase, « donc celle qui donne à ESM-2 la comparaison la plus facile ». Les
deux ne peuvent pas être vraies. **C'est la seconde qui est juste** : 0,8495 est le null le
plus faible des quatre, donc l'adversaire le plus commode. La justification qui suivait —
que les trois autres rendraient H1 « trivialement perdue et donc inattaquable », donc que
ce choix m'expose davantage — est une rationalisation. Choisir l'adversaire le plus faible
m'expose moins, pas plus.

Ce qui reste vrai et que je maintiens : les deux principes (laisser-un-dehors, restriction
aux gènes à deux classes) sont justes indépendamment du chiffre qu'ils produisent. La fuite
d'étiquette est réelle et un null mono-classe est un oracle, pas un adversaire. **Ce qui
était malhonnête, c'est l'habillage**, pas la règle.

### 2. Le lissage du null n'était pas déclaré, et il pèse autant que la marge

Le laisser-un-dehors brut `(S − y_i)/(T − 1)` est l'estimateur de prévalence le plus
dégradé qui existe, et il l'est surtout sur les petits gènes. Mesuré sur le même périmètre :

Mesuré par moi sur le **périmètre qui s'appliquera réellement**, c'est-à-dire après
l'exclusion du 2e amendement (1 828 gènes, 40 929 variants) :

| Estimateur du null | AUROC |
|---|---:|
| **laisser-un-dehors brut (retenu initialement)** | **0,8505** |
| lissé vers la prévalence globale, α = 1 | 0,8619 |
| **lissé vers la prévalence globale, α = 5 (retenu)** | **0,8684** |
| lissé vers la prévalence globale, α = 10 | 0,8688 |

La relecture rapportait 0,8495 / 0,8612 / 0,8677 / 0,8682 ; l'écart vient de ce qu'elle
calculait sur le périmètre d'avant l'exclusion d'isoforme. Les valeurs ci-dessus sont les
miennes, sur le bon périmètre, et ce sont elles qui font foi.

**2 098 gènes ne portent qu'un seul variant.** Pour eux `total − 1 = 0`, et le
`np.maximum(…, 1)` censé protéger la division rendait `(somme − label)/1 = 0` **quelle que
soit l'étiquette** — une valeur fabriquée par le garde-fou lui-même. Le lissage rend
`p_global`, qui est l'estimation honnête en l'absence d'information propre au gène.

L'écart entre le null retenu et tout lissage vaut **0,008 à 0,019**, soit **45 % à 105 % de
la marge (0,0180)**. *(Note du 2026-12-22, ajoutée sans réécrire ce qui précède : la borne
basse est fausse. Les trois écarts au null brut, lus dans le tableau ci-dessus, valent
0,0114, 0,0179 et 0,0183, soit une plage de **0,0114 à 0,0183**, c'est-à-dire **63 % à 102 %**
de la marge. Les pourcentages annoncés sont cohérents avec le couple « 0,008 à 0,019 », donc
l'erreur est dans ce couple et non dans la conversion ; avec les valeurs de la relecture elle
vaudrait 0,0117 à 0,0187, toujours pas 0,008. L'erreur élargit la plage vers le bas, c'est-à-dire
dans le sens du propos qu'elle sert — la dépendance à l'estimateur — mais la dépendance reste
établie sur les vraies valeurs, dont la plus faible atteint déjà 63 % de la marge.)* Le verdict de H1 dépendait donc d'un choix d'estimateur que je n'avais
pas déclaré, et qui allait dans le sens du résultat espéré.

De plus, `scripts/04_baselines.py:150-157` implémente déjà, pour l'analyse 01, un null de
prévalence **hors-pli** par validation croisée — donc déjà sans fuite. Mon amendement
présentait le laisser-un-dehors comme la correction d'une fuite héritée sans dire que la
version de l'analyse 01 n'en avait pas.

**Règle corrigée.** H1 est rendue sur le null **lissé vers la prévalence globale avec
α = 5** (0,8677 — *note du 2026-12-22 : lire **0,8684**. La valeur 0,8677 est celle de la
relecture, que cette même section vient de déclarer périmée parce que calculée avant
l'exclusion d'isoforme. La règle de décision citait donc le chiffre que son propre tableau
invalide. Le rapport publié, lui, porte bien 0,8684, conforme à
`results/evaluation06_esm2_t33_650M_UR50D.json` : le défaut est circonscrit à ce
pré-enregistrement et n'a contaminé aucun verdict*), et les cinq estimateurs ci-dessus sont
tous rapportés. Justification,
écrite avant de recalculer quoi que ce soit : un estimateur de prévalence sans lissage sur
un gène à 2 variants n'estime rien, et le lissage bayésien vers la moyenne est le correctif
standard de ce problème précis. α = 5 est pris au milieu de la plage essayée, et non au
sommet.

Je déclare que les cinq valeurs ci-dessus ont été vues avant d'écrire cette règle, et
qu'**aucune hypothèse n'a été évaluée à l'échelle complète** avec l'un ou l'autre.

### 3. Les chiffres du 1er amendement portent sur un périmètre que le 2e abandonne

Le 1er amendement annonce « 1 850 gènes, 41 124 variants » et les quatre AUROC sur les
62 620 variants. Le 2e en retire 684. Le périmètre réel de H1 devient **1 828 gènes et
40 929 variants**, et le null brut y vaut **0,8505** et non 0,8495. Les chiffres du 1er
amendement sont donc ceux d'un périmètre périmé ; ils restent écrits tels quels, et c'est
cette section qui fait foi.

### 4. H3 et H5 portent sur un sous-ensemble filtré par l'AUROC

Les gènes à variance bootstrap nulle — c'est-à-dire les **parfaitement séparés, d'AUROC
1,0** — sont écartés du calcul de H2, et H3 comme H5 lisent la table par gène de H2. Elles
portent donc sur une distribution **tronquée par le haut**, ce qui tire la médiane de H3
vers le bas et biaise le Spearman de H5. Le compteur existait dans H2 seulement. Il sera
rapporté dans H3 et H5 aussi, et aucun de ces deux verdicts ne sera présenté sans lui.
