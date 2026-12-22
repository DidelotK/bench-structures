# Relecture adverse du 22 décembre 2026 — constats, puis corrections

Ce fichier consigne les constats d'une relecture adverse menée le 22 décembre 2026 au soir.

**L'ordre des opérations, dit exactement.** Les constats ci-dessous ont été **écrits avant** que la
moindre correction ne soit appliquée, et chacun a été vérifié depuis les fichiers avant d'être
écrit. Ils n'ont en revanche **pas été commités avant** les corrections : constats et réparations
arrivent dans la même série de commits, le même soir. Dire le contraire serait précisément le genre
d'affirmation de chronologie que cette relecture est allée chercher ailleurs dans le dépôt — une
première version de ce fichier l'écrivait, et c'est corrigé ici.

La section « Corrections appliquées », en fin de document, dit lesquelles ont été faites et ce qui
a été laissé.

**Avertissement sur l'étendue.** Cette relecture n'a porté que sur `rapport-01-benchmark.md` et
l'analyse 02. Le dépôt compte **sept rapports** ; les analyses 03 à 07 ont été relues dans un
second temps, et leurs constats figurent plus bas s'il y en a. Tant qu'une section ne les
mentionne pas, elles n'ont pas été examinées sous cet angle.

## Pourquoi cette relecture a eu lieu

Une relecture adverse d'un dépôt voisin (`audit-scoring`, non publié) a trouvé qu'un tableau n'y
montrait les résultats que pour deux jeux de données sur quatre, et que c'étaient les deux où le
résultat était le moins gênant pour la phrase qui suivait. Chaque chiffre affiché était exact et
re-dérivable depuis son fichier de résultats. Rien n'était faux : il manquait la moitié du tableau.

Ce dépôt dispose d'un vérificateur qui contrôle que chaque nombre publié provient d'une clé de
fichier de résultats. Ce vérificateur ne peut pas voir la classe de défaut ci-dessous, puisqu'elle
ne contient aucun chiffre faux. La relecture a donc porté uniquement sur ce qu'il ne sait pas voir :

1. un sous-ensemble montré sans règle écrite ;
2. une arithmétique faite en prose à partir de chiffres justes, mais qui les compte mal ;
3. un en-tête de colonne recouvrant deux grandeurs différentes ;
4. une affirmation d'ordre des opérations non vérifiable.

## Constats vérifiés indépendamment

Les trois suivants ont été revérifiés depuis les fichiers, séparément de la relecture.

### A. « Les deux tiers des lignes de ClinVar » — faux

`analyse-02-positions-mixtes/rapport-02-positions-mixtes.md`, ligne 127.

Le tableau situé immédiatement au-dessus donne 9 364 263 lignes lues et 4 715 923 écartées à cette
étape, soit **50,36 %** : la moitié, pas les deux tiers. Chaque chiffre du tableau est exact, et le
journal de filtrage boucle au variant près. C'est l'arithmétique faite en prose qui est fausse, à
trois lignes du tableau qui la dément.

### B. Le relevé de 196 s n'est plus dans `results/`

Cité cinq fois : `QUESTION.md` lignes 154 et 177, `SETUP.md` ligne 200,
`rapport-01-benchmark.md` lignes 426 et 860.

`results/scoring_esm2_t33_650M_UR50D.json` porte aujourd'hui `elapsed_seconds = 159.1`. Le relevé
du 3B, lui, n'a pas bougé (`444.7`).

Trois conséquences. Le nombre 196 n'est re-dérivable depuis aucun fichier de `results/`, ce qui
contredit l'affirmation du rapport selon laquelle aucun chiffre n'est écrit à la main, et la règle
énoncée par le `README.md`. Le ratio « 2,3 fois plus lent » rapproche deux exécutions différentes :
avec les deux chiffres actuellement persistés, 444,7 / 159,1 = **2,80**. Enfin, l'affirmation que
les chiffres publiés sont ceux de l'exécution Windows ne vaut plus pour le relevé 650M.

### C. « Trois des cinq hypothèses pré-enregistrées sont rejetées » — ne correspond à aucun décompte

`rapport-01-benchmark.md`, ligne 24.

`results/verdicts.json` donne, parmi les cinq hypothèses pré-enregistrées H1 à H5, **deux** rejets
(H2 et H5). Le troisième rejet est H6, qui provient d'un amendement et n'était donc pas
pré-enregistré. La ligne 595 du même rapport écrit par ailleurs « trois rejets sur sept », ce qui
est exact mais sur un autre dénominateur. Accessoirement, la même ligne énumère « les hypothèses
confirmées (H1, H3, H4) » alors que H7 est également atteinte.

## Constats de la relecture, non revérifiés un à un

Rapportés tels que la relecture les a étayés, avec fichier et ligne. Ils demandent chacun une
vérification propre avant correction.

- **Tableau du seuil relâché** (`rapport-01-benchmark.md` 202–213) : deux gènes affichés sur les
  douze que contient `results/metrics_esm2_t33_650M_UR50D.json`. Ce sont le maximum et le minimum,
  règle de sélection nulle part écrite. Le `QUESTION.md` promettait au contraire un tableau séparé
  pour ces gènes, qui n'existe pas. La médiane du sous-ensemble relâché (0,892) est proche de celle
  du jeu primaire (0,906), ce que la phrase « ces deux lignes ne mesurent rien » laisse mal
  pressentir.
- **Les huit gènes non évaluables** (lignes 50–53) : le motif annoncé — absence de variants bénins
  annotés — ne vaut pas pour trois d'entre eux (APC, CDH1, RB1), qui sortent faute de pathogènes.
  Les contre-exemples cités en prose (lignes 173–177) sont les trois qui partagent le motif annoncé.
- **« 3 des 4 prédicteurs naïfs »** (ligne 629) : vrai à 3B, faux sur le modèle primaire
  pré-enregistré, où ce sont deux sur quatre. La phrase ne dit pas à quelle taille elle vaut. De
  plus, l'entropie de position y est comptée parmi les prédicteurs naïfs alors que le rapport écrit
  ailleurs qu'elle n'est pas indépendante du modèle testé.
- **Tableau des verdicts** (585–593) : les lignes H6 et H7 portent cinq cellules pour un en-tête de
  six colonnes. Rendu tel quel, le verdict tombe dans la colonne du 3B. La grandeur de H6 est une
  différence entre les deux tailles, qu'aucun des deux en-têtes ne recouvre.
- **Grille par gène** (279–288) : seule la colonne 650M est publiée. Les six valeurs du 3B existent
  dans `results/metrics_esm2_t36_3B_UR50D.json`. L'étendue affichée (0,089) est la plus petite des
  deux ; celle du 3B vaut 0,1238, et c'est à 3B que le rapport conclut à une hétérogénéité soutenue.
- **Tableau C2** (640–643) : deux lignes sur les dix disponibles dans `results/heterogeneite.json`.
  Les prédicteurs dont le franchissement du seuil sert l'argument de C1 ne voient pas leurs propres
  tests d'hétérogénéité affichés.
- **« Trois à quatre fois plus larges »** (ligne 685) : deux des quatre lignes du tableau sont sous
  trois fois (×2,83 et ×2,79), et pour les prédicteurs non affichés l'élargissement est de ×1,4 à
  ×1,8. La phrase est écrite sans restriction.
- **`README.md` ligne 157** : « écart max 0,00e+00 » est restreint, dans le corps du rapport, aux
  métriques calculées à partir de scores donnés. Le README retient le membre de phrase et laisse
  tomber la condition qui le rend vrai.
- **Un prédicteur absent** du tableau intra-position (391–397) : `score_hydropathy` figure dans
  `results/substitution_signal.json` à égalité avec Grantham, et dans le tableau global de la
  section 3, mais pas ici.
- **La grandeur attachée au chiffre 0,9517** varie selon l'endroit : le corps du rapport écrit que
  l'énoncé défendable est « une statistique dérivée de la seule position récupère 95 % du pouvoir
  discriminant au-dessus du hasard », là où le `README.md` écrit « 95 % du signal au-dessus du
  hasard est positionnel ».

## Ce que la relecture a vérifié sans rien trouver

À noter, parce qu'un contrôle qui passe est un résultat :

- **Les affirmations d'ordre des opérations tiennent.** La chronologie citée par le rapport 01 est
  corroborée par l'historique git, de même que celle de l'analyse 02. Aucune AUROC n'était committée
  au moment où le rapport dit que la composition a été vue.
- **L'arithmétique du rapport 02 se re-dérive**, à l'exception du constat A : journal de filtrage,
  fractions par niveau de preuve, ratios, et grilles complètes des tableaux du nul C.
- Les intervalles groupés, les verdicts et les quantiles de `rapport-01` correspondent aux fichiers
  de résultats.

## Doutes que la relecture ne peut pas étayer

- Le rapport attribue la section 8bis à une relecture adverse **externe**. Le commit existe et est
  postérieur à la publication, mais rien dans le dépôt n'établit ce caractère externe.
- `README.md` ligne 92 écrit « 12 des 13 gènes du panel » quand le panel en compte 14 partout
  ailleurs ; l'adjectif « évaluables » semble avoir été perdu.
- Un renvoi de `analyse-02` pointe vers « le nul C de l'analyse 03 » alors que le nul C du fichier
  est celui de l'analyse 02 ; il s'agit peut-être de deux nuls homonymes.

## Portée de ce fichier

Ces constats portent sur la correspondance entre ce que les chiffres montrent et ce que les phrases
en disent. Ils ne portent pas sur la validité scientifique du travail ni sur ses conclusions, et
aucun d'eux ne met en cause un calcul.

Le dépôt est public. Les constats A, B et C sont des énoncés faux ou non étayés actuellement
lisibles en ligne. Ils sont consignés ici avant correction, et non corrigés dans le même geste,
parce qu'un texte qui porte ses erreurs par écrit vaut mieux qu'un texte réparé par quelqu'un qui a
intérêt à ce que la réparation suffise.

---

## Corrections appliquées, le 22 décembre 2026 au soir

Appliquées après que les constats ci-dessus eurent été écrits et commités. **Aucun chiffre de
résultat n'a été modifié** : tous étaient justes, et c'est établi. Seuls des énoncés ont changé.

| Constat | Ce qui a été fait |
|---|---|
| A — « les deux tiers » | Remplacé par « la moitié (50,4 %) », valeur du tableau situé juste au-dessus. |
| B — les 196 s absents de `results/` | L'exception est désormais **déclarée** en tête de rapport, et une note de la section « Reproduire » dit que le fichier porte 159,1 s depuis une ré-exécution, valeur qui ne correspond ni au relevé Windows ni à celui de WSL2 et dont la plateforme n'est pas tracée. Le rapport de vitesse est donné à 2,8 d'après les relevés persistés, 2,3 d'après l'exécution d'origine. |
| C — « trois des cinq hypothèses » | « Trois hypothèses sur sept, dont deux des cinq pré-enregistrées », avec le nom de celle qui vient d'un amendement. La liste des hypothèses confirmées, qui omettait H7, est complétée. |
| Les huit gènes non évaluables | Le motif est désormais exact : cinq sortent faute de variants bénins, **trois faute de variants pathogènes** (APC, CDH1, RB1), avec leurs effectifs. |
| Tableau du seuil relâché | Les **douze** gènes du sous-ensemble sont donnés, là où seuls le maximum et le minimum étaient montrés, avec leur médiane (0,892) et le constat que les dix lignes absentes ne ressemblaient pas à du bruit. |
| Grille par gène | La colonne 3B est ajoutée au tableau de la section 4, et l'étendue est donnée aux deux tailles (0,089 et 0,124). |
| Lignes H6 et H7 du tableau des verdicts | Les deux lignes avaient cinq cellules pour six colonnes, ce qui décalait le verdict dans la colonne du 3B. Corrigé, en disant que la grandeur de H6 est une différence entre les deux tailles qu'aucune colonne ne recouvre. |
| « 3 des 4 prédicteurs naïfs » | Compté **par taille** et non plus en union des deux : deux à 650M, trois à 3B. `scripts/10_tables_correction.py` produit désormais la phrase correcte. L'ablation n'est plus rangée parmi les prédicteurs naïfs. Une note datée est ajoutée dans `QUESTION.md`, sans réécrire l'amendement. |
| Tableau C2 | Les **cinq** prédicteurs y figurent, au lieu des deux lignes ESM-2. Les trois prédicteurs naïfs sont donnés une seule fois, le script vérifiant par assertion qu'ils ne dépendent pas du modèle. |
| « trois à quatre fois plus larges » | « De 2,8 à 4,5 fois », avec les quatre rapports. Deux des quatre étaient sous trois fois. |
| `README.md` — « écart max 0,00e+00 » | La condition qui rend l'énoncé vrai est restituée : elle vaut pour les métriques calculées à partir de scores donnés, pas pour les scores eux-mêmes, dont 3,9 % seulement sont strictement identiques. |
| La grandeur attachée aux 95 % | Le `README.md` et le résumé du rapport employaient la formulation que le corps du rapport déclare lui-même indéfendable. Les deux disent maintenant « une statistique dérivée de la seule position récupère 95 % du pouvoir discriminant au-dessus du hasard », et rappellent pourquoi ce n'est pas une décomposition propre. |
| Hydrophobicité absente | La ligne manquante est ajoutée au tableau intra-position, à égalité avec Grantham. |
| « relecture adverse **externe** » | Le mot « externe » est retiré partout (cinq emplacements, quatre fichiers). Rien dans le dépôt ne l'établissait, et les rapports déclarent par ailleurs qu'aucun relecteur humain extérieur ne les a lus. |

### Un constat qui a changé de sens en le vérifiant

Le tableau C2 ne montrait que deux lignes sur dix, et la relecture y voyait une omission
arrangeante : les prédicteurs dont le franchissement du seuil sert l'argument de la section
n'avaient pas leurs propres tests affichés. En les publiant, **l'argument se nuance dans l'autre
sens** : le Q de Cochran de BLOSUM62 (p = 0,0028) et de Grantham (p = 0,0119) est significatif,
donc leur performance est réellement hétérogène entre gènes. Le seuil de 0,15 ne produisait pas un
faux positif sur eux ; il signalait une hétérogénéité qui existe. La conclusion de la section tient,
mais sa raison n'est pas celle qui était écrite.

### Ce qui n'a pas été corrigé, et pourquoi

- **Le mot « externe » a été retiré, mais la nature des relectures n'est pas décrite.** Celles de
  ce soir ont été conduites par des agents logiciels lisant les fichiers, non par un pair humain.
  Les rapports disent qu'aucun relecteur humain extérieur ne les a lus ; cela reste vrai.
- **Le `README.md` écrit « 12 des 13 gènes du panel »** alors que le panel en compte 14. L'adjectif
  « évaluables » semble avoir été perdu, mais trancher demande de lire l'analyse 07, hors du
  périmètre de cette relecture.
- **Un renvoi de l'analyse 02 pointe vers « le nul C de l'analyse 03 »** quand le nul C du fichier
  est celui de l'analyse 02. Il s'agit peut-être de deux nuls homonymes ; non vérifié.
- **Ce dépôt n'a aucun vérificateur automatique** qui confronte chaque nombre publié à sa clé de
  fichier. Les constats ci-dessus ont tous été trouvés par relecture, et rien ne garantit qu'ils
  soient les seuls. C'est désormais dit en tête du rapport 01.
