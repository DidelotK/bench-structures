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

---

## Deuxieme passe : analyses 03 a 07

La premiere passe portait sur le rapport 01, le README et l'analyse 02. Celle-ci couvre les
cinq analyses restantes. Meme discipline : chaque constat a ete **reverifie depuis les
fichiers** avant toute correction, et deux constats de relecteurs ont ete ecartes ou revus
a la baisse parce que la verification ne les soutenait pas.

### Ce qui a ete corrige

| # | Ou | Ce qui etait affirme | Ce que disent les fichiers |
|---|---|---|---|
| 03-D | rapport 03, conclusion de la phase 2 | H8 « atteint tout juste son seuil **sans le franchir** » | `test_frequence.json` : `H8_ic95` = [0,5650 ; **0,6003**] pour un seuil de 0,60. La borne haute le franchit. Le rapport ecrivait ailleurs « l'IC atteint le seuil » et « sa borne haute atteint 0,6003 » : trois formulations du meme fait, dont la plus favorable au recit etait la seule en conclusion. Le verdict « non tranchee » ne change pas. |
| 03-B | rapport 03, tableau 4 | une colonne « p » | `09_tables03.py` prenait `p_inf` ou `p_sup` selon le signe du ratio, sans le dire : une p **unilaterale** dont la queue changeait de cote d'une ligne a l'autre. La queue est desormais notee en clair (« sous » / « sur »). |
| 03-F | `results/tables03.md` | H8 « rejetee », H9 « atteinte » | Les clefs `H8_atteinte` / `H9_atteinte` comparent le **point** au seuil ; le verdict se lit sur l'**intervalle**. Le rapport portait la requalification « non tranchee » depuis une relecture anterieure, mais le fichier genere qui le sert, non : le tableau 12 du rapport contredisait sa propre source. Le generateur calcule maintenant le verdict depuis l'IC. |
| 04-D | rapport 04, section 10 | « le rapport tombe de 25,634 a 2,605 » | Les deux valeurs ne sont pas calculees sous la **meme regle d'exclusion**. A regle constante la chute est **plus forte**. La quatrieme valeur, `H6_regle_litterale_contaminee` = **0,318**, que le pre-enregistrement s'engageait a publier, n'etait ecrite nulle part : elle passe **sous 1**, le sens de l'effet s'inverse. |
| 04-E | rapport 04, section 13 | renvoi a `scripts/06_verifie_rapport04.py` | Le fichier s'appelle `11_verifie_rapport04.py`. Renvoi mort, corrige. |
| 05-A | rapport 05, tableau 1 | mediane de **216** orthologues | `sorted(...)[len // 2]` sur un effectif **pair** rend la borne haute des deux valeurs centrales, pas leur moyenne. La vraie mediane est **210** (et 188,5 especes, non 188). **Seul nombre publie franchement faux des sept rapports.** Les deux medianes sont desormais **persistees** dans `results/derives_tables05.json`, pour qu'un verificateur les retrouve au lieu de les accepter sur parole. |
| 05-B | rapport 05, tableau 4 | une seule profondeur affichee | Les cinq comparaisons aux trois profondeurs sont maintenant rendues (15 lignes). |
| 05-C | rapport 05, section 6 | « le seul des cinq tests a trancher » | `comparaison05.json` : **deux** des cinq tranchent (H3 et H4a), en sens opposes. |
| 05-D | rapport 05, section 9 | `QUESTION-05.md` « commite seul avant le premier calcul » | `git log --name-only 7cfc166` : ce commit portait **trois** fichiers, dont un resultat et un script. La chronologie verifiee remplace l'affirmation. |
| 05-E | rapport 05, section 1 | « aucun residu sauvage ne contredit **l'alignement** » | Le controle compare a la **sequence UniProt**, non aux colonnes ; et la regle d'inclusion impose deja cette egalite, donc une bonne part du zero est **garantie par la regle elle-meme**. De plus ce zero n'est ecrit dans aucun `results/*.json`, contrairement a ce que la section 7 affirme de tout chiffre du rapport. Les deux points sont declares. |
| 06-A | `QUESTION-06.md`, regle corrigee | H1 rendue sur le null lisse α = 5, « **0,8677** » | Le tableau de la meme section declare 0,8677 **perime** (calcule avant l'exclusion d'isoforme) et retient **0,8684**. La regle de decision citait le chiffre que son propre tableau invalide. Le rapport publie, lui, porte bien 0,8684 : aucun verdict contamine. |
| 06-B | `QUESTION-06.md`, meme section | ecart « 0,008 a 0,019, soit **45 % a 105 %** » | Les trois ecarts valent 0,0114 / 0,0179 / 0,0183, soit **63 % a 102 %**. L'erreur elargit la plage **vers le bas**, c'est-a-dire dans le sens du propos qu'elle sert. La dependance a l'estimateur reste etablie : le plus faible ecart atteint deja 63 % de la marge. |
| 06-C | `04_tables06.py` | trois pourcentages a point decimal | Les seuls nombres du rapport a ne pas passer par le formateur commun. Ils y passent maintenant : valeurs inchangees, provenance homogene. |
| 07-A | rapport 07, section 9 | « l'ecart depasse dix points, **et dans les deux sens** » | Les trois ecarts valent +9,71, −10,70 et +7,36 points. **Un seul** depasse dix points. La meme affirmation au pluriel (« fausses de plus de dix points ») est corrigee aussi. L'inversion d'ordre des bandes, elle, est bien etablie. |
| 07-B | rapport 07, section 7 | « **rien n'est mesure** entre ce plafond et le minimum du panel » | Les bandes B1, B2 et B3 couvrent precisement cet intervalle, et le rapport le dit lui-meme quarante lignes plus bas. La phrase, ecrite au present, decrivait l'etat anterieur : elle le dit maintenant. |

Les cinq rapports repassent leur verificateur apres corrections : 419, 421, 236, 236 et
656 nombres, tous rattaches a `results/`.

### Ce qui n'a PAS ete corrige, et pourquoi

Quatre constats de l'analyse 07 restent ouverts. Aucun ne rend un chiffre faux ; deux
touchent une conclusion, et je prefere les laisser visibles que les regler vite.

1. **Tableau 15 : la colonne porte `se_moyen`, et `se_median` dit le contraire.** Les deux
   statistiques sont persistees au meme endroit, et le pre-enregistrement **n'arbitre pas**
   entre elles. Sur la mediane des replicats, `se × √K` **monte** avec K dans les trois
   bandes — exactement la tendance que la phrase « aucune des trois bandes ne montre la
   tendance montante » declare absente, et le « 5,6 % sur B3 », chiffre vedette de la
   section, passerait a 26,4 %. Le sens de la conclusion sur B2 et B3 survit a la
   substitution ; la phrase et le chiffre, non. **C'est le constat le plus lourd des sept
   rapports**, et le corriger demande de choisir l'estimateur **et de le declarer** — pas
   de reecrire une phrase. Deux details aggravants a traiter en meme temps : la derniere
   ligne de chaque bande ne repose que sur **un** replicat contre six, ce que le tableau ne
   dit pas, et c'est elle qui ancre les extrapolations.
2. **Un garde-fou qui ne peut echouer qu'a zero.** `02_valide_panel.py` ecarte des variants
   par trois `continue` et ne s'arrete que si la liste finit **vide** ; l'AUROC recalculee
   est ensuite comparee a l'AUROC publiee sans verifier que les deux portent sur le meme
   effectif. Dans cette execution les faits sont bons (1 967 = 1 967), mais
   `QUESTION-07.md` interdit explicitement ce motif : « un `if` qui saute une comparaison
   est une erreur, pas un succes ». Le reste du depot tient la regle ailleurs. C'est une
   correction de **code**, pas de prose, et elle doit etre faite a tete reposee.
3. **Deux « plafonds d'atteignabilite » et deux « Bonferroni » sous le meme nom**, a
   85 lignes d'ecart (z sur 6 bandes contre z sur 3). Aucun verdict ne bascule, mais un
   lecteur qui reporte le premier plafond sur les extrapolations du second tombe a cote.
4. **Trois tableaux montrent un sous-ensemble sans regle ecrite** : le tableau 12 n'affiche
   le point de fonctionnement que pour un score sur trois — et celui des trois qui soutient
   le mieux la phrase ; le tableau 13 annonce « 60 genes tires » la ou les bandes reposent
   sur 58 a 60 ; le tableau 14 rapporte des pourcentages a un denominateur qui n'est pas
   dans sa ligne.

Et, sur l'ensemble du depot, le constat de methode de la premiere passe tient toujours :
**un verificateur qui teste l'appartenance d'un nombre a `results/` ne teste pas sa
provenance.** Je l'ai verifie sur mon propre texte cette nuit — j'avais ecrit dans une note
de correction quatre rapports calcules a la main, et le verificateur n'en a refuse **qu'un**
seul ; les trois autres passaient parce que leurs chiffres figuraient ailleurs par
coincidence. Je les ai tous retires. Seule l'analyse 07 a un verificateur qui remonte a la
**cle**, et c'est le bon modele : les six autres restent a convertir.

---

## Troisieme passe, 2026-12-23 : les quatre constats laisses ouverts

La section precedente declarait quatre constats de l'analyse 07 non corriges. Ils le sont
maintenant, tous les quatre. Je ne reecris pas la liste ci-dessus : elle etait vraie quand
elle a ete ecrite, et une liste de ce qui reste a faire qu'on efface au lieu de la dater ne
vaut rien.

**Un constat de relecteur ecarte en partie, apres verification.** Le relecteur ecrivait que
sur `se_median` la serie `se x racine(K)` **monte** dans les trois bandes. C'est faux : elle
n'est monotone croissante dans aucune des trois, sur aucun des deux estimateurs — je l'ai
calcule. Ce qui est vrai, et qui suffit, c'est que le dernier point se tient de 1,45 a 1,99
fois au-dessus du premier sur la mediane. Le relecteur qualifiait aussi ce point de « constat
le plus lourd des sept rapports » ; la section 13 du pre-enregistrement declare en toutes
lettres qu'**aucun verdict n'en depend**, ce qui le degonfle. C'est le troisieme relecteur de
la serie a surevaluer un constat dans le sens qui l'arrangeait, et la raison pour laquelle
chacun est reverifie depuis les fichiers avant d'etre corrige.

| # | Ou | Ce qui a change |
|---|---|---|
| 07-C | rapport 07, tableau 15 | Le tableau portait `se_moyen` seul. Il porte maintenant **les deux agregations** des replicats, plus le **nombre de replicats** par ligne — la derniere ligne de chaque bande n'en a qu'un, la bande entiere n'admettant pas de sous-echantillon, et c'est elle qui ancre la loi. La phrase « elle l'est [constante] » est remplacee : **aucune des deux colonnes n'est constante**, et la bande qui parait la plus reguliere **change avec l'estimateur** (B3 sur la moyenne a 5,6 %, B2 sur la mediane a 33,0 %). La conclusion « aucune des trois bandes ne montre la tendance montante » est retiree comme trop large : la mesure ne tranche ni dans un sens ni dans l'autre. La section 14 de `QUESTION-07.md` portait la meme surevaluation : note datee, par ajout. Les grandeurs derivees sont **persistees** dans `DERIVES`, donc opposables. |
| 07-D | `scripts/02_valide_panel.py` | Le garde-fou ne pouvait echouer qu'a **zero** variant recalcule. Il s'arrete desormais des que l'effectif recalcule differe de l'effectif publie, **fut-ce d'un seul variant** — sans quoi l'AUROC recalculee serait comparee a l'AUROC publiee sur deux populations differentes, et l'ecart attribue a la voie de calcul. C'est la regle que `QUESTION-07.md` l. 143-144 pose et que ce script etait le seul du depot a ne pas tenir. La phrase « aucun laisse de cote » du tableau 2, qui etait du **texte en dur**, derive maintenant du comptage. |
| 07-E | rapport 07, sections 11 et 15 | Les deux « plafonds d'atteignabilite » portent desormais leur base de correction (grille a 6 bandes contre recensement a 3), et le second explique pourquoi il differe du premier, avec les deux z. Les deux valeurs etaient justes, chacune pour son perimetre ; seul leur nom commun trompait. |
| 07-F | rapport 07, tableaux 12, 13 et 14 | Tableau 12 : le point de fonctionnement est rendu **pour les trois scores**, et non pour le seul qui soutenait la phrase. Le score omis, `cons_freq_mutant`, dit le contraire des deux autres — la voie en masse y designe **plus** de benins a relire (76 contre 56) et pres des trois quarts de l'union sont communs. La phrase est donc rendue « sur deux scores sur trois ». L'absence des pathogenes manques, que la section 11 n'excluait pas, est declaree comme une lacune de la mesure. Tableau 13 : « chaque bande compte 60 genes tires » devient le compte reel, **58 a 60 genes retenus**, avec un sous-tableau par bande portant genes tires, genes retenus, variants apparies et **pathogenes** — cette derniere colonne expliquant l'essentiel des largeurs d'intervalle et manquant jusque-la. Tableau 14 : le denominateur des pourcentages (genes **apparies**, moins nombreux que les genes **pris** de la meme ligne) est maintenant dans la cellule et dans l'en-tete. |

### Verifications de cette passe

Le verificateur du rapport 07 repasse : **782 nombres, 379 rendus distincts, chacun
recontrole contre sa cle**, controle negatif a 89,3 %. Les quatre autres analyses sont
inchangees et repassent. Deux points que je verifie plutot que de les supposer : la mediane
des orthologues du perimetre, calculee par `sorted(...)[n // 2]` comme celle du rapport 05
qui etait fausse, porte ici sur **6 421 genes, un effectif impair** — l'indice rend donc la
vraie mediane, il n'y a pas de defaut. Et le nouveau garde-fou a ete **teste sur sa
condition**, pas seulement compile : il passe a 1 967 contre 1 967 et s'arrete a 1 966
contre 1 967, la ou l'ancien ne s'arretait qu'a zero.

**Ce que je n'ai pas pu verifier.** `02_valide_panel.py` n'a pas ete rejoue de bout en bout :
il lit le dump Ensembl, et une re-execution complete n'etait pas justifiee pour un garde-fou
dont la condition est testable a part. Les effectifs persistes dans
`validation_panel07.json` (1 967 publies, 1 967 recalcules, `non_recalcules` vide) disent
qu'il passerait.

---

## Quatrieme passe, 2026-12-23 : de l'appartenance a la provenance

Cette passe ne corrige pas un chiffre : elle change le critere que les verificateurs
appliquent. Les passes precedentes ne sont pas reecrites, et ce qui y est declare « non
corrige » le reste tant que personne ne l'a corrige.

### Ce qui a motive le changement, mesure et non suppose

Un verificateur qui teste l'APPARTENANCE — « ce nombre existe quelque part dans
`results/*.json` » — est beaucoup plus faible qu'il n'en a l'air. La mesure a ete faite le
2026-12-22 sur un texte de la meme main que ces notes : une note de correction contenant
quatre facteurs calcules a la main n'en a vu refuser qu'UN. Les trois autres passaient
parce que leurs chiffres figuraient ailleurs par coincidence. Sur des resultats denses,
« ce nombre existe quelque part » ne veut presque rien dire.

Seule l'analyse 07 remontait deja a la cle. Les six autres testaient l'appartenance.

### Ce qui a ete fait

Le mecanisme de l'analyse 07 a ete extrait dans `scripts/provenance.py`, partage par les
sept analyses, avec une amelioration : l'analyse 07 enregistre `n(100 * part, 1)`, donc une
valeur deja multipliee dont son verificateur doit deviner la transformation inverse ; le
module prend la fraction et porte le facteur 100 lui-meme, de sorte que la valeur
enregistree EST celle de la cle et que la verification devient une egalite.

Cote generateur, chaque nombre affiche passe par un registre qui retient (rendu, valeur
source, format). A la fin, chaque rendu est rattache a une cle de `results/*.json` ; un
orphelin ARRETE le generateur. Cote verificateur, le manifeste n'est pas cru : chaque cle
annoncee est reparcourue, la valeur relue, le format reapplique, l'egalite exigee.

| Analyse | Nombres du rapport | Rendus recontroles | Controle negatif |
|---|---:|---:|---:|
| 02 positions mixtes | 198 | 179 | 85,4 % |
| 03 PM5 contre frequence | 197 | 170 | 87,8 % |
| 04 asymetrie temporelle | 197 | 167 | 88,8 % |
| 05 conservation orthologues | 90 | 70 | 78,9 % |
| 06 ClinVar complet | 120 | 96 | 84,2 % |
| 07 conservation genome | 782 | 379 | 89,3 % |

Chaque garde-fou a ete teste en le cassant : coquille dans le rapport, cle modifiee sous le
manifeste, fichier de tableaux edite a la main, nombre fabrique dans une f-string. Les
quatre sont refuses, avec un code de sortie non nul.

### Ce que la conversion a trouve

**Un chiffre faux dans un rapport publie.** Le rapport 03 ecrivait « 23,20 % concentres sur
la seule valeur 1e-05 ». La cle qui porte cette grandeur vaut 0,232 198 99, soit 23,22 %.
Aucune cle d'aucun fichier ne redonne 23,20. L'ancien controle l'acceptait parce que
« 23,2 » existait ailleurs. Corrige.

**Une verification croisee qui se comparait a sa propre copie.** Le tableau 3 de l'analyse
02 compare ses comptes a ceux de l'analyse 01 ; la colonne « Analyse 01 » etait SAISIE A LA
MAIN dans la f-string (`1 425`, `12`). Elle coincidait donc forcement. Elle est maintenant
relue de `results/substitution_signal.json`. Les valeurs sont les memes, mais la
comparaison existe.

**Des grandeurs affichees qui n'etaient persistees nulle part.** Chaque analyse en a eu une
ou deux : une etendue d'estimateurs calculee par un `max(...) - min(...)` en ligne, une
grille de profondeurs qui ne vivait que dans les CLES d'un dictionnaire, un arrondi a la
main (« 2,3 millions ») sans cle derriere, des fractions de lignes qui n'apparaissaient
que dans la prose. Elles sont desormais ecrites dans un fichier de derivees.

**Quatre nombres qui s'affichaient sans passer par aucun formateur.** Dans le depot voisin,
`str` servait de formateur a des colonnes entieres, et deux flottants s'imprimaient avec un
point decimal la ou tout le depot ecrit une virgule (`0.0`, `1.5`, plus `±0.1` et `±0.02`).
Corriges.

**Une description de garde-fou devenue fausse.** Les rapports 02, 03 et 04 decrivaient un
controle d'appartenance qui n'existe plus, et deux d'entre eux disaient que le controle
negatif perturbe « le dernier chiffre » alors qu'il en perturbe un tire au hasard sous
graine fixe — plus severe, pas moins. Le rapport 07, lui, DECRIVAIT comme une simple
appartenance un controle qui remontait deja a la cle, et attribuait a cette faiblesse la
fuite de deux defauts qui sont en realite passes par une autre : une cle juste peut etre la
mauvaise cle pour la phrase qui l'entoure. Les quatre phrases sont corrigees.

### Un defaut introduit par cette passe meme, et trouve par trois relectures

`sans_signe()`, la forme canonique de comparaison, ne retirait pas le signe pour cent,
alors que l'extracteur de nombres du rapport s'arrete au premier caractere non numerique.
Un rendu « 6,53 % » devenait donc `6,53%` d'un cote et `6,53` de l'autre : **aucun
pourcentage verifie ne pouvait se rattacher au nombre que le rapport affiche**, et toute
analyse employant cette mise en forme voyait tous ses pourcentages declares orphelins. Le
defaut poussait vers le mauvais correctif — mettre des grandeurs mesurees dans la liste des
constantes autorisees. Il n'avait pas ete vu parce que l'analyse 05, prise comme modele,
n'emploie que les entiers et les decimaux. Trois relectures l'ont signale independamment,
sans le corriger, comme il leur etait demande. Corrige a la source le jour meme.

### Ce qui n'est PAS corrige, et pourquoi

**La limite de fond demeure, et elle est la plus importante : ce controle n'etablit pas que
le rapport dit vrai.** Il etablit que ses chiffres ne sont pas inventes. Il ne verifie pas
que la cle est la BONNE pour la phrase qui l'entoure.

Cette limite se realise concretement, et les cas sont nommes plutot que passes sous
silence : l'analyse 06 ecrit « l'analyse 05 ne porte que sur 13 genes », accepte parce que
13 est aussi le nombre de genes ecartes de Q a la profondeur >= 10 — ce n'est pas la meme
grandeur ; « le rapport 01 ne disposait que de 6 genes evaluables », accepte parce qu'une
autre cle vaut 6 ; les libelles « alpha = 1 » et « alpha = 10 » passent par un numero de
section et une profondeur, la grille des lissages essayes n'etant ecrite nulle part.
L'analyse 02 ecrit « 12 positions et 21 paires », ou le 21 est une grandeur de l'analyse 01
qui passe parce que 21 est aussi un compte de positions de KRAS.

Autres limites declarees :
- **Les nombres ecrits en toutes lettres echappent entierement** (« neuf fois », « six fois
  plus », « vingt fois plus »). Aucun n'est persiste, rien ne les verifie.
- **Le signe n'est pas capture** : un nombre juste ecrit a l'envers passe toujours.
- **Aucune mise en forme exponentielle** : les quatre medianes de frequence en `2e-05` du
  tableau 11 de l'analyse 03 ne passent par aucun registre.
- **Un nombre cite d'une autre analyse n'a pas de cle a reparcourir.** Le module ne lit que
  le `results/` de son analyse. Trois valeurs sont dans ce cas (`2 277 937` en 04,
  `187 049` en 03, `21` en 02), declarees comme constantes avec leur origine faute de mieux.
- **`rapport-01` n'a toujours aucun verificateur**, et les rapports 02 et 03 du depot voisin
  utilisent encore l'ancien controle d'appartenance. Le rapport 02 de ce depot voisin a un
  orphelin anterieur, `0,1371`, dans une citation en bloc.
- **Les trois verificateurs d'`audit-scoring` ne sont pas convertis.**
- **Aucune relecture humaine exterieure.** Cela reste la limite la plus serieuse de tout ce
  travail, et aucune machinerie de verification ne la remplace.

---

## Cinquieme passe, 2026-12-23 : ce qu'`audit-scoring` faisait deja

Demande : convertir les trois verificateurs d'`audit-scoring` au modele par cle. **Il n'y
avait rien a convertir.** Les trois le faisaient deja, et sur deux points ils vont plus loin
que le module ecrit ici. L'affirmation contraire, portee dans la note precedente et dans un
message, etait fausse : elle etait reprise sans verification.

Verifie en lisant le code et en l'executant, pas en lisant les docstrings :
`01_verifie_citations.py` ne verifie pas des nombres du tout — il relit chaque citation de
code dans l'archive source, apres avoir recalcule son empreinte SHA-256 (20 citations, 75
lignes confrontees). `05_verifie_rapport.py` (212/212 rendus re-derives, controle negatif
0,905) et `10_verifie_rapport_q02.py` (207/207, controle negatif 1,000) remontent a la cle
exactement comme le fait ce depot depuis aujourd'hui.

### Premier avantage, repris ici

**Leurs verificateurs reecrivent la mise en forme, au lieu de la partager avec le
generateur.** Volontairement autrement : decoupage manuel des milliers plutot qu'une
f-string. Si le verificateur rejoue la mise en forme avec le MEME code, une erreur dans ce
code est identique des deux cotes et s'annule : la comparaison passe et le defaut reste
invisible. Ce depot partageait son formateur.

`provenance.py` a donc recu une seconde implementation, construite autrement (arithmetique
decimale exacte au lieu du formatage flottant du C), et les trois points de controle
exigent desormais que les DEUX rendent la meme chaine ; une divergence arrete le script.
Confronte sur 322 280 comparaisons, 23 020 valeurs par quatorze mises en forme : zero
divergence.

Ce que la confrontation a trouve, au premier essai :

1. **La premiere version de la seconde implementation etait fausse.** Sur « n:1 » applique
   a 0,05, la f-string rend « 0,1 » et elle rendait « 0,0 » : multiplier par 10 avant
   d'arrondir efface l'exces binaire qui decide de l'arrondi. Corrigee par de
   l'arithmetique decimale exacte. Un code partage n'aurait rien montre.
2. **`mil` appliquee a un flottant rendait un POINT decimal** — « 12.0 », « 1 290.0 » — la
   ou tout le depot ecrit une virgule. Aucun rendu de ce genre n'atteignait les tableaux,
   les valeurs concernees se trouvant etre des entiers, mais le piege etait arme ; c'est la
   meme classe de defaut que les quatre corriges la veille dans le depot voisin. Corrige
   (`f"{v:,.0f}"`), `tables07.md` identique a l'octet pres.
3. **Le verificateur de l'analyse 07 avait la forme de l'independance sans la substance** :
   son formateur etait un fichier separe, mais son code une copie des memes f-strings. Il
   est maintenant confronte lui aussi. Sa mise en forme « gio » n'a pas de seconde
   implementation et reste verifiee par un seul code : c'est dit dans le script.

### Second avantage, PAS repris, et c'est la prochaine faiblesse a corriger

**Chez eux, le generateur RECOIT le chemin de la cle** — il s'ecrit `v("cycle",
"n_cellules")` — et lit la valeur a travers lui. Le manifeste enregistre donc la vraie
source du nombre.

**Ici, `ecris_manifeste` fait l'inverse : il CHERCHE, apres coup, les cles dont la valeur
correspond au nombre affiche.** La « provenance » d'un rendu est donc un ENSEMBLE DE
CANDIDATS, pas sa source, et le controle passe des qu'UNE de ces cles le reproduit. Mesure
sur l'analyse 07 : le rendu « 12 » est rattache a deux cles, l'une portant l'entier 12,
l'autre le flottant 12,0 — et seule la premiere le reproduit. Le contrôle passe grace a
elle, alors que l'autre cle, listee comme provenance, ne designe pas ce nombre.

Corriger cela demande que chaque generateur declare la cle qu'il lit, au lieu de laisser le
module la deviner. C'est une reecriture des cinq generateurs concernes, pas un correctif :
elle n'est pas faite, et elle est nommee ici plutot que passee sous silence. En l'etat, ce
depot etablit « ce nombre est la mise en forme d'une valeur qui existe sous au moins une cle
plausible », la ou `audit-scoring` etablit « ce nombre vient de CETTE cle ». La difference
est reelle.
