# Analyse 06 — ESM-2 sur tout ClinVar : le perimetre tient-il hors des six genes ?

**Reponse courte : oui pour l'essentiel, mais la question que le rapport 01 posait sur son
propre panel reste sans reponse.** Le perimetre constitue compte 61 936 variants sur
6 877 genes, contre 14 genes dans le rapport 01. **Aucun resultat ne porte toutefois sur ce
perimetre entier**, et il faut le dire avant le reste : H1 est rendue sur les 1 828 genes
qui portent les deux classes, H2 sur les 49 genes assez pourvus pour une AUROC intra-gene.
Sur ces perimetres-la, ESM-2 bat l'adversaire qui comptait — celui qui ne connait que
l'identite du gene — et l'heterogeneite entre genes est etablie, mais par un seul des deux
instruments prevus. En revanche **H3, qui demandait si le panel de six genes se generalise, ne
decide rien** : son intervalle de confiance enjambe son propre seuil, aux deux tailles de
modele.

Pre-enregistrement : [`QUESTION-06.md`](QUESTION-06.md), avec **deux amendements et une
correction**, tous commites avant tout calcul **a l'echelle complete** — c'est le
qualificatif exact, et le pre-enregistrement l'emploie lui-meme. Un essai a echelle reduite,
sur 300 genes, avait tourne avant les amendements, et c'est lui qui a attrape une inversion
de signe d'ESM-2 puis montre que H1 basculait selon l'adversaire retenu. Ecrire « avant la
premiere ligne de scoring » serait donc faux.

> **C'est un elargissement, pas une reparation.** Cette analyse ne corrige ni le bootstrap
> stratifie par etiquette, ni les seuils non calibres du rapport 01 : c'est la section 8bis
> du rapport 01 qui l'a fait, et elle reste la reference sur ces deux points. Aucun chiffre
> d'ici ne les annule.

---

## 1. Le perimetre, et ce qui en a ete retire

Rien n'a ete retelecharge : le perimetre sort du recensement de l'analyse 03, lui-meme tire
du dump ClinVar deja sur disque. Le niveau de preuve est le meme que celui du rapport 01,
au moins deux etoiles.

<!--T1-->

Une exclusion merite d'etre lue avant tout resultat, parce qu'elle porte sur la
correspondance entre les positions de ClinVar et celles de la sequence scoree. Le compteur
de discordance du residu sauvage vaut zero, mais **ce zero ne prouve rien** : il reteste une
condition que le recensement amont garantissait deja. Le diagnostic qui mesure vraiment la
question est en amont, et il a conduit au second amendement du pre-enregistrement — les
genes dont l'isoforme retenue est vraisemblablement la mauvaise sont ecartes, au prix de
684 variants.

## 2. Pourquoi l'AUROC poolee ne peut pas etre le resultat principal

Une AUROC calculee sur 61 936 variants repartis sur 6 877 genes est flattee par la seule
structure des genes : les genes different en prevalence, et un score qui ne saurait **que**
de quel gene il s'agit obtient deja beaucoup. C'est pour cela que le pre-enregistrement a
designe le null d'identite de gene comme le vrai adversaire, et non le hasard.

<!--T2-->

## 3. H1 — ESM-2 contre le null d'identite de gene

Le chemin qui mene a ce tableau est la partie la plus instructive de l'analyse, et il est
entierement dans le pre-enregistrement : le null tel qu'il avait d'abord ete code mesurait
une **fuite d'etiquette**. Sur les genes ne portant qu'une seule classe, « la prevalence du
gene » n'est pas une prediction, c'est l'etiquette elle-meme. Avec cette version, H1 aurait
conclu qu'ESM-2 perd, et c'eut ete le titre du rapport.

Une relecture adverse a ensuite trouve un second defaut dans la correction elle-meme : le
laisser-un-dehors brut n'estime rien sur un gene a un seul variant, et le garde-fou cense
proteger la division fabriquait une valeur. Le lissage vers la prevalence globale repare ce
point, et **l'ecart entre estimateurs est du meme ordre que la marge** — autrement dit, le
verdict dependait d'un choix qui n'avait pas ete declare.

<!--T3-->

**Ce que H1 etablit** : au-dela de ce que l'identite du gene permet de deviner, ESM-2
apporte un signal propre, et l'intervalle de confiance — groupe par gene, 10 000 tirages —
est entierement au-dessus de la marge. **Ce qu'elle n'etablit pas** : rien sur la
conservation evolutive, qui n'est pas dans ce perimetre et que l'analyse 05 traite sur 13
genes seulement.

## 4. H2 — l'heterogeneite entre genes, cette fois correctement outillee

C'est la reparation la plus nette par rapport au rapport 01. Celui-ci comparait une etendue
max−min a un seuil de 0,15 que rien ne calibrait, et le tableau C1 de la section 8bis a montre que
trois des quatre predicteurs naifs le franchissaient sur les memes six genes — dont deux
des la taille 650M, et l'entropie de position a 3B. Personne ne soutiendrait que BLOSUM62
ou Grantham mesurent une performance homogene entre genes : le verdict etait
ininterpretable. Ici, l'etendue est comparee a **sa propre distribution nulle**, et le Q de
Cochran avec son I² repond a la question sous une forme qui a une loi.

<!--T4-->

La conclusion tient aux trois profondeurs : **la performance d'ESM-2 varie reellement d'un
gene a l'autre**, de 0,6914 a 0,9996 chez les 49 genes les mieux pourvus. Une AUROC globale
resume donc mal ce que le modele fait sur un gene donne.

**Mais elle tient par un seul des deux instruments.** La distribution nulle de l'etendue —
celle que ce rapport presente comme la reparation du rapport 01 — n'atteint le seuil
pre-enregistre a aucune des trois profondeurs. C'est le Q de Cochran qui porte le verdict,
seul. Le tableau ci-dessus le dit ligne par ligne ; je l'avais d'abord omis, alors que le
script le calculait depuis le debut.

## 5. H3 — et la question du panel reste ouverte

<!--T5-->

<!--T6-->

Il faut dire ce qui s'est passe sans l'adoucir. **J'avais d'abord annonce que ce verdict
s'inversait avec la taille du modele.** C'etait faux, et la facon dont c'etait faux est
exactement celle que ces deux depots corrigent depuis deux jours : deux estimations
ponctuelles comparees a un seuil, sans quantification de l'incertitude, alors que la
relecture adverse avait deja signale que H3 n'avait aucun intervalle de confiance.

Un defaut de convention trouve en chemin aurait suffi a lui seul : la mediane ponderee
prenait la premiere valeur dont le cumul depasse la moitie, ce qui differe de la moyenne des
deux valeurs centrales pour un groupe de taille **paire**. Le panel compte six genes.
Sous l'ancienne convention, l'ecart du 650M ressortait plus grand que celui publie,
d'une quantite du meme ordre que le seuil lui-meme : une divergence de convention
suffisait a faire basculer le verdict. Le chiffre exact et sa verification sont dans le
message du commit `f344c1f`, et la mediane ponderee se reduit desormais exactement a la
mediane ordinaire a poids unitaires.

## 6. H4 et H5

<!--T7-->

**H4 ne tranche pas, et c'est dit depuis le pre-enregistrement** : l'entropie de position
est tiree de la meme distribution masquee que le log-odds, donc l'ablation est **emboitee**.
La version non emboitee est dans l'[analyse 05](../analyse-05-conservation-orthologues/),
avec un comparateur exterieur a ESM-2, et c'est elle qui fait foi sur « position contre
substitution ».

**H5 est partielle, et il faut voir a quel point** : le Spearman vaut 0,2002 pour un seuil
« n'explique pas » fixe a 0,20. Deux dix-millemes separent le verdict rendu de son voisin,
et aucun intervalle de confiance n'accompagne ce coefficient. La regle de decision ne
discrimine donc rien ici — c'est le constat fait pour H3, et il vaut ici aussi. Sa p-value
par permutation ne rejette pas l'absence de lien. Ce qu'on peut dire : ces donnees ne
montrent pas que l'AUROC intra-gene suit la composition du gene, et elles ne permettent pas
davantage d'affirmer qu'elle en est independante.

## 7. Le controle de taille, et ce qu'il a servi a trouver

<!--T8-->

## 8. Ce que cette analyse etablit

1. **ESM-2 apporte un signal au-dela de l'identite du gene**, sur un perimetre de 1 828
   genes, avec un intervalle de confiance groupe par gene entierement au-dessus de la marge.
2. **Sa performance est heterogene entre genes**, etabli par le Q de Cochran aux trois
   profondeurs — et par lui seul : la distribution nulle de l'etendue, l'autre instrument
   prevu, n'atteint le seuil pre-enregistre a aucune d'elles.
3. **Le perimetre du rapport 01 n'etait pas une limitation fatale** pour H1 et H2. Mais
   leurs perimetres sont de 1 828 et 49 genes, pas les 6 877 du jeu : la seule quantite
   calculee sur 6 877 genes est l'AUROC poolee, dont la section 2 explique qu'elle ne peut
   pas etre le resultat principal.

## 9. Ce qu'elle n'etablit pas

1. **H3 ne decide rien.** Le panel de six genes ne permet pas de trancher un ecart de
   medianes contre ce seuil, a aucune des deux tailles de modele. Le verdict pre-enregistre
   est conserve mais ne doit pas etre cite comme un fait.
2. **L'etendue de l'AUROC intra-gene n'est pas etablie au-dela de son nul**, a aucune
   profondeur : H2 ne tient que par le Q de Cochran. Et un parametre non declare, le
   plancher de variance, pilote a la fois les poids de ce Q et l'echelle de son nul.
3. **H5 ne discrimine pas** : son coefficient est a deux dix-millemes de son seuil.
4. **Aucune comparaison a la conservation evolutive** a cette echelle : le cout en appels
   Ensembl la met hors perimetre, et l'analyse 05 ne porte que sur 13 genes. L'analyse 07
   s'y attaque par une autre voie.
5. **Aucune correction pour multiplicite**, puisqu'elle n'etait pas pre-enregistree.
6. **Le biais de verification de ClinVar demeure** : les genes sequences en routine portent
   plus de benins que ceux sequences sur suspicion. Un perimetre plus large change l'ampleur
   du biais, pas sa nature.
7. **Le perimetre retenu est plus riche en pathogenes que ClinVar**, consequence declaree de
   l'exclusion d'isoforme : les variants ecartes pour discordance sont enrichis en benins.
8. **Aucune conclusion clinique.** C'est un banc d'essai de modeles.

## 10. Reproduction

Les chiffres de ce rapport sortent tous de `results/*.json`, ecrits par les scripts
ci-dessous, et sont controles par `05_verifie_rapport06.py`. Depuis le 2026-12-23 ce
controle exige la **provenance** et non plus la simple appartenance : chaque nombre publie
est rattache, par `04_tables06.py`, a la cle de `results/*.json` dont il est la mise en
forme, et le verificateur reparcourt cette cle, relit la valeur et refait la mise en forme
au lieu de croire le manifeste. **Il verifie donc qu'un nombre vient de cette cle-la,
jamais qu'elle designe la bonne grandeur pour la phrase qui l'entoure** ; son controle
negatif mesure la part des coquilles d'un chiffre qu'il rejette.

```powershell
python -I scripts/00_diagnostic_isoforme.py   # discordance d'isoforme a l'echelle de ClinVar
python -I scripts/01_dataset06.py             # perimetre, exclusions
python -I scripts/02_score06.py               # scoring masque, points de reprise par lot
python -I scripts/03_evaluate06.py            # H1 a H5, bootstrap groupe par gene
python -I scripts/04_tables06.py              # tableaux de ce rapport
python -I scripts/06_ic_h3.py                 # IC de H3 et difference entre tailles
python -I scripts/05_verifie_rapport06.py     # controle des chiffres
```
