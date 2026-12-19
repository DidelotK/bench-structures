# Analyse 02 — Les positions mixtes dans ClinVar : rarete observee contre rarete attendue

**Pre-enregistrement redige et commite le 2026-12-19, AVANT tout comptage.**
Aucun chiffre de cette analyse n'avait ete calcule au moment de l'ecriture.

Etude **distincte** de l'analyse 01, qui reste close telle quelle (6 genes, ESM-2).
Celle-ci n'utilise **aucun modele** et **aucun GPU** : c'est du comptage sur un fichier
tabulaire. C'est precisement ce qui fait sa valeur — le resultat ne peut pas etre
l'artefact d'un predicteur.

---

## 1. D'ou vient la question

L'analyse 01 a trouve que, sur son panel de 14 genes du cancer filtre a >= 2 etoiles,
**12 positions proteiques sur 1 425 (0,8 %)** portent a la fois un variant faux-sens
pathogene et un variant faux-sens benin. Ces positions « mixtes » sont les seules ou l'on
puisse poser la question clinique reelle — *ce changement-ci est-il delétère ?* — par
opposition a *cette position est-elle importante ?*, puisque ce sont les seules ou
l'information de position est neutralisee.

**Mais 0,8 % tout seul ne veut rien dire.** Une fraction n'est interpretable que
comparee a ce qu'on attendrait par construction. Une proteine de 3 418 residus (BRCA2)
sur laquelle on a etiquete 315 variants produira peu de collisions, quelle que soit la
facon dont les etiquettes sont attribuees. Il faut donc un **attendu sous hypothese
nulle**, et c'est l'objet principal de cette analyse.

---

## 2. La question, en une phrase falsifiable

> La rarete des positions mixtes dans ClinVar s'explique-t-elle entierement par
> l'echantillonnage epars de proteines longues, ou subsiste-t-il une **sous-representation
> active** des positions portant les deux classes, une fois tenu compte de la profondeur
> d'annotation ?

---

## 3. Deux hypotheses nulles, parce qu'elles ne repondent pas a la meme question

Le brief demandait un nul. Il en faut **deux**, car « au hasard » admet deux lectures qui
mènent a des conclusions opposees, et les confondre serait l'erreur centrale de ce travail.

### Nul A — placement aleatoire sur la proteine

Pour chaque gene : `n_p` pathogenes et `n_b` benins sont places **uniformement au hasard
sur les L positions** de la proteine, independamment. L'attendu a une forme close :

```
E[positions mixtes] = L * [1 - (1 - 1/L)^n_p] * [1 - (1 - 1/L)^n_b]
```

Il sera **aussi calcule par simulation** (10 000 tirages, seed 0) pour verifier la formule :
une erreur d'algebre ici invaliderait tout le reste.

**Ce que A teste** : la rarete est-elle la consequence mecanique de proteines longues
faiblement echantillonnees ? A ne tient **pas** compte du fait que ClinVar n'etudie qu'une
petite partie des positions, et les etudie inegalement.

### Nul B — permutation des etiquettes, positions fixees

Pour chaque gene, on **garde exactement** l'ensemble des variants etiquetes, leurs
positions, et le nombre de variants par position ; on **permute uniquement les etiquettes**
pathogene/benin entre eux (en preservant `n_p` et `n_b`). 10 000 permutations, seed 0.

**Ce que B teste** : a profondeur et a repartition d'annotation **identiques**, les
etiquettes se regroupent-elles par position plus qu'au hasard ? B conditionne sur
l'ascertainment — quelles positions sont etudiees, et combien de fois — et ne laisse donc
subsister que l'association entre position et etiquette. **C'est le test de la contagion
d'etiquette.**

Le mecanisme candidat, s'il y a sous-representation sous B, est explicite : les criteres
ACMG eux-memes, en particulier **PM5** (« variant faux-sens nouveau a un residu ou un
autre faux-sens pathogene a deja ete observe »), poussent a classer pathogene une
substitution survenant a une position deja porteuse d'un variant pathogene. La regle de
classification creerait alors la structure que le benchmark croit mesurer.

---

## 4. Hypotheses pre-enregistrees et seuils, decides a l'aveugle

| # | Hypothese | Mesure | Seuil | Lecture si non atteint |
|---|---|---|---|---|
| **H1** | La rarete est **mecanique** | ratio observe / attendu sous **nul A**, global | **>= 0,90** | Si < 0,90, l'echantillonnage epars n'explique pas tout |
| **H2** | Il y a **sous-representation active** | ratio observe / attendu sous **nul B**, global | **<= 0,80** | Si > 0,80, pas de regroupement d'etiquettes decelable |
| **H3** | H2 est statistiquement etablie | p de permutation sous **nul B** (unilateral, observe < attendu) | **< 0,01** | Si >= 0,01, l'ecart n'est pas distinguable du hasard |
| **H4** | L'effet n'est pas qu'une affaire de **profondeur** | correlation de Spearman entre nombre de variants etiquetes par gene et fraction de positions mixtes | **> 0,50** | Si <= 0,50, la profondeur n'explique pas la variation entre genes |
| **H5** | Le resultat **depend du niveau de preuve** | fraction de positions mixtes a 1 etoile divisee par celle a >= 3 etoiles | **> 2,0** ou **< 0,5** | Si entre 0,5 et 2,0, le filtre de preuve ne change pas le constat |

**H1 et H2 ne sont pas complementaires** et peuvent tres bien etre vraies ou fausses
ensemble : elles portent sur des nuls differents. C'est voulu.

**Les deux issues sont publiables, et racontent des histoires differentes.**
- Si **H1 atteint et H2 rejetee** : la rarete est mecanique. La conclusion devient
  « ClinVar est trop epars pour tester l'effet de substitution » — vrai et utile, mais
  nettement moins frappant. **La formulation de l'analyse 01 devra etre revue en
  consequence**, et ce rapport le dira explicitement.
- Si **H2 et H3 atteintes** : il y a sous-representation active, et la contagion
  d'etiquette (PM5) devient l'hypothese a discuter. C'est le resultat fort.

Ce pre-enregistrement s'interdit de prejuger lequel surviendra.

---

## 5. Perimetre et criteres d'inclusion

**Source** : le meme `variant_summary.txt.gz` que l'analyse 01, deja present sur disque,
MD5 **`2695614285848a7e59f03cce90280fc3`**. Il n'est **pas** retelecharge : ClinVar est un
fichier vivant, et en reprendre une version plus recente romprait la comparabilite avec
l'analyse 01.

**Portee** : **ClinVar entier, tous genes**, et non plus un panel.

**Longueurs de proteines** : proteome humain UniProt *reviewed* (Swiss-Prot), telecharge
par script. Quand un symbole de gene correspond a plusieurs accessions revues, on retient
**la sequence la plus longue**, et le nombre de genes concernes est rapporte.

**Criteres d'inclusion, identiques a l'analyse 01** : SNV, GRCh38, faux-sens
`p.Xaa###Yaa` (non-sens et synonymes exclus), classification non ambigue (ni *conflicting*,
ni P et B melanges), residu sauvage concordant avec la sequence UniProt canonique,
deduplication en gardant le niveau de preuve le plus eleve.

**Niveaux de preuve** : le recensement est rapporte a **trois niveaux**, car la severite du
filtre change necessairement le resultat — c'est une information, pas un parametre a
choisir :

| Niveau | `ReviewStatus` inclus |
|---|---|
| **>= 1 etoile** | `criteria provided, single submitter` + tous les suivants |
| **>= 2 etoiles** | `criteria provided, multiple submitters, no conflicts` + tous les suivants |
| **>= 3 etoiles** | `reviewed by expert panel`, `practice guideline` |

Toujours exclus : `no assertion criteria provided`, `no assertion provided`,
`no classification provided`, `criteria provided, conflicting classifications`.

**Niveau primaire pour H1 a H4** : **>= 2 etoiles**, pour rester comparable a l'analyse 01.
H5 porte sur la comparaison entre niveaux.

**Normalisations rapportees** : fraction de positions mixtes par gene, rapportee a la
longueur de la proteine et au nombre de variants etiquetes. Un gene portant deux variants
etiquetes ne **peut pas** avoir de position mixte : la stratification par profondeur
d'annotation est donc obligatoire, pas optionnelle.

---

## 6. Limites declarees d'emblee

- **Une seule version de ClinVar.** Aucune tendance temporelle n'est mesurable, et aucune
  ne sera suggeree. Tester la contagion d'etiquette *dans le temps* (une position devient
  mixte, ou cesse de l'etre, a mesure que les soumissions arrivent) demanderait les
  archives datees de ClinVar et constituerait une autre etude.
- **Le nul B ne prouve pas un mecanisme.** Une sous-representation a positions fixees
  etablit une association entre position et etiquette ; elle ne demontre pas que PM5 en est
  la cause. D'autres explications restent ouvertes, au premier rang desquelles la biologie
  elle-meme : il est possible qu'a certaines positions, **toute** substitution soit
  reellement delétère. Ce rapport ne pourra pas trancher entre « artefact de curation » et
  « contrainte biologique reelle », et devra le dire.
- `variant_summary.txt.gz` ne contient pas le detail des criteres ACMG invoques : on ne
  peut donc pas verifier directement si PM5 a ete utilise.
- Les symboles de genes ambigus ou absents de Swiss-Prot sont ecartes, pas resolus.

---

## 7. Garde-fous

- Aucun chiffre du rapport ecrit a la main : tout sort de `scripts/` et de `results/*.json`.
- Seeds fixes a 0, 10 000 tirages pour chaque nul.
- Aucun modele charge, aucun GPU utilise.
- Rien publie en ligne, aucun compte cree.
- Aucune conclusion clinique, et aucune interpretation d'un variant particulier.

---

## 8. Amendement du 2026-12-19 — nul C, declare APRES H1-H5, AVANT son calcul

Les verdicts H1 a H5 sont acquis au moment ou cette section est ecrite ; le resultat du
nul C, lui, n'est pas connu. Cette section est commitee avant de le calculer.

### Le defaut du nul B

Le nul B permute les etiquettes **sur l'ensemble du gene**. Or pathogenes et benins ne
sont pas repartis de la meme facon le long d'une proteine : les pathogenes se concentrent
dans les domaines fonctionnels, tandis qu'une grande partie des benins vient de la
frequence allelique en population (criteres ACMG BA1/BS1) et se repartit ailleurs.

**Consequence** : une segregation purement **regionale** des etiquettes — pathogenes dans
le domaine de liaison, benins au dehors — produit a elle seule un deficit de positions
mixtes sous le nul B, **sans aucune contagion au residu pres**. Le nul B ne distingue donc
pas « les etiquettes se regroupent au residu » de « les etiquettes se regroupent au
domaine ». Conclure a la contagion PM5 sur le seul nul B serait une surinterpretation.

### Nul C — permutation locale

Meme permutation que B, mais **confinee a des fenetres de W residus** non chevauchantes
(`bin = (position - 1) // W`), gene par gene. Une position porteuse de plusieurs variants
tombe toujours entierement dans une seule fenetre : les positions testees sont donc
exactement les memes qu'en B. Le nul C conditionne sur la composition **locale** en
etiquettes, a l'echelle W.

W parcourt **5, 10, 25, 50, 100, 200, 500**, et le gene entier (= nul B) ferme la courbe.
10 000 permutations, seed 0, a chaque W.

**Piege a declarer d'emblee** : quand W diminue, le nul se rapproche mecaniquement de
l'observe, et le rapport observe/attendu tend vers 1 **par construction**, non par
evidence. Le resultat n'est donc pas un chiffre mais **la forme de la courbe** : l'echelle
spatiale a laquelle le deficit cesse d'etre surprenant.

### Lecture decidee a l'aveugle

| Issue | Lecture |
|---|---|
| rapport encore **<= 0,50 a W = 25** | le deficit est **local au residu** ; contagion d'etiquette et contrainte biologique restent toutes deux candidates |
| rapport **> 0,80 des W = 200** | une grande part du deficit est de la **segregation regionale** ; l'affirmation au niveau du residu n'est pas etablie par ces donnees, et le rapport le dira |
| entre les deux | le deficit a une composante regionale et une composante locale, aucune n'etant negligeable ; c'est l'issue la plus probable et la moins commode |

Aucune de ces issues n'invalide H2 et H3 : elles disent a quelle **echelle** le
regroupement opere, ce que B seul ne pouvait pas dire.

---

## Defaut de specification releve apres publication (H4)

Declare le 19 decembre 2026, apres une relecture adverse externe. **Aucun seuil n'est
deplace** : ce qui suit est un constat, pas un amendement.

H4 est **mal specifiee**. Son intitule — « l'effet n'est pas qu'une affaire de profondeur »
— et son seuil — Spearman **> 0,50** — pointent en sens inverse : un Spearman eleve
signifierait que la profondeur explique **bien** la variation de la fraction mixte entre
genes, soit le contraire de l'intitule. La note de lecture (« si <= 0,50, la profondeur
n'explique pas la variation entre genes ») suit le seuil et non l'etiquette. Resultat :
les deux issues possibles permettaient d'affirmer le contenu de l'intitule, ce qui rend
l'hypothese **non falsifiable telle qu'ecrite**.

Une specification correcte aurait porte sur la part de variance de la fraction mixte
expliquee par la profondeur, avec un seuil **bas** pour soutenir l'intitule — par exemple
un R² partiel sous un plafond fixe a l'avance, ou le ratio de nul B apres appariement sur
la profondeur. Le nul C de l'analyse 03, qui apparie sur la profondeur, fait d'ailleurs ce
travail correctement.

H1, H2, H3 et H5 ne sont pas touchees : leurs seuils et leurs intitules sont coherents.
