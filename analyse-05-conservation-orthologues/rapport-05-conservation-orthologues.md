# Analyse 05 — ESM-2 apporte-t-il quelque chose au-dela de la conservation evolutive ?

**Reponse courte : sur ce jeu, on ne peut pas le dire.** La conservation classique par
alignement d'orthologues atteint 0,8972 d'AUROC la ou ESM-2 atteint
0,9085. L'ecart, 0,0113, est plus petit que la marge d'equivalence
pre-enregistree, **mais son intervalle de confiance la deborde des deux cotes** : ces
donnees ne permettent ni de conclure a l'equivalence, ni a un avantage d'ESM-2. Le verdict
est **indetermine**, et c'etait l'une des quatre issues prevues.

Un resultat en revanche tranche, et il corrobore le rapport 01 : **la substitution n'apporte
rien, mesuree cette fois sur un comparateur non emboite**.

Pre-enregistrement : [`QUESTION-05.md`](QUESTION-05.md), commite avant le premier calcul de
cette analyse (`7cfc166`), avec le script et le fichier de la marge d'equivalence, qui ne
depend d'aucune donnee d'ici. **Deux reserves sur cette antecedence, verifiees dans
l'historique le 2026-12-22** : le commit ne portait pas que le pre-enregistrement, contrairement
a ce qui etait ecrit ici (« commite seul ») ; et la « Correction du point 3 », celle qui
reintegre CDH1 et porte le perimetre de 12 a 13 genes, n'a ete ajoutee que dix minutes plus
tard, dans `522ce3c` — le commit unique qui apporte aussi les six scripts, les cinq fichiers
de resultats et ce rapport. La regle d'exclusion n'a donc, dans git, aucune anteriorite sur
les resultats. L'incident CDH1 est raconte en section 6 et n'a jamais ete dissimule.

---

## 1. Le comparateur qui manquait

La these centrale du [rapport 01](../rapport-01-benchmark.md) est que la position domine la
substitution. Son probleme : elle reposait sur une **ablation emboitee** — le log-odds
compare a une entropie tiree de la meme distribution masquee. La section 8bis a montre que
cet ecart n'est meme plus distinguable de zero sous le bootstrap groupe par gene.

Et une explication alternative restait entierement non testee : **ESM-2 est peut-etre un
detecteur de conservation couteux.** La conservation evolutive se mesure par alignement
d'orthologues, sans reseau de neurones, et on sait le faire depuis trente ans. Tant que ce
comparateur manquait, le rapport 01 ne distinguait pas les deux.

**Tout ce qui est appele « conservation » ici est exterieur a ESM-2** : construit depuis les
orthologues d'Ensembl Compara et leurs alignements, jamais derive d'une distribution du
modele. C'est la contrainte qui donne sa valeur a l'analyse.

### Tableau 1 — provenance de l'ensemble d'orthologues

| | |
|---|---|
| Source | Ensembl Compara, release **116** (REST 116) |
| Genes interroges | 14 |
| Orthologues, mediane par gene interroge | 210 |
| Especes, mediane par gene interroge | 188 |
| Selection d'especes | **aucune** : tous les orthologues rendus sont retenus |
| Genes retenus apres la regle de concordance | **13** sur 14 |
| Genes exclus | **KRAS** (sequence Ensembl != UniProt (188 vs 189 aa)) |
| Variants scores (profondeur de colonne >= 20) | **1 967** (1 196 pathogenes, 771 benins) |

Un seul gene est exclu, **KRAS**, parce que la proteine d'Ensembl et celle scoree par ESM-2
different d'un residu : les colonnes de l'alignement ne correspondraient pas aux positions
de ClinVar. C'est exactement la panne silencieuse qu'il fallait attraper, et la regle de
concordance a ete ecrite pour cela avant de constituer l'ensemble. Sur les 13 genes
retenus, **aucun residu sauvage ne contredit la sequence de reference** — la correspondance
entre positions ClinVar et colonnes est verifiee, pas supposee.

*(Deux precisions ajoutees le 2026-12-22. D'abord, ce compte de zero est calcule par
`scripts/02_conservation.py` mais seulement **imprime sur la sortie standard** : il n'est
ecrit dans aucun fichier de `results/`, contrairement a ce que la section 7 affirme de tout
chiffre de ce rapport, et il n'est donc pas re-derivable sans relancer le script. Ensuite,
le controle compare le residu sauvage de ClinVar a la **sequence UniProt**, non aux colonnes
de l'alignement ; or la regle d'inclusion impose deja l'egalite stricte entre proteine
Ensembl et sequence UniProt pour les 13 genes retenus. Une bonne part de ce zero est donc
**garantie par la regle d'inclusion elle-meme** — la meme tautologie que le rapport 06
declare explicitement pour son propre compteur, et qui ne l'etait pas ici.)*

## 2. Trois scores, dont un conscient de la substitution

Le pre-enregistrement fixait trois scores externes : la **divergence de Jensen-Shannon** de
la colonne contre le fond BLOSUM62 (comparateur positionnel principal), l'**entropie de
colonne** (analogue externe direct de l'entropie de position d'ESM-2), et la **frequence du
residu mutant dans la colonne** — le seul des trois qui sache *quelle* substitution est en
jeu, et donc l'analogue externe du log-odds complet.

### Tableau 2 — AUROC poolee de chaque predicteur

| Predicteur | Exterieur a ESM-2 ? | AUROC poolee |
|---|---|---:|
| ESM-2 650M, log-odds masque | non | 0,9085 |
| entropie de colonne (orthologues) | **oui** | 0,9000 |
| conservation JSD (orthologues) | **oui** | 0,8972 |
| ESM-2, entropie de position (ablation emboitee) | non | 0,8881 |
| frequence du mutant dans la colonne (orthologues) | **oui** | 0,8149 |
| null d'identite de gene | — | 0,7939 |

Le classement se lit mal au premier regard, alors voici ce qu'il dit : **l'entropie de
colonne (0,9000) fait mieux que l'entropie de position d'ESM-2
(0,8881)** — mais **sur l'estimation ponctuelle seulement**. C'est la comparaison H2, dont
l'IC [-0,0697 ; 0,0290] chevauche la marge des deux cotes et que la section 3 rend
« indetermine ». On ne peut donc pas conclure que la contrainte positionnelle d'un
alignement d'orthologues soit meilleure, ni equivalente, ni moins bonne que celle du
reseau : ces donnees ne le disent pas. Ce qu'on peut dire, c'est qu'un relecteur ne peut
plus **supposer** que le reseau domine l'alignement.

*(Correction du 2026-12-22 : cette phrase concluait « est au moins aussi bonne que celle du
reseau », c'est-a-dire un verdict d'ordre rendu sur une estimation ponctuelle — exactement
ce que la section 3 de ce rapport s'interdit onze lignes plus bas pour H1, « on ne rend pas
un verdict sur une estimation ponctuelle quand l'intervalle chevauche le seuil ».)*

## 3. Les tests d'equivalence

### Tableau 3 — tests d'equivalence, profondeur de colonne >= 20

| # | Comparaison | Delta | IC 95 % groupe par gene | Marge | Verdict |
|---|---|---:|---:|---:|---|
| **H1** | ESM-2 log-odds contre conservation positionnelle (JSD) | 0,0113 | [-0,0369 ; 0,0588] | ±0,0180 | **indetermine** |
| **H2** | entropie de position ESM-2 contre entropie de colonne | -0,0119 | [-0,0697 ; 0,0290] | ±0,0180 | **indetermine** |
| **H3** | substitution contre position, sur comparateur NON emboite | -0,0823 | [-0,1065 ; -0,0510] | ±0,0180 | **le second apporte** |
| **H4a** | ESM-2 contre null d'identite de gene | 0,1145 | [0,0302 ; 0,2253] | ±0,0180 | **le premier apporte** |
| **H4b** | conservation contre null d'identite de gene | 0,1033 | [0,0143 ; 0,2132] | ±0,0180 | **indetermine** |

Marge d'equivalence **0,0180**, derivee avant tout calcul de 0,05 de taux de faux positifs a 0,90 de sensibilite.

**H1, la question principale : indetermine.** L'ecart de 0,0113 en faveur d'ESM-2
est plus petit que la marge, mais l'intervalle
[-0,0369 ; 0,0588] deborde la marge **des
deux cotes**. Les donnees ne tranchent pas. C'est la lecon que la relecture adverse m'a
imposee sur H8 et H9 de l'analyse 03, appliquee d'emblee ici : **on ne rend pas un verdict
sur une estimation ponctuelle quand l'intervalle chevauche le seuil**, meme quand le recit
y gagnerait.

**H2 : indetermine aussi**, et dans l'autre sens — le point est en faveur de l'alignement.

**H3 tranche, et c'est le resultat de ce rapport.** Le score conscient de la substitution
est **plus mauvais** que le score positionnel, de -0,0823, avec un intervalle
[-0,1065 ; -0,0510] entierement sous la
marge. Savoir *quel* acide amine remplace lequel n'aide pas : seule compte la position.
**C'est le test que H5 du rapport 01 aurait du etre** — meme question, mais sur un
comparateur independant au lieu d'une ablation emboitee. La these du rapport 01 est donc
corroboree par une route qui ne partage rien avec elle.

**H4 : asymetrique, et il faut le dire.** ESM-2 bat le null d'identite de gene
(0,1145, IC entierement au-dessus de la marge). La conservation le bat aussi en
estimation ponctuelle (0,1033), **mais sa borne basse
(0,0143) passe sous la marge** : ce resultat-la est non concluant.
Avec 13 genes, l'identite de gene reste un adversaire serieux pour les deux familles.

### Tableau 4 — sensibilite au seuil de profondeur de colonne

| Profondeur minimale | Variants | # | Delta | IC 95 % groupe par gene | Verdict |
|---:|---:|---|---:|---:|---|
| 10 | 1 967 | **H1** | 0,0113 | [-0,0369 ; 0,0588] | **indetermine** |
|  |  | **H2** | -0,0119 | [-0,0697 ; 0,0290] | **indetermine** |
|  |  | **H3** | -0,0823 | [-0,1065 ; -0,0510] | **le second apporte** |
|  |  | **H4a** | 0,1145 | [0,0302 ; 0,2253] | **le premier apporte** |
|  |  | **H4b** | 0,1033 | [0,0143 ; 0,2132] | **indetermine** |
| 20 | 1 967 | **H1** | 0,0113 | [-0,0369 ; 0,0588] | **indetermine** |
|  |  | **H2** | -0,0119 | [-0,0697 ; 0,0290] | **indetermine** |
|  |  | **H3** | -0,0823 | [-0,1065 ; -0,0510] | **le second apporte** |
|  |  | **H4a** | 0,1145 | [0,0302 ; 0,2253] | **le premier apporte** |
|  |  | **H4b** | 0,1033 | [0,0143 ; 0,2132] | **indetermine** |
| 40 | 1 963 | **H1** | 0,0106 | [-0,0371 ; 0,0578] | **indetermine** |
|  |  | **H2** | -0,0118 | [-0,0697 ; 0,0293] | **indetermine** |
|  |  | **H3** | -0,0809 | [-0,1051 ; -0,0478] | **le second apporte** |
|  |  | **H4a** | 0,1124 | [0,0268 ; 0,2241] | **le premier apporte** |
|  |  | **H4b** | 0,1018 | [0,0101 ; 0,2128] | **indetermine** |

*(Correction du 2026-12-22 : ce tableau ne donnait que H1 aux trois profondeurs, alors que
`QUESTION-05.md` engage que « tout est recalcule a 10 et a 40, et les trois valeurs sont
rapportees ». Les quatre autres comparaisons existaient dans `results/comparaison05.json` et
n'etaient pas publiees. **Aucun verdict ne change** aux trois profondeurs : le sous-ensemble
montre n'arrangeait rien, mais la regle ecrite demandait l'inverse. A noter aussi, lisible
maintenant : les profondeurs 10 et 20 donnent exactement les memes chiffres, le jeu ne
contenant aucune colonne dont la profondeur tombe entre les deux.)*

Le verdict de H1 ne depend pas du seuil de profondeur de colonne : il est indetermine aux
trois valeurs pre-enregistrees.

## 4. Quelle part du signal d'ESM-2 est de la conservation ?

### Tableau 5 — H5, redondance entre le signal positionnel d'ESM-2 et la conservation

| | |
|---|---|
| Spearman poolee | **0,7539** |
| IC 95 % groupe par gene | [0,5997 ; 0,8135] |
| Seuils pre-enregistres | >= 0,70 redondance large ; <= 0,40 mesures differentes |
| Etendue entre genes | 0,7865 |
| Etendue mediane sous homogeneite | 0,3114 |
| p de l'etendue | **0,0015** |

Le Spearman poole vaut **0,7539**, au-dessus du seuil de redondance large.
**Mais son intervalle [0,5997 ; 0,8135]
couvre a la fois « redondance large » et « partielle »** : la meme discipline que pour H1
s'applique, et je ne rends pas de verdict. Ce qu'on peut dire : les deux mesures sont
fortement liees, sans que l'amplitude soit determinee.

La version par gene, elle, est nette : l'etendue 0,7865 contre une mediane de
0,3114 sous homogeneite, p = 0,0015. **La
redondance varie fortement d'un gene a l'autre.** Le seuil est ici accompagne de son nul,
comme le pre-enregistrement l'exigeait — c'est la lecon de H2 du rapport 01, dont le seuil
de 0,15 sur une etendue n'etait calibre par rien.

### Tableau 6 — AUROC intra-gene sur les genes evaluables

| Predicteur | Mediane intra-gene | Etendue |
|---|---:|---:|
| ESM-2 650M, log-odds masque | 0,9059 | 0,0895 |
| entropie de colonne (orthologues) | 0,8966 | 0,1199 |
| conservation JSD (orthologues) | 0,8883 | 0,1888 |
| ESM-2, entropie de position (ablation emboitee) | 0,8698 | 0,1429 |
| frequence du mutant dans la colonne (orthologues) | 0,8437 | 0,1641 |

Sur les 6 genes evaluables : ATM, BRCA1, BRCA2, MLH1, MSH2, TP53.

## 5. Ce que cette analyse etablit

1. **Le comparateur manquant est en place**, et il est exterieur au modele. La question
   « ESM-2 est-il un detecteur de conservation couteux ? » est desormais testable sur ce
   depot, et elle le restera pour tout travail ulterieur.
2. **La conservation classique est dans le meme domaine de performance qu'ESM-2** sur ce
   jeu : 0,8972 et 0,9000 contre 0,9085. Quelle
   que soit l'issue finale, un relecteur ne peut plus supposer que le reseau domine un
   alignement.
3. **La substitution n'apporte rien, et cette fois sur un comparateur non emboite** (H3).
   C'est, avec H4a, l'un des **deux** tests sur cinq a trancher, et le seul des deux qui
   compare deux predicteurs reels — H4a oppose ESM-2 a un null d'identite de gene, ce qui
   est un controle et non une comparaison de methodes. Il va dans le sens du rapport 01.
   *(Correction du 2026-12-22 : cette phrase disait « le seul des cinq tests a trancher »,
   ce que le tableau 3 dement — H4a y porte le verdict « le premier apporte », son IC etant
   entierement au-dessus de la marge.)*
4. **Ni l'equivalence ni l'avantage ne sont etablis** sur la question principale. Avec 13
   genes et un bootstrap honnetement groupe, ces donnees n'ont pas la resolution. Le dire
   est le resultat.

## 6. Ce qu'elle n'etablit pas, et ses limites

- **Elle ne repare rien du rapport 01.** Elle ajoute un comparateur. Les seuils non
  calibres et le bootstrap par etiquette ont ete corriges par la section 8bis, pas ici.
- **Le perimetre reste celui du rapport 01** : 13 genes, dont 6 evaluables en intra-gene,
  tous a perte de fonction ou presque. L'elargissement est l'objet de l'analyse suivante,
  et il ne faut pas confondre les deux.
- **Un alignement n'est pas une verite.** Tout depend du pipeline Compara, de son arbre et
  de son echantillonnage d'especes. Un desaccord entre ESM-2 et la conservation peut venir
  de l'alignement autant que du modele, et rien ici ne permet d'attribuer.
- **Un releve unique de l'API ne suffit pas.** Une sonde preliminaire a lu pour CDH1 une
  proteine de 493 aa la ou le telechargement consigne et trois appels de controle en
  donnent une de 882, concordante. L'incident est declare dans `QUESTION-05.md` ; il
  justifie a lui seul le cache sur disque et la provenance horodatee.
- **Aucune conclusion clinique.** C'est un banc d'essai de modeles, pas un outil de
  diagnostic, et aucun variant particulier n'est interprete ici.

## 7. Reproduction

```bash
export BENCH_DATA_DIR=/chemin/vers/data
python -I scripts/00_marge.py          # marge d'equivalence, avant tout calcul
python -I scripts/01_orthologues.py    # Ensembl Compara, cache par gene
python -I scripts/02_conservation.py   # les trois scores externes
python -I scripts/03_compare.py        # tests d'equivalence
python -I scripts/04_redondance.py     # H5 et intra-gene
python -I scripts/05_tables05.py       # tableaux du rapport
python -I scripts/06_verifie_rapport05.py
```

| Fichier | Contenu |
|---|---|
| `results/marge_equivalence.json` | La marge et sa derivation |
| `results/provenance05.json` | Release d'Ensembl, horodatage et volume par gene |
| `results/construction_conservation.json` | Genes retenus, exclus, effectifs |
| `results/comparaison05.json` | H1 a H4 aux trois profondeurs |
| `results/redondance05.json` | H5, nul d'etendue, intra-gene |
