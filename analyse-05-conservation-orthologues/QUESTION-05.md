# Analyse 05 — ESM-2 apporte-t-il quelque chose au-dela de la conservation evolutive ?

**Pre-enregistrement. Ecrit et commite avant la premiere ligne de calcul de conservation.**
Les seuils ci-dessous sont fixes ici et ne seront pas deplaces.

---

## 1. Pourquoi cette analyse

La these centrale du [rapport 01](../rapport-01-benchmark.md) est que **la position domine
la substitution** : une ablation qui ignore quel acide amine remplace lequel, et ne retient
que « cette position est-elle contrainte ? », atteint 0,890 d'AUROC la ou le log-odds
complet atteint 0,910.

Cette these a un trou, et c'est le comparateur manquant le plus important du travail.
**L'explication alternative evidente est la conservation evolutive classique** — mesuree
par alignement d'orthologues, sans aucun reseau de neurones, et calculable depuis trente
ans. Tant que ce comparateur manque, le resultat ne distingue pas « ESM-2 capture la
contrainte positionnelle » de « **ESM-2 est un detecteur de conservation couteux** ».

Le rapport 01 a d'ailleurs commis exactement l'erreur qu'il faut eviter ici : son ablation
H5 comparait le log-odds a une entropie tiree de **la meme distribution masquee**. C'etait
une ablation emboitee, pas une reference independante. La section 8bis a montre que son
ecart n'est meme plus distinguable de zero sous le bootstrap correct.

**Contrainte absolue de cette analyse, et c'est elle qui lui donne sa valeur : le score de
conservation est entierement exterieur au modele.** Il est construit depuis des orthologues
et un alignement, et n'est a aucun moment derive d'une distribution d'ESM-2.

## 2. Ce que j'ai sonde AVANT d'ecrire ce pre-enregistrement, et que je declare

Trois sondes de faisabilite ont tourne avant la redaction. Elles ne mesurent aucune
hypothese, mais elles m'ont appris des faits, et les cacher serait malhonnete :

1. **Forme et debit de l'API Ensembl Compara** : `/homology/symbol/human/{gene}` rend, par
   gene, 199 a 255 orthologues couvrant ~185 especes, chacun avec son `align_seq` aligne
   sur la proteine humaine. Environ 3 s par gene.
2. **Debit du scoring masque** mesure sur 400 positions tirees du perimetre ClinVar
   complet : 58,0 positions/s sur le 650M, 1,6 Gio de VRAM.
3. **Concordance de sequence** entre la proteine Ensembl et la sequence UniProt scoree par
   ESM-2, sur les 14 genes du panel : **12 des 14 concordent exactement**. CDH1 (882 aa
   contre 493) et KRAS (189 contre 188) different d'isoforme. **Les 6 genes evaluables
   — ATM, BRCA1, BRCA2, MLH1, MSH2, TP53 — concordent tous les six.**

Le point 3 est un fait de disponibilite des donnees, du meme ordre que les effectifs par
gene lus avant le resserrement de perimetre de l'analyse 01. Je le declare ici plutot que
de laisser croire que la regle d'exclusion du paragraphe 3 a ete ecrite a l'aveugle.

> **Correction du point 3, meme jour, apres le telechargement.** La sonde se trompait sur
> **CDH1**. Le telechargement consigne (`results/provenance05.json`) et **trois appels
> supplementaires** donnent tous la meme proteine source `ENSP00000261769`, longue de
> 882 aa, **strictement egale a la sequence UniProt**. CDH1 **concorde** et n'est pas
> exclu. La sonde avait lu 493 aa : une reponse transitoire ou mal formee, non
> reproductible. **Seul KRAS est exclu** (188 aa contre 189). Cette correction ne deplace
> aucun seuil et ne change aucune hypothese ; elle ajoute un gene au perimetre au lieu
> d'en retirer un, et c'est precisement pour cela qu'il faut l'ecrire plutot que de
> laisser le chiffre faux dans le pre-enregistrement.
>
> Ce que cet episode etablit au passage : **un relevé unique de l'API ne suffit pas**. Le
> cache sur disque et la provenance horodatee du paragraphe 8 ne sont pas une commodite de
> reprise, ils sont la seule trace verifiable de ce qui a ete reellement telecharge.

## 3. L'ensemble d'orthologues — regle ecrite avant de le constituer

- **Source** : Ensembl Compara, point d'entree
  `/homology/symbol/human/{gene}?type=orthologues&sequence=protein&format=full`. **Une
  seule version d'Ensembl**, relevee et consignee dans `results/provenance05.json` avec
  l'horodatage de chaque requete, comme pour le MD5 de ClinVar.
- **Aucune selection d'especes.** Tous les orthologues rendus sont retenus. Choisir les
  especes apres coup serait un degre de liberte de trop.
- **Exigence de concordance** : la proteine humaine de l'alignement (`align_seq` prive de
  ses gaps) doit etre **strictement egale** a la sequence UniProt utilisee pour le scoring
  ESM-2. Sinon les colonnes de l'alignement ne correspondent pas aux positions des variants
  ClinVar et la comparaison serait silencieusement fausse. **Les genes qui echouent sont
  exclus et listes nommement dans le rapport.**
- **Profondeur minimale** : un gene est score s'il a **>= 50 orthologues** ; une colonne
  rend un score si elle compte **>= 20 residus non-gap**. En dessous de 20, l'estimation de
  frequence d'une colonne est dominee par le bruit d'echantillonnage. Les positions
  exclues par cette regle sont comptees et rapportees. **Sensibilite pre-enregistree** :
  tout est recalcule a 10 et a 40, et les trois valeurs sont rapportees.

## 4. Les trois scores de conservation, tous exterieurs a ESM-2

| Score | Definition | Role |
|---|---|---|
| `cons_jsd` | Divergence de Jensen-Shannon entre la distribution d'acides amines de la colonne et la distribution de fond de BLOSUM62 (Capra & Singh 2007) | **Comparateur principal** : positionnel, publie comme le plus performant |
| `cons_entropie` | Entropie de Shannon de la colonne | Analogue externe **direct** de l'entropie de position d'ESM-2 |
| `cons_freq_mutant` | Frequence du residu **mutant** dans la colonne | Comparateur **conscient de la substitution** : l'analogue externe du log-odds complet |

Orientation : les trois sont signes de sorte qu'une valeur haute predise « pathogene ».
Les gaps sont traites comme des donnees manquantes, jamais comme un 21e caractere.

## 5. Hypotheses, seuils et marge

**La question est de type equivalence.** « ESM-2 n'apporte rien au-dela de la conservation »
ne se demontre pas par une difference non significative : il faut une marge, fixee avant le
calcul et justifiee par une consequence.

**Marge d'equivalence : 0,0180 d'AUROC**, derivee par
[`scripts/00_marge.py`](scripts/00_marge.py) (sortie dans
`results/marge_equivalence.json`), **sans aucune donnee de cette analyse**. La consequence
retenue est le **nombre de benins qu'un curateur doit relire pour capturer 90 % des
pathogenes** : c'est ce que ces scores servent a reduire. Un changement de **5 points de
taux de faux positifs** a cette sensibilite est juge perceptible ; sous une ROC binormale a
variances egales ancree sur l'AUROC 0,890 **deja publiee** au rapport 01, cela correspond a
0,0180 d'AUROC. Le modele binormal ne sert qu'a cette conversion et n'est ajuste sur rien.

Toutes les comparaisons sont **appariees** et leurs IC viennent d'un **bootstrap groupe par
gene**, 10 000 tirages, seed 0 — la lecon de la section 8bis du rapport 01, appliquee
d'emblee cette fois et non apres coup.

| # | Hypothese | Comparaison | Lecture |
|---|---|---|---|
| **H1** | **Principale.** ESM-2 n'apporte rien au-dela de la conservation positionnelle | AUROC(log-odds ESM-2) − AUROC(`cons_jsd`) | IC entier dans [−0,0180 ; +0,0180] → **equivalence**. IC entier au-dessus de +0,0180 → **ESM-2 apporte**. IC entier sous −0,0180 → **la conservation bat ESM-2**. Sinon → **indetermine, et je le dis** |
| **H2** | La notion de contrainte positionnelle d'ESM-2 ne bat pas celle d'un alignement | AUROC(entropie de position ESM-2) − AUROC(`cons_entropie`) | meme grille de lecture, meme marge |
| **H3** | La substitution n'apporte rien, teste sur un comparateur **non emboite** | AUROC(`cons_freq_mutant`) − AUROC(`cons_jsd`) | meme grille. C'est le test que H5 du rapport 01 aurait du etre : si le terme de substitution n'apporte rien **ici non plus**, la these du rapport 01 est corroboree par une route independante |
| **H4** | Les deux familles battent le null d'identite de gene | AUROC − AUROC(null d'identite) pour ESM-2 et pour `cons_jsd` | IC entier au-dessus de +0,0180 pour les deux, sinon le resultat correspondant est declare non concluant |
| **H5** | Le signal positionnel d'ESM-2 est largement redondant avec la conservation | Spearman entre entropie de position ESM-2 et `cons_entropie`, par gene puis poolee | **>= 0,70** → redondance large ; **<= 0,40** → les deux mesurent des choses differentes ; entre les deux → partielle. Seuils fixes ici, et un nul d'etendue accompagne la version par gene |

**Aucun seuil n'est pose sans son nul.** C'est la lecon de H2 du rapport 01, dont le seuil
de 0,15 sur une etendue n'etait pas calibre : trois des quatre predicteurs naifs le
franchissaient. Tout seuil portant sur une statistique sans loi connue est accompagne de sa
distribution nulle simulee.

## 6. Perimetre

- **Poolee** : tous les variants etiquetes du panel de l'analyse 01 dont le gene passe la
  regle de concordance du paragraphe 3.
- **Intra-gene** : les **6 genes evaluables** (>= 20 par classe), tous concordants.
- Les genes exclus et le nombre de variants perdus sont rapportes avant toute metrique.

## 7. Ce que cette analyse ne peut pas etablir

- Elle ne repare **rien** du rapport 01. Elle ajoute un comparateur ; elle ne recalibre pas
  les seuils de H2 ni ne corrige le bootstrap — c'est la section 8bis qui l'a fait.
- Elle ne depasse pas les **6 genes evaluables** en intra-gene. L'elargissement du perimetre
  est l'objet de l'analyse 06, et les deux ne doivent pas etre confondues.
- Un alignement d'orthologues n'est pas une verite : il depend du pipeline Compara, de son
  arbre et de son echantillonnage d'especes. Un desaccord entre ESM-2 et la conservation
  peut venir de l'alignement autant que du modele.
- Aucune conclusion clinique. C'est un banc d'essai de modeles.

## 8. Garde-fous

Donnees publiques uniquement. Rien publie en ligne, aucun compte cree. Tout chiffre du
rapport sort d'un script rejouable du depot. Points de reprise par gene : chaque reponse
d'Ensembl est mise en cache sur disque et une reprise ne retelecharge pas ce qui est deja
la.
