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
