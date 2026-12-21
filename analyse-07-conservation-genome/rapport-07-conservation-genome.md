# Analyse 07 — la conservation evolutive contre ESM-2, sur tout le perimetre

**Reponse courte : ESM-2 devance la conservation evolutive d'un ecart etabli non nul, mais
on ne peut pas etablir que cet ecart depasse ce que la marge juge negligeable.** C'est la
formulation exacte, et elle se lit dans un sens precis : l'intervalle de confiance de H1
exclut zero — l'avantage existe — tout en contenant la marge d'equivalence, donc le verdict
pre-enregistre reste « indetermine ». Dire que les deux predicteurs « ne se departagent
pas » serait convertir un non-etabli en zero, exactement ce que ce depot a deja du retirer
une fois.

Deux resultats se tranchent, eux :

- **la position l'emporte largement sur la substitution**, sur deux comparateurs
  exterieurs a ESM-2 ;
- **ESM-2 depasse le null d'identite de gene**, ce que la conservation ne fait pas de
  facon etablie — mais la difference entre ces deux constats est elle-meme testee plus
  bas, et c'est elle qui decide ce qu'on a le droit d'en dire.

Ce que cette analyse ajoute a l'[analyse 05](../analyse-05-conservation-orthologues/) :
celle-ci posait les memes cinq questions sur 13 genes et 1 967 variants, avec des
intervalles trop larges pour trancher. Ici le perimetre est de 58 160 variants sur
6 417 genes et les intervalles sont bien plus serres — assez pour qu'une equivalence
**aurait pu** etre declaree si l'ecart avait ete plus petit. Elle ne l'est pas parce que
l'ecart observe depasse la marge, pas par manque de resolution.

Pre-enregistrement : [`QUESTION-07.md`](QUESTION-07.md), commite avant le premier
telechargement, et son amendement du 20 decembre commite avant la premiere comparaison.

> **Un defaut corrige apres la premiere redaction de ce rapport.** Le reappariement des
> variants avec leurs scores ESM-2 se faisait par la clef `gene:pos`, qui n'est pas
> unique : 4 281 positions du perimetre portent plusieurs variants. Resultat, 5 741
> variants sur 58 160 recevaient le log-odds d'une substitution qui n'etait pas la leur.
> Tous les chiffres ci-dessous sont ceux du recalcul apres correction. Aucun verdict n'a
> change, mais le predicteur principal etait faux sur un dixieme des lignes, et l'erreur
> poussait H1 **vers** la conclusion annoncee.

---

## 1. Un changement de methode, declare comme tel

L'analyse 05 interrogeait l'API REST d'Ensembl gene par gene et alignait **par paires**,
chaque alignement ancre sur la proteine humaine. A 6 877 genes, cette voie couterait des
heures d'appels a une infrastructure publique de tiers. L'analyse 07 lit donc les **dumps
en masse** de la release 116 et prend les colonnes directement dans les **alignements
d'arbres entiers**.

Le pre-enregistrement dit sans detour que **ce n'est pas une acceleration de la methode
publiee, c'est une autre methode** : ni le meme placement de gaps, ni le meme contexte
d'alignement, et des arbres qui contiennent aussi des paralogues. Publier les deux sous le
meme nom aurait ete une faute.

Un detail de la section 2 du pre-enregistrement merite d'etre rappele, parce qu'il a decide
de 10 Gio de telechargement : le fichier d'homologies **humain seul** omet exactement une
espece, `mus_musculus`, rangee du cote souris par la regle de deduplication du depot. La
souris etant l'un des comparateurs les plus informatifs de la contrainte fonctionnelle
humaine, son omission systematique aurait biaise le score dans une direction imprevisible.
D'ou le fichier complet.

### Tableau 1 — provenance des dumps Compara, et leur validation

| Fichier | Taille annoncee | Taille obtenue | Somme de controle | Release |
|---|---:|---:|---|---:|
| `Compara.116.protein_default.homologies.tsv.gz` | 10,46 Gio | 10,46 Gio | **concorde** | 116 |
| `Compara.116.protein_default.aln.emf.gz` | 1,21 Gio | 1,21 Gio | **concorde** | 116 |

Les deux dumps sont telecharges vers un fichier temporaire, verifies sur la taille annoncee **et** sur la somme de controle publiee par Ensembl, puis renommes atomiquement. Un fichier sans sa marque de validation est retelecharge : un dump de plusieurs Gio interrompu ne doit jamais etre relu comme valide.

Le client s'annonce `bench-structures/1.0 (research benchmark; automated client)` — identifiant **generique**, sans nom ni adresse. La voie en masse n'emet aucune requete a l'API REST.

## 2. La voie en masse est comparee a la methode publiee avant d'etre utilisee

Le principe etait ecrit avant la mesure : la nouvelle voie ne remplace l'ancienne que si
elle **reproduit ses chiffres publies** sur le perimetre ou l'ancienne a ete validee. Le
critere, la marge et la regle de repli sont dans le pre-enregistrement ; aucun des trois
n'a ete touche depuis, et l'historique du depot le montre.

### Tableau 2 — la voie en masse contre la methode publiee, sur le panel

| Score | AUROC publiee (analyse 05) | AUROC en masse | Ecart absolu | Dans la marge ? |
|---|---:|---:|---:|---|
| conservation, entropie de colonne | 0,9000 | 0,9011 | 0,0011 | **oui** |
| conservation, divergence de Jensen-Shannon de la colonne | 0,8972 | 0,8979 | 0,0007 | **oui** |
| conservation, frequence du residu mutant | 0,8149 | 0,8165 | 0,0016 | **oui** |

Critere pre-enregistre : les trois ecarts absolus <= marge pre-enregistree, marge 0,0180. Recalcul sur **exactement** les 1 967 memes variants que l'analyse 05, aucun laisse de cote (1 967 recalcules), a la profondeur de colonne 10. Les 14 genes du panel ont tous un arbre proteique dans le dump (14 sur 14) ; le jeu de variants publie, lui, ne couvre pas KRAS, que l'analyse 05 avait exclu pour sequence discordante.

**La voie en masse est jugee equivalente a la methode publiee au perimetre du panel**, et l'extension l'utilise. Les trois ecarts sont d'un ordre de grandeur sous la marge.

Le repli etait le defaut ecrit d'avance, non parce que la voie REST serait meilleure — rien ne le dit — mais parce qu'on ne remplace pas un instrument valide par un instrument non valide au milieu d'une extension de perimetre.

**Trois limites de cette validation, qu'il faut lire avec elle.** **(1)** Le critere porte sur des estimations **ponctuelles** : aucun intervalle n'accompagne les trois ecarts. Un test d'equivalence en bonne et due forme exigerait que l'IC de l'ecart tienne dans la bande ; tel quel, le dispositif conclut des que le point y tombe, donc il peut declarer une equivalence alors que la vraie difference est a la marge. La comparaison etant parfaitement appariee, ce calcul aurait ete bon marche. **(2)** L'AUROC est un critere d'accord **faible** : deux instruments peuvent classer les variants differemment et rendre la meme AUROC. Aucune concordance de rangs variant par variant n'est calculee, alors que les scores publies de l'analyse 05 sont sur disque. Le pre-enregistrement annoncait que « les scores differeront d'un montant que je ne connais pas » : ce montant n'a jamais ete mesure, seulement son effet agrege. **(3)** Le domaine de validation ne couvre pas celui de l'extension, sur un axe quantifiable : voir le tableau suivant.

Le mot « validee » demande donc d'etre pris au sens etroit : **les trois AUROC agregees
coincident a environ un millieme pres sur treize genes profondement echantillonnes**. Ce
n'est pas rien, et c'etait la condition posee d'avance. Mais ce n'est pas « la voie en masse
reproduit la methode publiee » au sens fort : sans intervalle sur les ecarts, sans accord
mesure variant par variant, et sans un seul gene proche du plancher d'orthologues que
l'extension autorise.

## 3. Le perimetre reellement couvert

### Tableau 3 — ce que la conservation couvre, et ce qu'elle laisse dehors

| | |
|---|---:|
| Genes du perimetre de l'analyse 06 | 6 877 |
| Genes scores | **6 421** |
| Genes exclus | 456 |
| &nbsp;&nbsp;dont « sequence Ensembl != proteome » | 285 |
| &nbsp;&nbsp;dont « < 50 orthologues » | 169 |
| &nbsp;&nbsp;dont « aucun arbre proteique dans le dump » | 2 |
| Variants evalues a la profondeur 20 | **58 160** |
| Genes correspondants | 6 417 |
| Variants sur genes a deux classes (perimetre de H4a et H4b) | 38 762 |
| **Genes** a deux classes (grappes de H4a et H4b) | **1 738** |

**Le panel sur lequel la voie a ete validee n'echantillonne pas le domaine ou elle est appliquee.** Ses 14 genes ont entre 138 et 255 orthologues retenus. Le perimetre etendu descend jusqu'au plancher de 50 fixe par le script, et **1 057 genes (16,5 %) sont sous le minimum du panel** (mediane du perimetre : 202). La validation n'a donc teste l'instrument sur aucun gene proche de ce plancher. C'est un axe de generalisation distinct de celui que le pre-enregistrement declarait (« genes longs, bien annotes et tres etudies »), et il est mesurable, donc il est mesure ici.

Un gene sans arbre proteique, sans assez d'orthologues, ou dont la sequence Ensembl contredit le proteome est **exclu et compte, jamais impute**. L'exclusion pour sequence discordante est la meme regle qui avait attrape KRAS en analyse 05 : si la proteine d'Ensembl et celle scoree par ESM-2 different, les colonnes de l'alignement ne correspondent pas aux positions de ClinVar, et le score serait faux sans rien signaler.

Deux declarations a faire ici, et la seconde est une limite de ce rapport, pas des donnees.

**Les genes exclus ne le sont pas au hasard** : ceux dont la sequence Ensembl contredit le
proteome sont enrichis en genes a annotation instable, et le pre-enregistrement l'annonce.
Rien ne garantit qu'ESM-2 et la conservation s'y comportent comme sur les genes retenus.

**Le bilan ne s'arrete plus au niveau du gene.** Une version precedente de ce rapport
declarait, a cet endroit precis, qu'il ne bouclait qu'au gene et que le bilan par variant
« apparaitrait au prochain recalcul complet de la conservation ». Ce recalcul a eu lieu,
et il a montre que les compteurs ajoutes alors n'auraient pas suffi : les variants d'un
gene **score** qu'ecarte le seuil de profondeur de colonne n'etaient comptes nulle part,
et 97 variants manquaient a l'appel entre le perimetre et les sorties. Le bilan complet
est ci-dessous, et la verification de sa cloture est faite par le code, pas par la prose.

### Tableau 9 — le bilan d'exclusion au niveau du variant, et sa cloture

| Etape | Variants |
|---|---:|
| perimetre analyse 06 | 61 936 |
| &nbsp;&nbsp;sur genes exclus | −3 596 |
| &nbsp;&nbsp;position hors sequence reconstruite | 0 |
| &nbsp;&nbsp;colonne vide (profondeur nulle) | 0 |
| &nbsp;&nbsp;profondeur de colonne < 20 | −180 |
| **Variants evalues a la profondeur 20** | **58 160** |

**La somme des etapes redonne exactement le nombre de variants evalues**, et ce n'est pas la prose qui l'affirme : `03_conservation_genome.py` compare les deux et **s'arrete** si l'egalite est fausse, a chacun des trois seuils de profondeur. Un bilan qui ne boucle pas signalerait qu'un variant quitte le perimetre par un chemin que le script ne compte pas.

Au total, 6,10 % des variants du perimetre de l'analyse 06 ne sont pas evalues ici. L'essentiel part avec les genes exclus, et non avec le filtre de profondeur.

| Motif d'exclusion du gene | Genes | Variants emportes |
|---|---:|---:|
| « sequence Ensembl != proteome » | 285 | 2 681 |
| « < 50 orthologues » | 169 | 902 |
| « aucun arbre proteique dans le dump » | 2 | 13 |

Le compte par gene et le compte par variant ne se deduisent pas l'un de l'autre : un motif qui ne frappe que deux genes peut emporter beaucoup de variants, ou presque aucun. C'est pourquoi les deux sont rendus.

| Seuil de profondeur | Variants ecartes par le seuil | Bilan boucle ? |
|---:|---:|---|
| 10 | 97 | **oui** |
| 20 | 180 | **oui** |
| 40 | 401 | **oui** |

Les deux autres rejets du script — position hors de la sequence reconstruite, colonne vide — sont **nuls sur ces donnees**. Ils sont comptes quand meme : la regle « exclu et compte, jamais impute » doit etre tenue par le code, pas constatee apres coup, et un compteur a zero est une mesure, pas une absence.

Ce bilan dit **ou** partent les variants, pas si ceux qui partent ressemblent a ceux qui
restent. Les deux declarations ci-dessus tiennent entierement : un compte qui boucle ne
corrige pas un manquant non aleatoire, il le rend seulement visible.

## 4. Les six predicteurs

### Tableau 4 — AUROC poolee de chaque predicteur

| Predicteur | AUROC poolee |
|---|---:|
| ESM-2, log-odds masque | 0,9032 |
| ESM-2, entropie de position | 0,8686 |
| conservation, divergence de Jensen-Shannon de la colonne | 0,8783 |
| conservation, entropie de colonne | 0,8921 |
| conservation, frequence du residu mutant | 0,8180 |
| null d'identite de gene (laisser-un-dehors lisse) | 0,9171 |

Modele primaire **650M**, profondeur de colonne 20, 58 160 variants. Les trois scores de conservation sont **exterieurs a ESM-2** : construits depuis les arbres Compara, jamais derives d'une distribution du modele. C'est ce qui donne sa valeur a la comparaison.

Comme en analyse 06, l'AUROC poolee du null d'identite de gene est calculee ici sur le perimetre entier et **n'est pas l'adversaire de H4a** : celle-ci est rendue sur les seuls genes a deux classes.

## 5. Les cinq comparaisons

### Tableau 5 — les cinq comparaisons au perimetre etendu

| # | Comparaison | Ecart | IC 95 % groupe par gene | Verdict |
|---|---|---:|---:|---|
| **H1** | ESM-2 log-odds contre conservation positionnelle (JSD) | 0,0249 | [0,0144 ; 0,0355] | **indetermine** |
| **H2** | entropie de position ESM-2 contre entropie de colonne | -0,0235 | [-0,0358 ; -0,0114] | **indetermine** |
| **H3** | substitution contre position, comparateur NON emboite | -0,0603 | [-0,0663 ; -0,0544] | **le second apporte** |
| **H4a** | ESM-2 contre null d'identite de gene | 0,0383 | [0,0231 ; 0,0558] | **le premier apporte** |
| **H4b** | conservation contre null d'identite de gene | 0,0038 | [-0,0112 ; 0,0216] | **indetermine** |

Regle de decision pre-enregistree (amendement du 20 decembre) : **atteinte** si l'IC exclut entierement la bande [−marge ; +marge] par le haut, **rejetee** s'il l'exclut par le bas, **indeterminee** sinon. Marge 0,0180, 10 000 tirages, graine 0. La grappe est le **gene**, pas le variant.

Aucune hypothese nouvelle : ce sont les cinq comparaisons de l'analyse 05, transportees telles quelles au perimetre etendu.

### H1 — ESM-2 devance la conservation, sans qu'on puisse declarer l'avantage significatif au sens de la marge

L'intervalle de confiance, groupe par gene, **exclut zero** : l'avantage d'ESM-2 sur la
divergence de Jensen-Shannon de la colonne est etabli. Mais il **contient la marge**, et
l'estimation ponctuelle la depasse : la regle pre-enregistree ne permet donc de conclure ni
a un avantage superieur au seuil de negligeabilite, ni a une equivalence. Le verdict est
« indetermine », et le mot ne veut pas dire « egaux ».

La difference avec l'analyse 05 est dans la raison de l'indetermination. La, l'intervalle
etait large parce que treize genes ne suffisaient pas. Ici, la demi-largeur de l'intervalle
est inferieure a la marge : une equivalence aurait pu etre declaree si l'ecart avait ete
assez petit. **Ce qui empeche de conclure n'est plus la resolution, c'est que l'ecart
observe tombe juste au-dessus de la frontiere.**

La lecture honnete est donc : sur cette tache, un modele de langage proteique de
650 millions de parametres devance un comptage de colonnes d'alignement, d'un ecart reel
mais du meme ordre que ce que la marge, derivee d'une consequence pratique, juge
negligeable.

### H2 — l'entropie de position contre l'entropie de colonne

C'est la seule comparaison ou la taille du modele change un verdict, et la section 7 montre
que cette fois la difference entre tailles est, elle, etablie.

### H3 — la position l'emporte sur la substitution, sur une distribution exterieure au modele

C'est le verdict le plus net de l'analyse. La frequence du residu mutant dans la colonne —
le seul des trois scores de conservation qui sache *quelle* substitution est en jeu — est
nettement battue par la divergence de la colonne, qui l'ignore.

**Il faut dire precisement ce que ce dispositif vaut, et ne pas lui attribuer plus.** Les
deux comparateurs sont exterieurs a ESM-2 : c'est ce qui repond au soupcon de circularite
qui pesait sur l'ablation du rapport 01. En revanche ils ne sont **pas independants l'un de
l'autre** : la frequence du mutant est une coordonnee de la distribution de colonne, et la
divergence de Jensen-Shannon est un resume de cette meme distribution. C'est la **meme
structure d'emboitement** que celle qu'on reproche a l'ablation du rapport 01, transportee
sur une autre distribution. Une premiere version de ce rapport ecrivait « sans
emboitement » et « independants l'un de l'autre » : les deux etaient faux, et une relecture
adverse les a releves.

Ce qui reste, et qui est deja beaucoup : la these « la position domine la substitution » ne
depend plus d'une distribution produite par le modele qu'on evalue. Elle se verifie sur une
distribution construite a partir d'alignements d'orthologues, par un comptage que personne
ne soupconnera d'avoir appris quoi que ce soit de ClinVar.

### H4a et H4b — et la difference entre les deux, testee

Contre l'adversaire qui ne connait que la prevalence du gene — celui que l'analyse 06 a du
redefinir deux fois pour en retirer une fuite d'etiquette — ESM-2 apporte un signal etabli,
tandis que pour la conservation l'intervalle contient zero.

**En conclure que le null « separe les deux predicteurs » serait un raisonnement faux** : un
test significatif d'un cote et un test non significatif de l'autre ne font pas une
difference etablie entre les deux. C'est precisement l'erreur que l'analyse 06 a du retirer
sur son H3, et une premiere version de ce rapport la reproduisait en appelant cette
asymetrie « le resultat le plus exploitable de l'analyse ». Le test manquant est donc fait,
et il est apparie : les deux comparaisons partagent le meme null, donc leur difference se
reduit a ESM-2 contre conservation sur les genes a deux classes.

### Tableau 8 — H4a moins H4b : l'asymetrie, testee

| Taille | Difference | IC 95 % | Zero dans l'IC ? | Verdict |
|---|---:|---:|---|---|
| 650M | 0,0346 | [0,0230 ; 0,0460] | **non** | **le premier apporte** |
| 3B | 0,0363 | [0,0247 ; 0,0480] | **non** | **le premier apporte** |

(ESM-2 - null) - (conservation - null), soit ESM-2 - conservation sur les genes a deux classes, sur 38 762 variants et 1 738 genes. **H4a et H4b partagent le meme null : leur difference ne depend plus de lui. Un IC qui contient zero signifie que l'asymetrie entre les deux verdicts n'est PAS etablie.**

**Resultat : l'asymetrie est etablie, et plus nettement que H1.** Sur ce sous-ensemble, l'intervalle est entierement au-dessus de la marge (0,0180), alors que celui de H1 sur le perimetre entier l'enjambe. Les deux ne se contredisent pas : ils portent sur des perimetres differents, et celui-ci est **selectionne sur les etiquettes** — il faut au moins un pathogene et un benin par gene. C'est une raison de plus de ne pas transporter ce verdict au perimetre entier.

Noter enfin le perimetre reel de ces deux hypotheses : **1 738 genes sur 6 417**,
selectionnes par une regle qui depend des etiquettes — il faut au moins un pathogene et un
benin. Le bootstrap rechantillonne ces grappes-la et ne corrige pas cette selection. Une
conclusion tiree d'ici ne porte donc pas sur le perimetre entier de l'analyse.

## 6. Sensibilite au seuil de profondeur de colonne

### Tableau 6 — sensibilite au seuil de profondeur de colonne

| # | profondeur 10 | profondeur 40 | profondeur 20 (primaire) |
|---|---:|---:|---:|
| **H1** | 0,0250 | 0,0250 | 0,0249 |
| **H2** | -0,0238 | -0,0229 | -0,0235 |
| **H3** | -0,0605 | -0,0599 | -0,0603 |
| **H4a** | 0,0381 | 0,0393 | 0,0383 |
| **H4b** | 0,0034 | 0,0047 | 0,0038 |

Estimations **ponctuelles**, sans IC : l'amendement prevoit le bootstrap complet a la seule profondeur primaire. Elles servent a voir si un verdict tiendrait a un autre seuil de profondeur de colonne, pas a le trancher.

| Profondeur | Variants | Genes |
|---:|---:|---:|
| 10 | 58 243 | 6 418 |
| 20 | 58 160 | 6 417 |
| 40 | 57 939 | 6 405 |

Aucun ecart ne change de signe ni d'ordre de grandeur entre les trois profondeurs. Le choix
de 20, repris de l'analyse 05 et non rechoisi ici, ne porte donc aucun des verdicts.

## 7. L'effet de la taille du modele, et le piege evite

Le 3B est pre-enregistre comme **simple controle** : il ne remplace pas le 650M et ne sert
qu'a verifier qu'un verdict ne depend pas de la taille. Le tableau d'accord brut montrait
H2 « indetermine » a 650M et « le second apporte » a 3B.

**Telle quelle, cette ligne aurait reproduit exactement l'erreur que l'analyse 06 a du
retirer** : deux estimations ponctuelles de part et d'autre d'une frontiere, presentees
comme une inversion, sans qu'on sache si la difference entre les deux est reelle. Le calcul
manquait, il a donc ete fait avant d'ecrire ce rapport.

### Tableau 7 — l'effet de la taille du modele, et s'il est etabli

| # | Ecart 650M | Ecart 3B | Difference 3B − 650M | IC 95 % de la difference | Etablie ? |
|---|---:|---:|---:|---:|---|
| **H1** | 0,0249 | 0,0261 | 0,0012 | [-0,0023 ; 0,0049] | non |
| **H2** | -0,0235 | -0,0319 | -0,0083 | [-0,0133 ; -0,0032] | **oui** |
| **H4a** | 0,0383 | 0,0401 | 0,0017 | [-0,0024 ; 0,0059] | non |

**IC calcule APRES avoir vu les estimations ponctuelles de 04_evaluate07.py. Ne change aucun verdict pre-enregistre ; repond a la seule question : la difference entre tailles est-elle etablie ?**

Les genes sont reechantillonnes **une seule fois par tirage** et les deux modeles recalcules sur le meme rechantillon : les deux ecarts sont apparies par gene. Les traiter comme independants surestimerait la variance de leur difference. H3, H4b ne font pas intervenir ESM-2 ; leur ecart est identique aux deux tailles, et le script le **verifie** au lieu de le supposer.

| # | IC 95 % a 650M | enjambe la bande ? | IC 95 % a 3B | enjambe la bande ? |
|---|---:|---|---:|---|
| **H1** | [0,0144 ; 0,0355] | **oui** | [0,0156 ; 0,0368] | **oui** |
| **H2** | [-0,0358 ; -0,0114] | **oui** | [-0,0450 ; -0,0190] | non |
| **H4a** | [0,0231 ; 0,0558] | non | [0,0241 ; 0,0581] | non |

Un IC qui enjambe la bande d'equivalence signale un verdict **non etabli a cette taille**, quel que soit le mot que la regle de decision y attache. C'est le controle qui manquait a H3 de l'analyse 06, et il est fait ici avant la redaction, non apres.

Trois lectures, dans l'ordre d'importance :

1. **Pour H2, la difference entre tailles est reellement etablie** : son intervalle exclut
   zero. Ce n'est donc pas un artefact de franchissement, contrairement a H3 de l'analyse
   06. Le 3B separe mieux l'entropie de position de l'entropie de colonne que le 650M.
2. **Mais le verdict de H2 n'est etabli qu'a 3B**, et le modele primaire est le 650M, ou
   l'intervalle enjambe la bande. Le verdict rendu reste donc « indetermine », et le
   desaccord est rapporte sans qu'on choisisse apres coup la taille qui arrange.
3. **Pour H1 et H4a, la taille ne change rien** d'etabli.

## 8. Ce que cette analyse etablit

1. **La position l'emporte sur la substitution**, sur une distribution exterieure a ESM-2 —
   avec la reserve, dite plus haut, que les deux comparateurs restent deux fonctionnelles
   d'une meme distribution de colonne.
2. **ESM-2 devance la conservation positionnelle d'un ecart etabli non nul**, dont on ne
   peut pas dire s'il depasse le seuil de negligeabilite.
3. **ESM-2 conserve un signal au-dela de l'identite du gene**, sur les 1 738 genes a deux
   classes.
4. **Sur ce meme sous-ensemble a deux classes, l'avantage d'ESM-2 sur la conservation est
   etabli au-dela de la marge** — contrairement a H1, qui porte sur le perimetre entier.
   Les deux ne se contredisent pas, mais ce sous-ensemble est selectionne sur les
   etiquettes et le verdict ne se transporte pas.
5. **Les trois AUROC de conservation coincident** entre la voie en masse et la methode
   publiee, sur le panel, a environ un millieme pres.

## 9. Ce qu'elle n'etablit pas

1. **Elle ne dit pas lequel mesure « mieux » la contrainte fonctionnelle.** Elle compare
   deux predicteurs sur une tache de classement de variants ClinVar, rien de plus.
2. **Elle ne departage pas les deux voies d'alignement**, et leur accord n'a ete mesure ni
   par intervalle, ni variant par variant, ni sur des genes proches du plancher
   d'orthologues.
3. **Les genes exclus ne manquent pas au hasard.** Le bilan d'exclusion boucle desormais
   au niveau du variant comme au niveau du gene, mais un bilan qui boucle dit ou partent
   les variants, pas si ceux qui partent se comportent comme ceux qui restent. Aucune
   comparaison des deux populations n'est faite ici.
4. **Le score de conservation herite des erreurs** d'annotation et d'assemblage des genomes
   qui composent les arbres Compara.
5. **La famille de tests est plus grande que les dix comparaisons pre-enregistrees** : s'y
   ajoutent les intervalles post hoc sur les differences entre tailles, celui sur
   H4a − H4b, les trois comparaisons de la validation et les estimations de sensibilite.
   Aucune correction de multiplicite n'est appliquee, puisqu'elle n'etait pas
   pre-enregistree, et l'ajouter maintenant serait un choix post hoc.
6. **Aucune conclusion clinique.**

## 10. Reproduction

Tous les chiffres de ce rapport sortent de `results/*.json` et sont controles par
`07_verifie_rapport07.py`. **Ce controle verifie qu'un nombre du rapport se retrouve dans
les resultats, jamais qu'il designe la bonne grandeur** — c'est exactement par la que deux
des defauts ci-dessus sont passes, et c'est une relecture adverse qui les a trouves. La
prose vit dans `rapport-07-source.md` et les tableaux y sont inseres par
`08_assemble07.py` : aucun tableau n'est recopie a la main.

```powershell
python -I scripts/01_telecharge_dumps.py      # dumps Compara, somme de controle, atomique
python -I scripts/02_valide_panel.py          # comparaison de la voie sur le panel
python -I scripts/03_conservation_genome.py   # scores de conservation, tout le perimetre
python -I scripts/04_evaluate07.py            # les cinq comparaisons, bootstrap par gene
python -I scripts/05_ic_tailles07.py          # IC des differences entre tailles, et H4a-H4b
python -I scripts/06_tables07.py              # tableaux de ce rapport
python -I scripts/08_assemble07.py            # assemblage du rapport
python -I scripts/07_verifie_rapport07.py     # controle des chiffres
```
