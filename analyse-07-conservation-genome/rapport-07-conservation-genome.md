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

**Trois limites de cette validation, qu'il faut lire avec elle.** **(1)** Le critere porte sur des estimations **ponctuelles** : aucun intervalle n'accompagne les trois ecarts. Un test d'equivalence en bonne et due forme exigerait que l'IC de l'ecart tienne dans la bande ; tel quel, le dispositif conclut des que le point y tombe, donc il peut declarer une equivalence alors que la vraie difference est a la marge. La comparaison etant parfaitement appariee, ce calcul aurait ete bon marche. **(2)** L'AUROC est un critere d'accord **faible** : deux instruments peuvent classer les variants differemment et rendre la meme AUROC. Cette limite etait declaree et laissee ouverte ; l'accord variant par variant est desormais mesure, et rendu plus bas dans la meme section. Il reste que ce critere-ci, a lui seul, n'etablissait rien de l'accord des classements. **(3)** Le domaine de validation ne couvre pas celui de l'extension, sur un axe quantifiable : voir le tableau du perimetre couvert, section 3.

Le mot « validee » demande donc d'etre pris au sens etroit : **les trois AUROC agregees
coincident a environ un millieme pres sur treize genes profondement echantillonnes**. Ce
n'est pas rien, et c'etait la condition posee d'avance. Mais ce n'est pas « la voie en masse
reproduit la methode publiee » au sens fort : sans intervalle sur les ecarts, et sans un
seul gene proche du plancher d'orthologues que l'extension autorise.

### Ce que les deux voies font variant par variant, et ce que cela retire a la validation

L'AUROC est un critere d'accord **faible** : deux instruments peuvent classer les variants
differemment et rendre la meme valeur. La version precedente de ce rapport declarait cette
limite puis la laissait ouverte, alors que les scores des deux voies sont sur disque. Ils
sont desormais compares un a un.

### Tableau 10 — l'accord des deux voies d'alignement, variant par variant

| Score | Variants au score identique | Ecart max | Spearman | Kendall tau-b | Deplacement de rang median | 90e centile |
|---|---:|---:|---:|---:|---:|---:|
| conservation, divergence de Jensen-Shannon de la colonne | 1 917 sur 1 967 | 0,0356 | 0,9991 | 0,9931 | 1,0 | 12,0 |
| conservation, entropie de colonne | 1 917 sur 1 967 | 0,1280 | 0,9961 | 0,9859 | 0,0 | 25,2 |
| conservation, frequence du residu mutant | 1 949 sur 1 967 | 0,0140 | 0,9946 | 0,9929 | 5,0 | 5,0 |

**Le resultat marquant n'est pas la correlation, c'est le nombre de variants au score rigoureusement identique.** Sur la divergence de Jensen-Shannon, 1 917 des 1 967 variants recoivent exactement la meme valeur par les deux voies, soit 97,5 %.

| | |
|---|---:|
| Genes comparables | 13 |
| Genes ou **aucun** variant ne diverge | **12** |
| Genes portant au moins un variant divergent | 1 |
| &nbsp;&nbsp;dont `PIK3CA` | 50 variants |
| Variants a profondeur de colonne identique entre les deux voies | 1 917 sur 1 967 |
| Variants divergents dont la profondeur differe aussi | 50 sur 50 |

**La divergence n'est pas repartie, elle est portee par un seul gene**, et la les deux voies n'ont pas construit la meme colonne : la profondeur differe pour **tous** les variants divergents. Ailleurs, les deux voies ne donnent pas des scores proches, elles donnent le **meme** score a partir de la **meme** colonne. Aucune moyenne, et aucune difference d'AUROC, ne pouvait montrer cela.

Ce constat se lit d'abord comme une **limite de la validation** : comparer deux instruments la ou ils effectuent le meme calcul ne les departage pas. Il reste que l'ecart existe la ou les colonnes different, et qu'il peut etre grand : jusqu'a 0,0356 sur une etendue de 0,7607, et un deplacement allant jusqu'a 279 rangs.

Au point de fonctionnement pre-enregistre de l'analyse 05 — capturer 90 % des pathogenes, la sensibilite dont la marge d'equivalence est derivee — les deux voies se trompent-elles sur les MEMES variants ?

| Score | Ensemble | Voie REST | Voie en masse | Communs | Attendus si independants | Rapport | Jaccard |
|---|---|---:|---:|---:|---:|---:|---:|
| conservation, divergence de Jensen-Shannon de la colonne | benins a relire | 196 | 196 | 196 | 49,8 | 3,93 | 1,000 |
| conservation, divergence de Jensen-Shannon de la colonne | pathogenes manques | 118 | 118 | 118 | 11,6 | 10,14 | 1,000 |
| conservation, entropie de colonne | benins a relire | 203 | 203 | 203 | 53,4 | 3,80 | 1,000 |
| conservation, entropie de colonne | pathogenes manques | 119 | 119 | 119 | 11,8 | 10,05 | 1,000 |
| conservation, frequence du residu mutant | benins a relire | 262 | 260 | 260 | 88,4 | 2,94 | 0,992 |
| conservation, frequence du residu mutant | pathogenes manques | 119 | 118 | 115 | 11,7 | 9,79 | 0,943 |

**Les deux voies se trompent sur les memes variants, et tres loin de ce qu'un tirage independant donnerait.** Pour les deux scores de position, les ensembles d'erreurs sont **identiques** : meme liste de benins a relire, meme liste de pathogenes manques. Pour la frequence du residu mutant ils different de quelques variants. Le rapport observe sur attendu est ce qui rend ce constat lisible : deux ensembles de cette taille dans cet univers se recouvriraient deja partiellement par hasard, et le recouvrement mesure est plusieurs fois superieur. Vu ce qui precede, ce n'est pas une surprise : des scores identiques produisent les memes erreurs.

**Ce que cela ne dit pas, et il faut le dire ici.** Que deux instruments se trompent ensemble ne dit pas qu'ils ont raison : un recouvrement d'erreurs total est exactement ce qu'on attend de deux mesures de la meme quantite, qu'elle soit la bonne ou non. Ce resultat retire une inquietude — les deux voies ne sont pas deux instruments differents dont les AUROC coincideraient par compensation — il n'en valide aucune.

— Rien sur les genes du perimetre etendu. L'accord est mesure sur les seuls genes evaluables du panel, dont le tableau 3 montre qu'ils n'echantillonnent pas le domaine ou la voie est appliquee : une part importante du perimetre est sous leur minimum d'orthologues retenus. Un accord eleve ici ne se transporte pas.

— Rien sur laquelle des deux voies mesure le mieux la contrainte fonctionnelle. Les deux peuvent se tromper ensemble : un recouvrement d'erreurs eleve est compatible avec deux instruments egalement faux.

— Aucun intervalle. Les coefficients de concordance et les recouvrements sont des estimations ponctuelles, sans bootstrap de grappe par gene ; on ne peut pas dire si un rapport observe/attendu de 2 differe d'un rapport de 3.

— Aucune regle de decision. Aucun seuil d'accord n'avait ete pre-enregistre pour cette question ; ces chiffres decrivent, ils ne tranchent pas.

**Ce resultat ne confirme pas la validation : il en reduit la portee.** Sur douze des treize
genes, les deux voies ne produisent pas des scores proches, elles produisent **exactement les
memes** — meme profondeur de colonne, meme valeur. Sur ces douze genes, le MSA d'arbre
restreint aux orthologues et l'empilement d'alignements par paires sont le **meme calcul**,
et comparer leurs AUROC n'y teste rien. Toute la divergence mesurable du panel tient dans un
seul gene, PIK3CA, le seul ou les colonnes different reellement.

**Ce que la section 4 du pre-enregistrement appelle une « preuve de recoupement » est donc
plus faible qu'il n'y paraissait.** Trois AUROC qui coincident au millieme pres, sur un jeu
ou douze genes sur treize sont calcules a l'identique, etaient largement acquises d'avance.
Le critere n'est pas pour autant truque : il a ete ecrit et commite avant la mesure, avec sa
regle de repli, et c'est ce qui permet de constater aujourd'hui qu'il discrimine peu. Un
critere ecrit apres coup n'aurait pas rendu ce constat possible.

**Cela nuance aussi la section 1 de ce rapport**, qui insiste — a juste titre au moment de
l'ecrire — sur le fait que la voie en masse « n'est pas une acceleration de la methode
publiee, c'est une autre methode ». La divergence qu'elle anticipait existe bel et bien,
mais sur le panel elle est **localisee** : elle n'apparait que la ou l'arbre Compara et
l'empilement par paires ne reconstruisent pas la meme colonne, et cela n'arrive qu'une fois
sur treize. La regle de conduite reste la bonne — on ne publie pas deux instruments sous le
meme nom sans l'avoir verifie — mais la description « deux methodes differentes » decrit mal
ce qui se passe sur douze de ces genes.

**Et cela ne transportait rien au perimetre etendu** — ce qui etait une conjecture, et
qui est maintenant mesure.

### L'accord ne tient pas au plancher d'orthologues

La question laissee ouverte etait precise : les deux voies produisent-elles encore la meme
colonne sur les genes les moins bien echantillonnes du perimetre ? Le panel ne pouvait pas
y repondre : ses genes sont tous largement au-dessus du plancher du perimetre, comme le
tableau du perimetre couvert le montre. La mesure a donc ete pre-enregistree en section 11 du pre-enregistrement, commitee
avant le premier appel, puis faite sur deux groupes de 60 genes pris par **rang** : les plus
bas et les plus hauts du perimetre.

### Tableau 12 — l'accord des deux voies au plancher d'orthologues, et loin de lui

| | groupe **plancher** (au plancher) | groupe **contraste** (loin du plancher) |
|---|---:|---:|
| Genes selectionnes | 60 | 60 |
| Orthologues retenus par la voie en masse | 50 a 66 | 405 a 1 290 |
| Genes exclus par la voie REST | 1 | 0 |
| Variants evalues par la voie en masse | 211 | 212 |
| Variants apparies entre les deux voies | **209** | **212** |
| dont profondeur de colonne identique | 118 | 201 |
| **conservation, divergence de Jensen-Shannon de la colonne** — variants au score identique | **121 sur 209** (57,9 %) | **201 sur 212** (94,8 %) |
| &nbsp;&nbsp;genes sans aucune divergence | 36 sur 59 | 57 sur 60 |
| &nbsp;&nbsp;ecart maximal / etendue du score | 0,4112 / 0,7479 | 0,0591 / 0,8520 |
| &nbsp;&nbsp;Spearman | 0,8448 | 0,9998 |
| **conservation, entropie de colonne** — variants au score identique | **121 sur 209** (57,9 %) | **201 sur 212** (94,8 %) |
| &nbsp;&nbsp;genes sans aucune divergence | 36 sur 59 | 57 sur 60 |
| &nbsp;&nbsp;ecart maximal / etendue du score | 2,1054 / 3,5501 | 0,2197 / 3,8403 |
| &nbsp;&nbsp;Spearman | 0,8595 | 0,9996 |
| **conservation, frequence du residu mutant** — variants au score identique | **150 sur 209** (71,8 %) | **203 sur 212** (95,8 %) |
| &nbsp;&nbsp;genes sans aucune divergence | 37 sur 59 | 57 sur 60 |
| &nbsp;&nbsp;ecart maximal / etendue du score | 0,6351 / 0,9483 | 0,0096 / 0,9213 |
| &nbsp;&nbsp;Spearman | 0,9135 | 1,0000 |

**Combien de genes du perimetre sont dans ce regime ? On ne le sait pas, et il faut le dire.** La bande effectivement mesuree — au plus autant d'orthologues retenus que le plus fourni du groupe plancher — compte 65 genes, soit 1,0 % du perimetre. Ce n'est **ni** la part du perimetre touchee, **ni** une borne : rien n'a ete mesure entre ce plafond et les 138 orthologues du gene le moins fourni du panel, et c'est la que vit l'essentiel du perimetre. L'accord peut s'y retablir progressivement ou pas du tout ; ces deux groupes ne le disent pas. A l'interieur meme de la bande mesuree, la divergence ne frappe qu'une partie des genes.

Au point de fonctionnement pre-enregistre, **pour les trois scores** — mesure **secondaire et grossiere**, le seuil a 90 % de sensibilite etant fixe par un seul variant. Une version anterieure de ce tableau n'affichait que la divergence de Jensen-Shannon, alors que le fichier porte les trois et que la section 11 du pre-enregistrement ne restreint pas cette mesure descriptive a un score : la restriction a `cons_jsd` declaree en section 12 ne porte que sur la **regle d'equivalence**. Le score omis etait le moins favorable a la phrase qui suit :

| Groupe | Score | Benins a relire, voie REST | Voie en masse | Communs | Jaccard |
|---|---|---:|---:|---:|---:|
| **plancher** | cons_jsd | 52 | 28 | 24 | 0,429 |
| **plancher** | cons_entropie | 51 | 26 | 21 | 0,375 |
| **plancher** | cons_freq_mutant | 56 | 76 | 56 | 0,737 |
| **contraste** | cons_jsd | 102 | 102 | 102 | 1,000 |
| **contraste** | cons_entropie | 106 | 106 | 106 | 1,000 |
| **contraste** | cons_freq_mutant | 62 | 62 | 62 | 1,000 |

Loin du plancher, les deux voies designent **exactement la meme liste** de benins a relire. Au plancher, **le desaccord depend du score, et deux des trois seulement vont dans le sens d'un desaccord lourd.** Sur la divergence de Jensen-Shannon et sur l'entropie, les deux voies n'en designent meme pas le meme nombre et moins de la moitie de l'union est commune (Jaccard 0,429 et 0,375). Sur la frequence du mutant, au contraire, la voie en masse en designe **plus** — 76 contre 56 — et pres des trois quarts de l'union sont communs (Jaccard 0,737). Ce chiffre est grossier et ne doit pas porter la conclusion — c'est la part de variants au score identique, qui ne regarde aucune etiquette, qui la porte — mais il montre que le desaccord a une consequence du cote ou il se lit, **sur deux scores sur trois**.

**Et ce que ce tableau ne contient pas.** La section 11 annonce « le recouvrement des erreurs au point de fonctionnement » sans la restreindre aux benins. Le tableau 10, loin du plancher, rend bien les deux ensembles d'erreurs — benins a relire **et** pathogenes manques. Ici les pathogenes manques ne sont ni affiches ni calcules : ils sont absents du fichier. C'est une lacune de la mesure, pas un choix de presentation, et elle est declaree plutot que passee sous silence.

Selection par **rang et non par bande** (QUESTION-07 section 11, commitee avant le premier appel) : les 60 genes aux plus petit et plus grand nombres d'orthologues retenus portant au moins un variant evalue, egalites departagees par le symbole. Aucune frontiere ne pouvait donc etre deplacee apres avoir vu un resultat.

**La voie REST est reconstruite ici, et la reconstruction est verifiee et non affirmee** : avant toute mesure, le script rejoue les 1 967 variants du panel depuis les caches REST deja sur disque et exige que les trois scores **et** les profondeurs de colonne redonnent exactement la sortie publiee de l'analyse 05. Au moindre ecart il s'arrete.

**La release est verifiee avant tout appel** : REST annonce 116, celle des dumps et celle interrogee par l'analyse 05. Une autre release aurait fait abandonner la mesure — l'ecart entre voies n'aurait plus ete attribuable a la methode.

**La reponse est non, et elle est nette.** Loin du plancher, les deux voies se comportent
comme sur le panel : 94,8 % des variants recoivent exactement le meme score, et les deux
voies designent la meme liste de benins a relire. Au plancher, la part tombe a 57,9 %, le
Spearman de 0,9998 a 0,8448, et l'ecart maximal atteint plus de la moitie de l'etendue du
score. Sur ces genes-la, **ce ne sont plus deux mises en oeuvre du meme calcul, ce sont
bien deux instruments differents**, comme le pre-enregistrement l'avait annonce et comme le
panel ne permettait pas de le voir.

**Ce que cela fait a la validation de la section 4.** Elle reste ce qu'elle etait — un
critere ecrit d'avance, honore — mais son domaine est maintenant connu : elle vaut la ou
les deux voies coincident, et elle ne vaut pas la ou le perimetre est le plus mince. Dit
autrement : l'instrument valide sur le panel n'est pas, sur les genes du plancher,
l'instrument qui a servi. Aucun verdict de cette analyse n'en depend — tous reposent sur la
seule voie en masse — mais la phrase « voie validee sur le panel avant d'etre utilisee » ne
doit plus etre lue comme une garantie portant sur tout le perimetre.

**Et ce que cela ne fait pas.** La mesure ne dit pas laquelle des deux voies a raison :
aucune n'est une verite de terrain, un desaccord dit qu'au moins l'une se trompe. Elle ne
dit pas non plus quelle part du perimetre est concernee — **rien ne l'etait, au moment ou
cette mesure a ete faite**, entre le plafond du groupe plancher et le minimum du panel, et
c'est la que vit l'essentiel des genes. *(Precision du 2026-12-22 : cette phrase etait
ecrite au present et le rapport la dementait quarante lignes plus bas. Les bandes B1, B2 et
B3 couvrent precisement cet intervalle, et le recensement en donne le compte complet pour
B2 et B3. Le trou a ete comble ; la phrase decrit l'etat anterieur et le dit maintenant.)* Enfin, les genes a peu d'orthologues different des autres par bien plus que ce
nombre : rien ici n'etablit que c'est la profondeur d'echantillonnage qui produit le
desaccord.

### A partir de quelle bande d'orthologues les deux voies se rejoignent

Le trou laisse par la mesure precedente — rien entre le plafond du groupe plancher et le
minimum du panel, c'est-a-dire sur l'essentiel du perimetre — a ete comble par une mesure
en six bandes contigues de nombre d'orthologues retenus, dont deux encadrent precisement ce
trou. Elle est pre-enregistree en section 12, commitee avant le script.

**C'est une regle de decision, et elle est declaree comme telle.** « A partir de combien
d'orthologues les deux voies sont-elles interchangeables » n'est pas une question
descriptive : c'est une regle avec des branches, appliquee a chaque bande. Publier une
courbe d'accord puis y lire un seuil apres coup serait exactement le defaut que le
pre-enregistrement existe pour empecher. La regle **ne rechoisit aucune marge** : elle
compare la difference d'AUROC des deux voies, bande par bande, a la marge d'equivalence de
l'analyse 05 — celle qui porte deja tous les verdicts de ce rapport — et les intervalles
qui tranchent sont corriges de la multiplicite des bandes, parce que la reponse retenue est
la plus petite bande qui passe, donc une selection sur les donnees.

### Tableau 13 — a partir de quelle bande d'orthologues les deux voies se rejoignent

| bande | orthologues retenus | variants apparies | variants au score identique | Spearman | delta d'AUROC | IC de grappe, Bonferroni | equivalence atteignable ? | verdict |
|---|---:|---:|---:|---:|---:|---|---|---|
| B1 | 50 a 74 | 225 | 124 (55,1 %) | 0,7499 | -0,0004 | [-0,1187 ; 0,1180] | **non** | indetermine |
| B2 | 75 a 99 | 276 | 174 (63,0 %) | 0,8668 | 0,0284 | [-0,0273 ; 0,0841] | **non** | indetermine |
| B3 | 100 a 137 | 414 | 316 (76,3 %) | 0,9813 | -0,0369 | [-0,0900 ; 0,0163] | **non** | indetermine |
| B4 | 138 a 199 | 422 | 344 (81,5 %) | 0,9877 | -0,0025 | [-0,0329 ; 0,0278] | **non** | indetermine |
| B5 | 200 a 299 | 416 | 301 (72,4 %) | 0,9915 | 0,0011 | [-0,0148 ; 0,0171] | oui | **equivalentes** |
| B6 | 300 et plus | 433 | 421 (97,2 %) | 0,9999 | 0,0001 | [-0,0011 ; 0,0014] | oui | **equivalentes** |

**La reponse que la regle rend : les deux voies sont jugees equivalentes a partir de la bande B5, au sens de la marge pre-enregistree et apres correction de multiplicite.** Chaque bande part de 60 genes **tires**, mais la mesure ne repose pas sur autant : la voie REST en exclut un a deux par bande, si bien que les six bandes portent de **58 a 60 genes**. Une version anterieure de ce paragraphe ecrivait « chaque bande compte 60 genes tires » sans le dire, la ou le tableau 12, pour la meme mesure, porte une ligne « genes exclus par la voie REST ». Le detail des exclusions est dans `convergence_voies07.json`, sous `bilan.genes_exclus` de chaque bande. Le bilan au niveau variant de chacune boucle.

| bande | genes tires | genes retenus | variants apparies | pathogenes |
|---|---:|---:|---:|---:|
| B1 | 60 | 59 | 225 | 13 |
| B2 | 60 | 59 | 276 | 51 |
| B3 | 60 | 59 | 414 | 109 |
| B4 | 60 | 59 | 422 | 139 |
| B5 | 60 | 60 | 416 | 91 |
| B6 | 60 | 58 | 433 | 138 |

**La derniere colonne explique l'essentiel des largeurs d'intervalle, et elle manquait.** B1 ne compte que 13 pathogenes pour 225 variants apparies, contre 139 pour B4 : une AUROC se paie en paires, et la colonne « variants apparies » seule ne le laissait pas deviner.

**Et voici pourquoi ce seuil ne doit pas se lire comme l'endroit ou les deux voies deviennent equivalentes.** Une equivalence exige que l'ecart ET tout son intervalle tiennent dans la marge, donc que la demi-largeur de l'intervalle soit deja plus petite que la marge a elle seule : au-dela d'un ecart-type de grappe de **0,0068** — le plafond d'atteignabilite **de la grille a 6 bandes**, corrige sur ces 6 comparaisons —, aucune bande ne peut etre jugee equivalente, **quel que soit son ecart, meme nul**. Les bandes B1, B2, B3, B4 sont dans ce cas. Leur « indetermine » ne dit donc rien sur l'accord des deux voies : il dit que la bande n'a pas ete mesuree assez precisement pour trancher. **Le seuil rendu marque d'abord l'endroit ou la mesure devient assez fine**, et a 60 genes par bande cette regle mesure autant la precision que l'accord. C'est la fragilite que le banc avait annoncee sous une autre forme en designant l'equivalence comme la branche menacee.

La comparaison des deux bandes qui encadrent le seuil le montre sans detour : B4 a un ecart de -0,0025 et B5 un ecart de 0,0011 — deux ecarts aussi proches de zero l'un que l'autre. Ce qui les separe n'est pas leur accord mais leur precision : l'ecart-type de grappe passe de 0,0115 a 0,0061. **B4 n'a pas ete jugee non equivalente : elle n'a pas pu etre jugee.**

La marge n'est pas rechoisie : c'est celle de l'analyse 05, **0,0180**, la meme que tous les verdicts du depot. Les intervalles qui tranchent sont corriges par Bonferroni sur 6 bandes (z = 2,6383 au lieu de 1,9600, soit un intervalle elargi de 35 %), parce que la reponse retenue est la plus petite bande qui passe : c'est une selection sur les donnees, et la taire rendrait l'intervalle trop optimiste. Les intervalles non corriges sont dans `convergence_voies07.json`.

**Ce que cette regle ne peut pas rendre, su d'avance.** Le banc d'essai `13_banc_seuils07.py` a simule la regle avant que l'amendement ne soit ecrit. Ses trois branches sont vivantes, mais son balayage borne ce qu'elle pourra dire : la branche d'equivalence est **morte** tant que les deux voies ne s'accordent pas sur la grande majorite des variants, et la branche « difference etablie » reste faible partout — le balayage chiffre par chiffre est dans `banc_seuils07.json`. A cette taille d'echantillon, une difference d'AUROC est trop peu sensible pour etre etablie meme quand les scores par variant divergent grossierement. **Un verdict « indetermine » sur une bande basse ne se lit donc jamais comme une equivalence** : c'est pour cela que la mesure descriptive du tableau precedent, qui montre le desaccord au plancher sans intervalle, est gardee a cote plutot que remplacee.

**Ce que la courbe descriptive montre, et dont il est interdit de lire un seuil.** La concordance de rang des deux voies monte de facon reguliere avec le nombre d'orthologues : B1 0,7499, B2 0,8668, B3 0,9813, B4 0,9877, B5 0,9915, B6 0,9999. Aucune rupture n'y apparait — les deux voies se rapprochent progressivement, ce qui est precisement pourquoi un seuil net serait un artefact du decoupage en bandes.

La part de variants au score **rigoureusement identique**, elle, n'est pas monotone : B1 55,1 %, B2 63,0 %, B3 76,3 %, B4 81,5 %, B5 72,4 %, B6 97,2 %. Une bande peut donc mieux concorder en rang tout en ayant moins de scores exactement egaux. Ces parts ne tranchent rien, et la section 12 du pre-enregistrement interdit d'y lire un seuil.

**Ce que la mesure etablit, et c'est moins que la question ne le demandait.** La regle
place l'equivalence a partir de l'avant-derniere bande, celle que le tableau nomme B5. Mais
les quatre bandes inferieures **ne pouvaient pas** etre jugees equivalentes, quel que soit
leur ecart, parce que leur intervalle est plus large que la marge a lui seul. Le seuil
rendu marque donc d'abord l'endroit ou la mesure devient assez precise, pas l'endroit ou
les deux voies deviennent equivalentes. Les deux bandes qui l'encadrent le disent sans
detour : leurs ecarts sont aussi proches de zero l'un que l'autre, et seule leur precision
differe. La bande juste en dessous du seuil n'a pas ete jugee non equivalente — elle n'a
pas pu etre jugee.

**Ce que la mesure montre en revanche nettement**, et sans que cela tranche quoi que ce
soit, c'est que la concordance de rang des deux voies monte **regulierement** avec le
nombre d'orthologues, bande apres bande, sans aucune rupture. Les deux voies ne se
rejoignent pas a un seuil : elles convergent progressivement. C'est bien pourquoi la
section 12 interdit de lire un seuil dans cette courbe, et pourquoi la bande rendue par la
regle ne doit pas etre citee hors de la reserve ci-dessus.

**Ce que cela laisse au perimetre.** La part du perimetre concernee par un desaccord reste
non etablie a ce stade, et elle l'est pour une raison precise plutot que par absence de
mesure : la ou le perimetre est le plus mince, la regle ne peut pas trancher a cette taille
d'echantillon. La suite de cette section recense trois de ces bandes en entier, ce qui
deplace la reponse — et corrige au passage une phrase que ce rapport portait ici meme, selon
laquelle trancher ne serait « qu'une depense, pas une difficulte de methode ». Pour une des
trois bandes c'etait vrai ; pour les deux autres c'est faux, et le recensement le chiffre.

### Le recensement des bandes intermediaires

Les trois bandes qui portent l'essentiel du perimetre ont ete reprises sans tirage pour
deux d'entre elles : tous leurs genes eligibles. Les parts qui suivent ne sont donc pas des
estimations mais des comptes complets, et elles corrigent celles du tableau precedent.

### Tableau 14 — recensement des bandes intermediaires

| bande | orthologues retenus | genes pris | variants apparies | score identique | profondeur identique | genes sans divergence / apparies | Spearman | ecart maximum |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| B2 | 75 a 99 | **330, toute la bande** | 1 545 | 1 124 (72,8 %) | 70,6 % | 220 sur 326 (67,5 %) | 0,9071 | 0,5634 |
| B3 | 100 a 137 | **597, toute la bande** | 4 972 | 3 263 (65,6 %) | 64,6 % | 401 sur 588 (68,2 %) | 0,9387 | 0,5717 |
| B4 | 138 a 199 | 600 tires sur 1 887 | 5 341 | 4 747 (88,9 %) | 88,4 % | 461 sur 587 (78,5 %) | 0,9912 | 0,3170 |

**Pour B2 et B3, ce ne sont pas des estimations : ce sont les comptes complets de la bande.** Tous les genes eligibles y sont pris — 330 et 597 —, un gene etant eligible s'il porte au moins un variant evalue a la profondeur 20. B4 reste un tirage de 600 genes sur 1 887. Le bilan au niveau variant de chaque bande boucle, et les genes exclus sont listes dans `exclus_recensement07.csv`.

**Et le recensement corrige la courbe de la section precedente, assez pour en inverser l'ordre.** Sur 60 genes tires, la part de variants au score identique se lisait 63,0 % en B2, 76,3 % en B3 et 81,5 % en B4. Recensee, elle vaut 72,8 %, 65,6 % et 88,9 %. L'ecart va **dans les deux sens** et atteint dix points sur B3, la seule des trois bandes a les depasser : les deux autres se deplacent vers le haut de moins de dix points. B3 passait pour mieux accordee que B2, elle l'est moins. **Un tirage de 60 genes ne suffisait pas a ordonner ces bandes.** Les chiffres du tableau precedent restent ceux qui ont ete pre-enregistres pour B1, B5 et B6, qui n'ont pas ete recensees.

### La precision s'achete-t-elle en ajoutant des genes

Cette question a ete posee parce que la reponse qu'on lui avait donnee sans la mesurer a
servi a abandonner une regle. La mesure dit le contraire de ce qui avait ete suppose, et ce
rapport le signale plutot que de le laisser passer.

### Tableau 15 — la precision s'achete-t-elle en ajoutant des genes

| bande | genes | replicats | ecart-type de grappe (moyenne) | x racine(genes) | ecart-type de grappe (mediane) | x racine(genes) |
|---|---:|---:|---:|---:|---:|---:|
| B2 | 25 | 6 | 0,03932 | 0,19662 | 0,03008 | 0,15039 |
| B2 | 50 | 6 | 0,05016 | 0,35467 | 0,03573 | 0,25263 |
| B2 | 100 | 6 | 0,02210 | 0,22099 | 0,02094 | 0,20939 |
| B2 | 200 | 6 | 0,01705 | 0,24119 | 0,01737 | 0,24565 |
| B2 | 326 | 1 | 0,01243 | 0,22440 | 0,01243 | 0,22440 |
| B3 | 25 | 6 | 0,04417 | 0,22084 | 0,03326 | 0,16632 |
| B3 | 50 | 6 | 0,03360 | 0,23757 | 0,02907 | 0,20558 |
| B3 | 100 | 6 | 0,02197 | 0,21971 | 0,01817 | 0,18172 |
| B3 | 200 | 6 | 0,01611 | 0,22789 | 0,01364 | 0,19292 |
| B3 | 400 | 6 | 0,01189 | 0,23783 | 0,01259 | 0,25179 |
| B3 | 588 | 1 | 0,00994 | 0,24112 | 0,00994 | 0,24112 |
| B4 | 25 | 6 | 0,01092 | 0,05458 | 0,00515 | 0,02575 |
| B4 | 50 | 6 | 0,00994 | 0,07030 | 0,00711 | 0,05031 |
| B4 | 100 | 6 | 0,00778 | 0,07783 | 0,00626 | 0,06264 |
| B4 | 200 | 6 | 0,00512 | 0,07245 | 0,00448 | 0,06332 |
| B4 | 400 | 6 | 0,00269 | 0,05378 | 0,00285 | 0,05700 |
| B4 | 587 | 1 | 0,00211 | 0,05113 | 0,00211 | 0,05113 |

**Les deux colonnes « x racine(genes) » sont tout le tableau.** Si la precision s'achete en ajoutant des genes au rythme attendu, elles sont constantes d'une ligne a l'autre d'une meme bande. **Elles ne le sont ni l'une ni l'autre, et elles ne s'ecartent pas de la meme facon.** Sur la moyenne des replicats, l'ecart relatif maximal a la mediane de la colonne vaut 5,6 % sur B3, 24,6 % sur B4 et 58,1 % sur B2 ; sur la mediane des replicats, 26,4 % sur B3, 52,4 % sur B4 et 33,0 % sur B2. **La bande qui parait la plus reguliere change avec l'estimateur** : B3 sur la moyenne, B2 sur la mediane. Aucune des deux agregations n'est arbitree par la section 13 du pre-enregistrement, et choisir celle qui donne le plus petit ecart reviendrait a choisir un estimateur sur son resultat. Les deux sont donc publiees, et ce paragraphe est rendu sur les deux.

**Ce que cette mesure tranche, et ce qu'elle ne tranche pas.** La section 13 demandait si `se x racine(K)` « se stabilise enfin ou continue de monter ». La reponse honnete est **ni l'un ni l'autre, et cette mesure ne tranche pas**. Elle ne monte pas regulierement : la serie n'est croissante d'un bout a l'autre dans aucune des trois bandes, sur aucun des deux estimateurs. Mais elle ne se stabilise pas non plus : sur la mediane des replicats, le dernier point se tient **1,49 fois** au-dessus du premier sur B2, **1,45 fois** sur B3 et **1,99 fois** sur B4. Une version anterieure de ce paragraphe concluait « aucune des trois bandes ne montre la tendance montante » : c'etait trop dire, et dans le sens de la these. La sonde preliminaire ne depassait pas 59 genes et lisait une tendance dans du bruit — cela reste etabli, la section 14 le consigne. Ce qui ne l'est pas, c'est la conclusion inverse. **Rien ici ne depend de cette lecture** : la section 13 declare explicitement qu'aucun seuil n'est pre-enregistre et qu'aucun verdict n'en depend, et l'extrapolation ci-dessous est conduite sur la moyenne, l'estimateur declare, en le disant.

**Ce que cela change pour les bandes basses, et ce que cela ne change pas.** La loi etant connue, le nombre de genes qu'il faudrait pour que l'ecart-type de grappe passe sous le plafond d'atteignabilite **du recensement**, soit **0,0075** — **et non le 0,0068 de la section precedente** : le recensement ne porte que sur trois bandes, la correction de Bonferroni s'y fait donc sur trois comparaisons et non sur 6, ce qui donne z = 2,3940 au lieu de 2,6383 et releve le plafond. Les deux valeurs sont justes, chacune pour son perimetre ; reporter la premiere sur les extrapolations ci-dessous donnerait des effectifs plus grands et faux. Une version anterieure de ce rapport appelait les deux « le plafond d'atteignabilite » sans les distinguer — se deduit, par extrapolation declaree : il en faudrait **895** pour B2, qui n'en compte que 330, et **963** pour B3, qui n'en compte que 597. Les deux effectifs de comparaison sont les genes **eligibles** ; la loi, elle, est calee sur les genes **apparies**, un peu moins nombreux (326 et 588), ce qui rend la conclusion un peu plus ferme et non moins. **Ces deux bandes ne peuvent donc pas etre tranchees, meme recensees en entier : la bande s'epuise avant que la precision ne suffise.** L'indecidabilite de B2 et B3 est ainsi confirmee, mais sa raison change — ce n'est pas que la precision refuse de s'acheter, c'est que la bande ne contient pas assez de genes pour l'acheter. B4, elle, en aurait eu besoin de 70 et en compte 1 887.

**La regle d'equivalence, publiee pour continuite et non comme mesure primaire.** La section 13 l'a abandonnee comme primaire AVANT cette mesure, sur la foi de la sonde erronee et du refus du banc qui en decoulait. Appliquee ici, elle rend « indetermine » sur B2 (ecart -0,0108, ecart-type 0,0124) et sur B3 (-0,0143 et 0,0101), les deux restant au-dessus du plafond d'atteignabilite, et **equivalence** sur B4, ou l'ecart vaut 0,0003 pour un ecart-type de 0,0022 et un intervalle de Bonferroni de [-0,0049 ; 0,0056] — cette fois entierement dans la marge, et pour une bande ou l'equivalence etait bel et bien atteignable. **Ce statut n'est pas releve retroactivement parce que le resultat s'avere favorable** : un pre-enregistrement s'ecrit avant la mesure, et le relever apres coup reviendrait a choisir la regle sur ses resultats. Le resultat est publie, son statut reste celui qui avait ete declare, et l'erreur qui a conduit a ce statut est consignee. **Les « indetermine » de B2 et B3 ne valent toujours pas accord des deux voies.**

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

### Ce qui entre dans l'intervalle de H2

L'intervalle ci-dessus etait publie sans aucune de ses entrees : `ic_tailles07.json` n'en
contenait que les bornes, et personne — moi compris, dans trois jours — ne pouvait refaire
le calcul depuis `results/` seuls, ni voir si l'intervalle tenait a quelques genes ou a
tous. Les quantites par gene sont desormais sur disque.

### Tableau 11 — ce qui entre dans l'intervalle de H2, par gene

| | |
|---|---:|
| AUROC de l'entropie de position, 650M | 0,8686 |
| AUROC de l'entropie de position, 3B | 0,8602 |
| Difference 3B − 650M | **-0,0083** |
| Ecart-type de grappe (jackknife par gene) | 0,0025 |
| IC 95 % normal, depuis cette variance | [-0,0133 ; -0,0033] |
| IC 95 % par percentiles du bootstrap, publie | [-0,0133 ; -0,0032] |
| Largeur normal / largeur bootstrap | 0,0100 / 0,0101 |
| Genes decrits, un par ligne de `variances_genes_h2_07.csv` | 6 417 |

**La difference de H2 entre tailles se simplifie exactement.** `cons_entropie` ne depend pas de la taille du modele, donc (AUROC 3B − conservation) − (AUROC 650M − conservation) est la difference des deux AUROC d'ESM-2, et rien d'autre. Le script le **verifie** contre `ic_tailles07.json` a la precision machine et s'arrete si l'egalite est fausse, au lieu de l'affirmer.

L'intervalle normal tire de la variance de grappe et l'intervalle par percentiles concluent la meme chose sur zero, et leurs largeurs se tiennent. **Cet ecart mesure ce que l'approximation normale coute ; il ne la valide pas.** L'AUROC compare des variants de genes differents : elle n'est pas une somme sur les genes, donc aucune statistique par gene ne redonne exactement l'intervalle par percentiles. Ce qui devient reconstructible depuis `results/` seuls est la variance de grappe et l'intervalle normal.

Les AUROC **intra-gene** sont dans le meme fichier, pour les 1 738 genes qui portent les deux classes : le 3B fait mieux sur 489 d'entre eux, le 650M sur 443, et 806 sont ex aequo, pour une difference moyenne de 0,0153 et un ecart-type de 0,1619. **Ces signes ne doivent pas etre lus comme un vote** : beaucoup de ces AUROC portent sur quelques variants, aucun intervalle ne les accompagne, et ce n'est pas la statistique sur laquelle le verdict repose.

**Et surtout, les deux lectures ne s'accordent meme pas sur le signe.** La difference moyenne intra-gene vaut 0,0153 — le 3B au-dessus — tandis que la difference des AUROC poolees vaut -0,0083 — le 3B en dessous. Il n'y a la aucune contradiction : ce sont deux quantites differentes, et l'AUROC poolee classe aussi des variants de genes differents, ce qu'aucune AUROC intra-gene ne fait. C'est la demonstration la plus directe de ce que le tableau affirme plus haut — **aucune statistique par gene ne redonne la statistique poolee** — et la raison pour laquelle le verdict de H2 reste celui du bootstrap, pas celui d'un decompte de genes.

Ce fichier ne rend pas le bootstrap reconstructible a l'identique, et le tableau le dit :
c'est la variance de grappe et l'intervalle normal qui le deviennent. **L'ecart entre les
deux intervalles est une mesure du cout de l'approximation, pas une validation de cette
approximation** — qu'ils concluent la meme chose sur zero ne prouve pas qu'ils
concluraient la meme chose sur une autre statistique, ni sur d'autres donnees.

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
5. **L'accord des deux voies d'alignement depend du nombre d'orthologues, et la
   validation du panel a ete faite la ou elles coincident.** Sur douze des treize genes du
   panel, les deux voies produisent le meme calcul — meme profondeur de colonne, meme
   score. Sur les 60 genes du perimetre aux orthologues les plus rares, 57,9 % seulement
   des variants recoivent le meme score, contre 94,8 % sur les 60 les mieux fournis. La
   validation reste honoree, son domaine est desormais connu, et il ne couvre pas la
   partie la plus mince du perimetre.

## 9. Ce qu'elle n'etablit pas

**Ce que la verification de ce rapport couvre, et ce qu'elle ne couvre pas.** Chaque
nombre du rapport est rattache a **la cle** de `results/*.json` dont il est la mise en
forme : le script qui produit les tableaux enregistre, pour chaque nombre affiche, la
valeur, le chemin de la cle et le format appliques, et le verificateur relit cette valeur
a cette cle et exige de retomber exactement sur le nombre imprime. Les quelques nombres
cites dans la prose et non par un tableau sont declares un a un, avec leur cle, et
verifies de la meme facon ; le reste est une courte liste de constantes declarees — seuils
pre-enregistres, numeros de section, proprietes annoncees du modele.

Le critere precedent, plus faible, demandait seulement qu'un nombre se retrouve *quelque
part* dans les resultats. Il a ete abandonne parce que son propre controle negatif est
passe sous son seuil : les entiers de trois chiffres etaient devenus assez denses pour
qu'une coquille d'un chiffre tombe souvent sur un autre resultat reel.

**Cela reste une verification de forme, pas une garantie.** Elle controle qu'un nombre
vient de la cle annoncee ; elle ne controle pas que cette cle est la bonne pour la phrase
qui l'entoure, ni la grandeur que le nombre designe. Une erreur de signe lui echappe, la
comparaison portant sur la grandeur. Et elle ne dit rien de la justesse de ce qui est
affirme autour du nombre.

1. **Elle ne dit pas lequel mesure « mieux » la contrainte fonctionnelle.** Elle compare
   deux predicteurs sur une tache de classement de variants ClinVar, rien de plus.
2. **Elle ne departage pas les deux voies d'alignement**, et un desaccord entre elles ne
   dirait pas laquelle se trompe : aucune n'est une verite de terrain. L'accord est
   maintenant mesure au plancher d'orthologues, loin de lui, et sur une grille de bandes
   couvrant tout le perimetre. La regle d'equivalence pre-enregistree rend une bande, mais
   les bandes inferieures a celle-la **ne pouvaient pas** etre jugees equivalentes, leur
   intervalle etant plus large que la marge a lui seul : la ou le perimetre est le plus
   mince, la regle ne tranche pas a cette taille d'echantillon. Trois bandes
   intermediaires ont depuis ete recensees, deux d'entre elles en entier, ce qui a
   deplace la reponse sur deux points et pas sur un troisieme. Premierement, les parts
   mesurees sur 60 genes tires etaient fausses dans les deux sens, de dix points sur une
   bande et de moins de dix sur les deux autres, au point d'inverser l'ordre de deux
   bandes : la courbe de la grille ne suffit pas a ordonner les bandes. *(Correction du
   2026-12-22 : cette phrase disait « fausses de plus de dix points », au pluriel, ce qui
   ne vaut que pour une des trois bandes recensees — les deux autres se deplacent de moins
   de dix points. L'inversion d'ordre, elle, est bien etablie.)* Deuxiemement, pour les deux bandes les plus basses recensees,
   l'indecidabilite est desormais chiffree et definitive — il faudrait plus de genes
   qu'elles n'en contiennent —, alors que la bande au-dessus, elle, a bien ete jugee
   equivalente sur une mesure assez fine pour cela. Troisiemement, et c'est ce qui n'a pas
   bouge, rien de cela ne dit laquelle des deux voies se trompe la ou elles different. La
   question « a partir de combien d'orthologues les deux voies se rejoignent-elles ? »
   reste donc ouverte au-dessous de la bande tranchee, et definitivement hors de portee de
   cette regle pour deux des bandes basses.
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
`07_verifie_rapport07.py`. Il ne se contente pas de retrouver
le nombre quelque part : `06_tables07.py` le rattache a la cle de `results/*.json` dont il
est la mise en forme, et le verificateur reparcourt cette cle, relit la valeur et refait la
mise en forme au lieu de croire le manifeste. **Il etablit donc qu'un nombre vient de cette
cle-la, jamais que cette cle est la BONNE pour la phrase qui l'entoure** — c'est exactement
par la que deux des defauts ci-dessus sont passes, et c'est une relecture adverse qui les a
trouves, pas ce controle. La
prose vit dans `rapport-07-source.md` et les tableaux y sont inseres par
`08_assemble07.py` : aucun tableau n'est recopie a la main.

```powershell
python -I scripts/01_telecharge_dumps.py      # dumps Compara, somme de controle, atomique
python -I scripts/02_valide_panel.py          # comparaison de la voie sur le panel
python -I scripts/03_conservation_genome.py   # scores de conservation, tout le perimetre
python -I scripts/04_evaluate07.py            # les cinq comparaisons, bootstrap par gene
python -I scripts/05_ic_tailles07.py          # IC des differences entre tailles, et H4a-H4b
python -I scripts/10_accord_voies07.py        # accord des deux voies, variant par variant
python -I scripts/12_accord_plancher07.py     # accord au plancher d'orthologues (REST)
python -I scripts/13_banc_seuils07.py         # banc d'essai de la regle, AVANT l'amendement
python -I scripts/14_convergence_voies07.py   # a partir de quelle bande les voies se rejoignent
python -I scripts/15_recensement_bandes07.py  # recensement des bandes B2 a B4 et loi d'echelle
python -I scripts/11_variances_genes_h2.py    # ce qui entre dans l'intervalle de H2
python -I scripts/06_tables07.py              # tableaux de ce rapport
python -I scripts/08_assemble07.py            # assemblage du rapport
python -I scripts/07_verifie_rapport07.py     # controle des chiffres
```
