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

<!--T1-->

## 2. La voie en masse est comparee a la methode publiee avant d'etre utilisee

Le principe etait ecrit avant la mesure : la nouvelle voie ne remplace l'ancienne que si
elle **reproduit ses chiffres publies** sur le perimetre ou l'ancienne a ete validee. Le
critere, la marge et la regle de repli sont dans le pre-enregistrement ; aucun des trois
n'a ete touche depuis, et l'historique du depot le montre.

<!--T2-->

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

<!--T10-->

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

<!--T12-->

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

<!--T13-->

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

<!--T14-->

### La precision s'achete-t-elle en ajoutant des genes

Cette question a ete posee parce que la reponse qu'on lui avait donnee sans la mesurer a
servi a abandonner une regle. La mesure dit le contraire de ce qui avait ete suppose, et ce
rapport le signale plutot que de le laisser passer.

<!--T15-->

## 3. Le perimetre reellement couvert

<!--T3-->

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

<!--T9-->

Ce bilan dit **ou** partent les variants, pas si ceux qui partent ressemblent a ceux qui
restent. Les deux declarations ci-dessus tiennent entierement : un compte qui boucle ne
corrige pas un manquant non aleatoire, il le rend seulement visible.

## 4. Les six predicteurs

<!--T4-->

## 5. Les cinq comparaisons

<!--T5-->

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

<!--T8-->

Noter enfin le perimetre reel de ces deux hypotheses : **1 738 genes sur 6 417**,
selectionnes par une regle qui depend des etiquettes — il faut au moins un pathogene et un
benin. Le bootstrap rechantillonne ces grappes-la et ne corrige pas cette selection. Une
conclusion tiree d'ici ne porte donc pas sur le perimetre entier de l'analyse.

## 6. Sensibilite au seuil de profondeur de colonne

<!--T6-->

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

<!--T7-->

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

<!--T11-->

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
