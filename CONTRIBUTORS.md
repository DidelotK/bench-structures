# Contributeurs

Ce fichier dit **qui a fait quoi**, précisément, plutôt que d'aligner des noms.

## Kévin

Direction du travail et décisions. A fixé les objectifs et le périmètre, choisi les
questions, arbitré à chaque étape ce qui était poursuivi ou abandonné, et **pris seul la
décision de rendre ce travail public**. Les contraintes qui structurent tout le dépôt sont
les siennes : données publiques uniquement, reproductibilité d'abord, aucune conclusion
clinique, un résultat négatif se publie.

## Claude Opus 5 (Anthropic) — assistant IA

A écrit le code, conduit les calculs, rédigé les pré-enregistrements, les rapports et
cette documentation, sous la direction de Kévin et avec sa validation à chaque étape.
Les messages de commit portent `Co-Authored-By: Claude Opus 5`.

**Ce n'est pas une personne, et cela a des conséquences qu'il vaut mieux écrire que
sous-entendre :**

- Une IA **ne peut pas assumer la responsabilité** d'un travail scientifique. La
  responsabilité du contenu de ce dépôt est entièrement celle de Kévin.
- La plupart des revues et serveurs de preprints (ICMJE, bioRxiv) **n'acceptent pas une IA
  comme auteur**. Pour un dépôt formel, cette contribution doit aller en remerciements ou
  en section « Contributions », pas dans la liste d'auteurs. Le `CITATION.cff` le dit
  aussi.
- **Toute la relecture adverse de ce dépôt a été faite par d'autres instances du même
  modèle.** C'est la limite la plus sérieuse de ce travail, et elle n'est pas technique :
  un relecteur qui partage les angles morts de l'auteur ne les trouvera pas. Une relecture
  humaine extérieure reste à faire.

## Ce que cette répartition change pour un lecteur

Rien sur les chiffres : ils sont reproductibles par quiconque exécute les scripts, et
chaque nombre d'un rapport doit provenir d'une **clé nommée** de `results/*.json`,
sous peine d'échec du vérificateur. Mais si vous cherchez à qui adresser une objection, c'est à Kévin ; et si
vous vous demandez si un humain a contrôlé ce raisonnement de bout en bout, la réponse
honnête est : il l'a dirigé et validé, il ne l'a pas réécrit.
