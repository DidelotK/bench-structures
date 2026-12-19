# SETUP — environnement reproductible (RTX 5090 / Blackwell sm_120)

**Environnement de reference : WSL2, Ubuntu 24.04, Python 3.12.3.**
Machine hote : Windows 11, RTX 5090 32 Go, driver 617.42. Valide le 2026-12-19.

Un environnement Windows natif reste decrit en section 5 : il fonctionne et donne des
resultats identiques, mais il demande un contournement que WSL2 evite (section 4).

---

## 1. Le probleme Blackwell, en clair

La RTX 5090 est une puce **Blackwell**, de *compute capability* **sm_120**. Un binaire
CUDA ne contient que les kernels compiles pour une liste d'architectures donnee. Les
roues PyTorch anterieures a CUDA 12.8 ont ete compilees jusqu'a sm_90 (Hopper) : sur une
5090 elles s'installent sans erreur, `torch.cuda.is_available()` **renvoie `True`**, puis
le premier kernel lance echoue avec

```
CUDA error: no kernel image is available for execution on the device
```

ou, selon les bibliotheques, retombe silencieusement sur le CPU. C'est le piege :
`is_available()` ne teste que la visibilite du device par le driver, pas la presence de
kernels executables. **Il ne faut jamais s'y fier seul.**

## 2. Installation (WSL2)

Prerequis cote Windows : un driver NVIDIA recent (617.42 ici). **Aucun driver ni toolkit
CUDA ne s'installe dans la distribution** — WSL2 expose `libcuda.so` depuis l'hote via
`/usr/lib/wsl/lib`. Installer un driver Linux dans la distro casserait ce mecanisme.

```bash
# Le depot reste cote Windows, les donnees et le venv cote Linux (voir section 3)
mkdir -p ~/bench-structures && cd ~/bench-structures
python3 -m venv .venv
./.venv/bin/python -m pip install --upgrade pip
./.venv/bin/python -m pip install torch --index-url https://download.pytorch.org/whl/cu128
./.venv/bin/python -m pip install -r /mnt/c/.../bench-structures/requirements.txt
```

Le point essentiel est `--index-url https://download.pytorch.org/whl/cu128`. Sans lui, pip
prend la roue par defaut de PyPI, qui n'est pas garantie de couvrir sm_120. L'index `cu128`
fournit ici **torch 2.11.0+cu128**, dont la liste d'architectures est :

```
['sm_75', 'sm_80', 'sm_86', 'sm_90', 'sm_100', 'sm_120']
```

`sm_120` y figure : les kernels existent pour cette carte.

## 3. Ou vivent le code et les donnees, et pourquoi

| Quoi | Ou | Pourquoi |
|---|---|---|
| depot git, scripts, `results/`, rapport | **`/mnt/c/...` (Windows)** | reste lisible et editable par les outils Windows, et cliquable |
| venv, `data/` (ClinVar, poids ESM-2, scores) | **`~/bench-structures/` (ext4)** | les I/O sur `/mnt/c` passent par la couche d'interoperabilite et sont lentes |

Le deplacement se fait par une variable d'environnement, pas par un lien symbolique
(un lien cree depuis Linux sur `/mnt/c` n'est pas suivi par les outils Windows) :

```bash
export BENCH_DATA_DIR=$HOME/bench-structures/data
```

Sans cette variable, le comportement est inchange : les donnees vont dans `<depot>/data`.
Voir `scripts/paths.py`.

## 4. Pourquoi WSL2 plutot que Windows natif

Sous Windows, le **controle d'application** (Smart App Control / WDAC) bloque l'import des
extensions compilees fraichement installees :

```
ImportError: DLL load failed while importing _tools:
Une strategie de controle d'application a bloque ce fichier.
```

Rencontre successivement sur `scipy.sparse.csgraph._tools`,
`sklearn.metrics._pairwise_distances_reduction._sorting` et `Bio.Align._aligncore`, dans un
venv neuf. **Le blocage n'est pas systematique et peut disparaitre au second import du meme
fichier** : les echecs sont donc **intermittents**, ce qui est plus couteux a diagnostiquer
qu'un echec franc — on croit avoir corrige quelque chose alors qu'on a seulement rejoue.

Sous WSL2, ces trois imports passent a chaque fois (verifie sur trois processus successifs).

**Un choix qui reste, et qui n'est plus une contrainte.** Les metriques (AUROC, AUPRC,
rangs avec ex aequo, validation croisee) sont ecrites en **numpy pur**, et BLOSUM62 est
inscrite en clair dans `scripts/04_baselines.py`, verifiee par symetrie et contre des
valeurs publiees. C'etait au depart un contournement du blocage Windows. **Le motif a
disparu, le choix est conserve** : un harnais sans dependance a scipy, scikit-learn ou
biopython est plus facile a rejouer dans dix ans qu'un harnais qui les epingle, et les
assertions qui le valident sont deja ecrites. `scripts/metrics.py` recoupe malgre tout ses
resultats avec scikit-learn quand il est disponible, et saute proprement ce controle sinon.

## 5. Windows natif, si besoin

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cu128
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\run_all.ps1
```

Fonctionne et donne des resultats **identiques** (section 7). Il faut seulement s'attendre
au blocage decrit en section 4 si l'on reintroduit scipy, scikit-learn ou biopython. Le
debloquer est un reglage machine (Securite Windows > Controle des applications), a la main
de l'utilisateur ; ce depot ne le requiert pas.

## 6. Verification du GPU (obligatoire avant tout calcul)

```bash
BENCH_DATA_DIR=$HOME/bench-structures/data ~/bench-structures/.venv/bin/python -I scripts/00_check_gpu.py
```

Le script ne se contente pas de `is_available()`. Il lance de **vrais kernels** et verifie
leur resultat :

| Controle | Ce qu'il attrape |
|---|---|
| `sm_120` present dans `torch.cuda.get_arch_list()` | la roue n'a pas ete compilee pour Blackwell |
| GEMM fp32 compare au resultat CPU | kernel absent, ou resultat faux |
| GEMM fp16 et bf16 | chemins kernel distincts, utilises par les modeles proteiques |
| `scaled_dot_product_attention` fp16 | le coeur d'un transformer : attention et softmax |
| Debit mesure (seuil 5 TFLOPS) | **repli CPU silencieux** — un CPU plafonne ~0,5 TFLOPS |
| Allocation de 8 Gio de VRAM | VRAM reellement adressable |

Le controle de debit est celui qui compte le plus : c'est le seul qui distingue un calcul
reellement fait sur le GPU d'un calcul retombe sur le CPU sans erreur.

### Resultats obtenus (2026-12-19)

| | WSL2 / Ubuntu 24.04 | Windows 11 natif |
|---|---|---|
| Python | 3.12.3 | 3.12.10 |
| torch | 2.11.0+cu128 | 2.11.0+cu128 |
| compute capability | sm_120 | sm_120 |
| GEMM fp32 vs CPU | erreur max 4,10e-05 | erreur max 4,29e-05 |
| **debit fp16 (GEMM 4096)** | **196,2 TFLOPS** | **211,4 TFLOPS** |
| VRAM | 31,8 Gio | 31,8 Gio |

Les deux excluent tout repli CPU (facteur ~400). WSL2 coute environ **7 %** de debit, ce
qui est le prix normal de la couche de passage. Rapports machine :
`results/gpu_check.json` (WSL2, courant) et `results/gpu_check_windows.json` (archive).

## 7. Verification des metriques, et reproduction croisee

Le bootstrap tourne sur GPU (10 000 reechantillonnages). Un portage GPU silencieusement
faux coutant plus cher qu'un calcul lent, `metrics.py` compare les chemins GPU et CPU
avant toute production de chiffres :

```bash
~/bench-structures/.venv/bin/python -I scripts/metrics.py
```

Cas couverts : AUROC calculables a la main, scores continus, **forts ex aequo** (le vrai
risque : BLOSUM62 ne prend que ~20 valeurs distinctes, et une mauvaise gestion des rangs
moyens fausserait l'AUROC), classes desequilibrees 95/5, petits effectifs, reproductibilite
du bootstrap a seed fixe. Tous les calculs de rangs sont en **float64**. `05_evaluate.py`
relance ce test au demarrage et s'arrete s'il echoue.

**Resultats.** Ecart GPU/CPU de **0,00e+00** sur tous les cas, sous les deux systemes. Sous
WSL2, le recoupement supplementaire avec scikit-learn donne egalement **0,00e+00** sur
l'AUROC et l'AUPRC — controle impossible sous Windows a cause du blocage de la section 4.

**Reproduction croisee Windows / WSL2**, apres normalisation des fins de ligne :

| Sortie | Resultat |
|---|---|
| MD5 de `variant_summary.txt.gz` apres recopie sur ext4 | `2695614285848a7e59f03cce90280fc3`, inchange |
| `results/dataset_filtering.json` (9 364 263 lignes ClinVar parsees) | **identique** |
| `results/dataset_composition.json` | **identique** |
| `data/processed/variants.csv` (MD5) | `91ec5a96141c4e054043990f1b36b23a` des deux cotes |
| `results/metrics_*.json`, `results/verdicts.json` (a scores donnes) | **identiques**, ecart max 0,00e+00 |
| **scores ESM-2 650M rejoues sous Linux** | **PAS identiques** — voir ci-dessous |

**L'inference fp16 n'est pas reproductible au bit pres entre systemes.** En rejouant
`03_score_esm.py` sous WSL2, 3,9 % seulement des log-odds sont strictement identiques a
ceux de Windows ; ecart median 3,9e-03, **ecart maximal 8,2e-02**. Le choix des noyaux
cuBLAS et l'ordre des reductions different d'un systeme a l'autre, et le fp16 n'a pas la
marge pour l'absorber. Ce n'est pas un defaut du harnais : c'est une propriete du calcul
GPU en demi-precision, et elle vaut aussi d'une version de pilote a l'autre.

**Consequence chiffree** : l'AUROC poolee passe de 0,909685586676 a 0,909692435262
(**6,8e-06**), l'ecart maximal sur une AUROC par gene est de 6,8e-04, la mediane
intra-gene bouge de 4,7e-05. La marge la plus serree entre un resultat et son seuil
pre-enregistre etant de 0,0202, la variabilite inter-plateforme est environ **2 000 fois**
plus petite. Aucun verdict ne bascule.

**En revanche, l'inference est deterministe *a l'interieur* d'un meme systeme** : rejouer
`03_score_esm.py` sous Windows redonne des metriques strictement identiques au passage
precedent. La non-reproductibilite est donc **inter-plateforme**, pas aleatoire — un meme
poste rend les memes chiffres, ce qui suffit a la verification locale.

**A qui veut une reproductibilite au bit pres entre systemes** : scorer en float32 plutot qu'en fp16
(environ deux fois plus lent et deux fois plus de VRAM, soit ~3,2 Gio pour le 650M), ou
comparer les resultats a la troisieme decimale plutot qu'a la douzieme. Ce depot a choisi
le fp16 et documente l'ecart, plutot que de promettre une identite qu'il ne tient pas.

**Performance comparee du scoring** (9 651 positions masquees, ESM-2 650M) : **196 s sous
Windows** (49,3 positions/s) contre **147 s sous WSL2** (65,7 positions/s). WSL2 est ~33 %
plus rapide sur l'inference malgre ses 7 % de debit GEMM en moins — la surcharge de
lancement de noyaux est moindre sous Linux.

## 8. Note NumPy

PyTorch emet `Failed to initialize NumPy` s'il est importe avant l'installation de NumPy.
C'est inoffensif (il bascule sur ses propres conversions) mais cela masque des erreurs :
installer `requirements.txt` avant de lancer quoi que ce soit.

## 9. Ce qui n'a PAS ete teste

- `flash-attn` et `xformers` : non utilises ici. Au 2026-12-19 leurs roues precompilees
  pour sm_120 restent irregulieres ; PyTorch 2.11 fournit deja une SDPA efficace.
- Compilation `torch.compile` / Triton sur sm_120 : non utilisee dans ce harnais.
- Multi-GPU : une seule carte.
- `scripts/01_download.py` n'a pas ete rejoue sous WSL2 : ClinVar est un fichier vivant,
  et le retelecharger aurait pu renvoyer une version plus recente, donc un MD5 different.
  Le fichier a ete recopie et son MD5 verifie identique.

## 10. Versions figees

`requirements.txt` (Windows) et `results/environment.json`, genere a chaque evaluation.
Les versions scientifiques sont identiques sous les deux systemes : torch 2.11.0+cu128,
numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2, transformers 5.27.1.
