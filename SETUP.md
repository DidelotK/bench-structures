# SETUP — environnement reproductible (RTX 5090 / Blackwell sm_120)

Machine de reference : Windows 11, RTX 5090 32 Go, driver 617.42, Python 3.12.10.
Date de validation : 2026-12-19.

## Le probleme Blackwell, en clair

La RTX 5090 est une puce **Blackwell**, de *compute capability* **sm_120**. Un binaire
CUDA ne contient que les kernels compiles pour une liste d'architectures donnee. Les
roues PyTorch anterieures a CUDA 12.8 ont ete compilees jusqu'a sm_90 (Hopper) : sur une
5090 elles s'installent sans erreur, `torch.cuda.is_available()` **renvoie `True`**, puis
le premier kernel lance echoue avec

```
CUDA error: no kernel image is available for execution on the device
```

ou, pire selon les bibliotheques, retombe silencieusement sur le CPU. C'est le piege :
`is_available()` ne teste que la visibilite du device par le driver, pas la presence de
kernels executables. **Il ne faut jamais s'y fier seul.**

## Procedure qui fonctionne

```powershell
cd C:\Users\PC\Workspace\recherche-bio\bench-structures
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cu128
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

Le point essentiel est `--index-url https://download.pytorch.org/whl/cu128`. Sans lui,
pip prend la roue par defaut de PyPI, qui n'est pas garantie de couvrir sm_120.
L'index `cu128` fournit ici **torch 2.11.0+cu128**, dont la liste d'architectures est :

```
['sm_75', 'sm_80', 'sm_86', 'sm_90', 'sm_100', 'sm_120']
```

`sm_120` y figure : les kernels existent pour cette carte.

## Verification (obligatoire avant tout calcul)

```powershell
.\.venv\Scripts\python.exe -I scripts\00_check_gpu.py
```

Le script ne se contente pas de `is_available()`. Il lance de **vrais kernels** et
verifie leur resultat :

| Controle | Ce qu'il attrape |
|---|---|
| `sm_120` present dans `torch.cuda.get_arch_list()` | la roue n'a pas ete compilee pour Blackwell |
| GEMM fp32 compare au resultat CPU | kernel absent, ou resultat faux |
| GEMM fp16 et bf16 | chemins kernel distincts du fp32, utilises par les modeles proteiques |
| `scaled_dot_product_attention` fp16 | le coeur d'un transformer : attention et softmax |
| Debit mesure (seuil 5 TFLOPS) | **repli CPU silencieux** — un CPU plafonne ~0,5 TFLOPS |
| Allocation de 8 Gio de VRAM | VRAM reellement adressable |

Le controle de debit est celui qui compte le plus : c'est le seul qui distingue un calcul
reellement fait sur le GPU d'un calcul retombe sur le CPU sans erreur.

### Resultat obtenu sur cette machine (2026-12-19)

```
torch 2.11.0+cu128 / cuda build 12.8
device NVIDIA GeForce RTX 5090, compute capability sm_120
arch list ['sm_75','sm_80','sm_86','sm_90','sm_100','sm_120']
GEMM fp32 512x512 correct (erreur max 4.29e-05)
GEMM fp16, bf16, SDPA fp16 : OK
debit : 211.4 TFLOPS fp16 (GEMM 4096)
VRAM : 8.0 Gio alloues puis liberes / 31.8 Gio totaux
=> GPU pleinement fonctionnel (kernels sm_120 executes)
```

211 TFLOPS fp16 est coherent avec une RTX 5090 et exclut tout repli CPU (facteur ~400).
Le rapport machine est dans `results/gpu_check.json`.

## Note NumPy

PyTorch emet `Failed to initialize NumPy` s'il est importe avant l'installation de NumPy.
C'est inoffensif (il bascule sur ses propres conversions) mais cela masque des erreurs :
installer `requirements.txt` avant de lancer quoi que ce soit.

## Piege rencontre : le controle d'application de Windows bloque les .pyd neufs

Au premier import d'une extension compilee fraichement installee, Python a echoue avec :

```
ImportError: DLL load failed while importing _tools:
Une strategie de controle d'application a bloque ce fichier.
```

Rencontre successivement sur `scipy.sparse.csgraph._tools`,
`sklearn.metrics._pairwise_distances_reduction._sorting` et `Bio.Align._aligncore`. C'est
le controle d'application de Windows (Smart App Control / WDAC) qui evalue chaque `.pyd`
nouvellement ecrit.

**Le detail qui rend ce piege dangereux** : le blocage n'est pas systematique et peut
disparaitre au second import du meme fichier. Un harnais qui en depend echoue donc de
maniere **intermittente**, ce qui est bien pire qu'un echec franc — on croit avoir corrige
quelque chose alors qu'on a seulement rejoue.

**Choix retenu ici** : supprimer la dependance plutot que vivre avec. Les metriques
(AUROC, AUPRC, rangs avec ex aequo, validation croisee) sont en **numpy pur**, et BLOSUM62
est ecrite en clair dans `scripts/04_baselines.py`, verifiee par symetrie et contre des
valeurs publiees. `scripts/metrics.py` tente malgre tout un recoupement avec scikit-learn
et le saute proprement s'il est indisponible. Le harnais ne depend donc ni de scipy, ni de
scikit-learn, ni de biopython pour produire un chiffre.

Si vous preferez debloquer plutot que contourner, c'est un reglage machine
(Securite Windows > Controle des applications), a la main de l'utilisateur.

## Verification du chemin GPU des metriques

Le bootstrap tourne sur GPU (10 000 reechantillonnages x 6 predicteurs x plusieurs genes).
Un portage GPU silencieusement faux coutant plus cher qu'un calcul lent, `metrics.py`
compare les deux chemins avant toute production de chiffres :

```powershell
.\.venv\Scripts\python.exe -I scripts\metrics.py
```

Cas couverts : AUROC calculables a la main, scores continus, **forts ex aequo** (le vrai
risque : BLOSUM62 ne prend que ~20 valeurs distinctes, et une mauvaise gestion des rangs
moyens fausserait l'AUROC), classes desequilibrees 95/5, petits effectifs, et
reproductibilite du bootstrap a seed fixe. Tous les calculs de rangs sont en **float64**.
Resultat obtenu : ecart GPU/CPU de **0,00e+00** sur tous les cas.

`scripts/05_evaluate.py` relance ce test au demarrage et s'arrete s'il echoue.

## Versions figees

Voir `requirements.txt` (versions exactes) et `results/environment.json`
(genere par `scripts/00_check_gpu.py` et `scripts/05_evaluate.py`).

## Ce qui n'a PAS ete teste

- `flash-attn` et `xformers` : non utilises ici. Au 2026-12-19 leurs roues precompilees
  pour sm_120 restent irregulieres ; PyTorch 2.11 fournit deja une SDPA efficace.
- Compilation `torch.compile` / Triton sur sm_120 : non utilisee dans ce harnais.
- Multi-GPU : une seule carte.
