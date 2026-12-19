# bench-structures — benchmark independant de modeles proteiques ouverts

Evaluation zero-shot de **ESM-2** sur la prediction de l'effet des variants faux-sens
dans des genes du cancer, a partir de **ClinVar** (donnees publiques uniquement).

Sous-projet de [`recherche-bio`](../README.md). Machine : RTX 5090 (Blackwell sm_120),
32 Go de VRAM, Windows 11, Python 3.12.

## Ce que ce depot contient

| Fichier | Role |
|---|---|
| [`SETUP.md`](SETUP.md) | Procedure PyTorch CUDA 12.8 validee pour Blackwell **sm_120**, et comment verifier qu'un kernel tourne vraiment sur le GPU plutot que de se fier a `torch.cuda.is_available()` |
| [`QUESTION.md`](QUESTION.md) | **Pre-enregistrement** : hypothese falsifiable, seuils de decision et criteres d'inclusion, figes avant tout calcul. Les amendements sont horodates et justifies |
| [`rapport-01-benchmark.md`](rapport-01-benchmark.md) | Le rapport : metriques par gene, comparaison aux valeurs publiees, analyse de circularite, limites |
| `scripts/` | Le harnais, rejouable de bout en bout |
| `results/` | Tous les chiffres, en JSON, produits par les scripts |

## Rejouer

Environnement de reference : **WSL2 / Ubuntu 24.04** (voir [`SETUP.md`](SETUP.md) pour
les raisons). Le depot reste cote Windows, les donnees et le venv vivent cote Linux.

```bash
mkdir -p ~/bench-structures && cd ~/bench-structures
python3 -m venv .venv
./.venv/bin/python -m pip install torch --index-url https://download.pytorch.org/whl/cu128
./.venv/bin/python -m pip install -r /mnt/c/.../bench-structures/requirements.txt
cd /mnt/c/.../bench-structures && ./run_all.sh
```

Windows natif fonctionne aussi et donne des resultats **identiques** (`.\run_all.ps1`) ;
voir SETUP.md section 5 pour la seule reserve.

`data/` est dans `.gitignore` : aucune donnee n'est commitee, tout est retelecharge par
`scripts/01_download.py` (ClinVar 460 Mo, sequences UniProt, poids ESM-2 depuis
Hugging Face). Les MD5 sont enregistres dans `results/data_provenance.json`.
Le repertoire de donnees se deplace par `BENCH_DATA_DIR` (voir `scripts/paths.py`).

## Principes

- **Seeds fixes** (0 partout), versions figees dans `requirements.txt`.
- **Aucun chiffre ecrit a la main** : tout ce que le rapport cite sort d'un script et
  se retrouve dans `results/*.json`.
- Le chemin GPU des metriques est valide contre un chemin CPU en float64
  (`python -I scripts/metrics.py`) avant toute production de chiffres.
- **Reproduction croisee** : le harnais a ete rejoue sous Windows et sous WSL2. Jeu de
  donnees, metriques et verdicts sont identiques des deux cotes (ecart max 0,00e+00).
- **Pas de conclusion clinique.** Ce depot evalue des modeles, pas des patients, et ne
  constitue en aucun cas un avis medical sur un variant particulier.

## Licence

Code sous licence MIT. Les donnees ClinVar et UniProt restent soumises a leurs conditions
d'utilisation respectives.
