# Rejoue tout le benchmark depuis zero, dans l'ordre.
# Les donnees (ClinVar, UniProt, poids ESM-2) sont telechargees par les scripts
# et ne sont jamais commitees. Compter ~40 min a froid, dont l'essentiel en
# telechargement (ClinVar 460 Mo, ESM-2 3B ~11 Go).
$ErrorActionPreference = "Stop"
$py = ".\.venv\Scripts\python.exe"
$env:HF_HOME = "$PWD\data\hf_cache"
$env:HF_HUB_DISABLE_SYMLINKS_WARNING = "1"

Write-Host "`n[0/5] Verification du GPU (sm_120)" -ForegroundColor Cyan
& $py -I scripts\00_check_gpu.py
if ($LASTEXITCODE -ne 0) { throw "GPU non fonctionnel : voir SETUP.md" }

Write-Host "`n[1/5] Telechargement des donnees publiques" -ForegroundColor Cyan
& $py -I scripts\01_download.py

Write-Host "`n[2/5] Construction du jeu d'evaluation" -ForegroundColor Cyan
& $py -I scripts\02_build_dataset.py

Write-Host "`n[3/5] Scoring ESM-2 (650M puis 3B)" -ForegroundColor Cyan
& $py -I scripts\03_score_esm.py --model facebook/esm2_t33_650M_UR50D --batch-size 8
& $py -I scripts\03_score_esm.py --model facebook/esm2_t36_3B_UR50D  --batch-size 4

Write-Host "`n[4/5] Lignes de base et null d'identite de gene" -ForegroundColor Cyan
& $py -I scripts\04_baselines.py

Write-Host "`n[5/5] Evaluation, verdicts et figures" -ForegroundColor Cyan
& $py -I scripts\05_evaluate.py

Write-Host "`nTermine. Resultats dans results\, rapport dans rapport-01-benchmark.md" -ForegroundColor Green
