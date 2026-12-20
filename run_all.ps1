# Rejoue tout le benchmark depuis zero, dans l'ordre.
# Les donnees (ClinVar, UniProt, poids ESM-2) sont telechargees par les scripts
# et ne sont jamais commitees. Compter ~40 min a froid, dont l'essentiel en
# telechargement (ClinVar 460 Mo, ESM-2 3B ~11 Go).
$ErrorActionPreference = "Stop"

$py = ".\.venv\Scripts\python.exe"
$env:HF_HOME = "$PWD\data\hf_cache"
$env:HF_HUB_DISABLE_SYMLINKS_WARNING = "1"

# $ErrorActionPreference = "Stop" n'arrete PAS sur le code de retour d'un
# executable natif. Sans cette fonction, une etape qui meurt laissait la chaine
# continuer et produire un pipeline incomplet en silence - par exemple un benchmark
# a un seul modele si le scoring du 650M mourait.
function Invoke-Etape {
    param([string]$Libelle, [string[]]$Arguments)
    & $py @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "ETAPE EN ECHEC (code $LASTEXITCODE) : $Libelle. Chaine arretee ici pour ne pas produire de resultats partiels."
    }
}

Write-Host "`n[0/6] Verification du GPU (sm_120)" -ForegroundColor Cyan
Invoke-Etape 'scripts\00_check_gpu.py' @('-I', 'scripts\00_check_gpu.py')

Write-Host "`n[1/6] Telechargement des donnees publiques" -ForegroundColor Cyan
Invoke-Etape 'scripts\01_download.py' @('-I', 'scripts\01_download.py')

Write-Host "`n[2/6] Construction du jeu d'evaluation" -ForegroundColor Cyan
Invoke-Etape 'scripts\02_build_dataset.py' @('-I', 'scripts\02_build_dataset.py')

Write-Host "`n[3/6] Scoring ESM-2 (650M puis 3B)" -ForegroundColor Cyan
Invoke-Etape 'scripts\03_score_esm.py' @('-I', 'scripts\03_score_esm.py', '--model', 'facebook/esm2_t33_650M_UR50D', '--batch-size', '8')
Invoke-Etape 'scripts\03_score_esm.py' @('-I', 'scripts\03_score_esm.py', '--model', 'facebook/esm2_t36_3B_UR50D', '--batch-size', '4')

Write-Host "`n[4/6] Lignes de base et null d'identite de gene" -ForegroundColor Cyan
Invoke-Etape 'scripts\04_baselines.py' @('-I', 'scripts\04_baselines.py')

Write-Host "`n[5/6] Evaluation, verdicts et figures" -ForegroundColor Cyan
Invoke-Etape 'scripts\05_evaluate.py' @('-I', 'scripts\05_evaluate.py')

Write-Host "`n[6/6] Corrections post-publication (section 8bis du rapport)" -ForegroundColor Cyan
Invoke-Etape 'scripts\08_heterogeneite.py' @('-I', 'scripts\08_heterogeneite.py')
Invoke-Etape 'scripts\09_bootstrap_grappe.py' @('-I', 'scripts\09_bootstrap_grappe.py')
Invoke-Etape 'scripts\10_tables_correction.py' @('-I', 'scripts\10_tables_correction.py')
Invoke-Etape 'scripts\11_corrige_metadonnees.py' @('-I', 'scripts\11_corrige_metadonnees.py')

Write-Host "`nTermine. Resultats dans results\, rapport dans rapport-01-benchmark.md" -ForegroundColor Green
