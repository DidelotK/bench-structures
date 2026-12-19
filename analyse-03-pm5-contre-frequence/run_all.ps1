# Analyse 03 - PM5 contre frequence, phase 1.
# Aucun GPU, aucun modele. Environ une heure, dont 40 minutes de permutations.
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
$py = "..\.venv\Scripts\python.exe"
if (-not $env:BENCH_DATA_DIR) { $env:BENCH_DATA_DIR = (Resolve-Path "..\data").Path }
foreach ($s in @("01_census03", "02_composition", "03_nulls03", "04_h7_appariement",
                 "05_symetrie", "06_pvaleurs", "07_tables03", "08_verifie_rapport03",
                 "09_figures03")) {
    Write-Host "=== $s ===" -ForegroundColor Cyan
    & $py -I "scripts\$s.py"
    if ($LASTEXITCODE -ne 0) { throw "$s a echoue" }
}
