# Analyse 02 - recensement des positions mixtes sur ClinVar entier.
# Aucun GPU, aucun modele. Duree totale : environ 20 minutes, dont 12 de permutations.
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
$py = "..\.venv\Scripts\python.exe"
# Reutilise le ClinVar de l'analyse 01 : le script verifie son MD5 et s'arrete s'il differe.
if (-not $env:BENCH_DATA_DIR) {
    $env:BENCH_DATA_DIR = (Resolve-Path "..\data").Path
}
foreach ($s in @("01_download_proteome", "02_census", "03_nulls", "04_null_local",
                 "05_figures", "06_tables", "07_verifie_rapport")) {
    Write-Host "=== $s ===" -ForegroundColor Cyan
    & $py -I "scripts\$s.py"
    if ($LASTEXITCODE -ne 0) { throw "$s a echoue" }
}
