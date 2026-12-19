# Analyse 04 - asymetrie temporelle. Aucun GPU, aucun modele.
# Environ deux heures, dont l'essentiel en bootstraps groupes.
# 01 telecharge 1,79 Go d'archives et s'arrete si la taille recue n'est pas celle annoncee.
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
$py = "..\.venv\Scripts\python.exe"
if (-not $env:BENCH_DATA_DIR) { $env:BENCH_DATA_DIR = (Resolve-Path "..\data").Path }
foreach ($s in @("01_download04", "02_census04", "03_temporel", "04_scission2024",
                 "07_contrainte", "08_fenetre", "09_agregats", "10_tables04",
                 "11_verifie_rapport04", "12_figures04")) {
    Write-Host "=== $s ===" -ForegroundColor Cyan
    & $py -I "scripts\$s.py"
    if ($LASTEXITCODE -ne 0) { throw "$s a echoue" }
}
