# Analyse 03 - PM5 contre frequence, phases 1 et 2.
# Aucun GPU, aucun modele. Environ une heure et demie, dont 40 minutes de
# permutations. La phase 2 (07) telecharge le VCF de ClinVar de la MEME version
# que le fichier tabulaire et s'arrete si le MD5 publie par le NCBI ne correspond pas.
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
$py = "..\.venv\Scripts\python.exe"
if (-not $env:BENCH_DATA_DIR) { $env:BENCH_DATA_DIR = (Resolve-Path "..\data").Path }
foreach ($s in @("01_census03", "02_composition", "03_nulls03", "04_h7_appariement",
                 "05_symetrie", "06_pvaleurs", "07_frequences",
                 "08_test_frequence", "09_tables03", "10_verifie_rapport03",
                 "11_figures03")) {
    Write-Host "=== $s ===" -ForegroundColor Cyan
    & $py -I "scripts\$s.py"
    if ($LASTEXITCODE -ne 0) { throw "$s a echoue" }
}
