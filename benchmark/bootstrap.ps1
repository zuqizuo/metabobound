param([string]$RscriptPath = '', [string]$Python = 'python')
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $projectRoot
New-Item -ItemType Directory -Force .runtime/vendor | Out-Null
if (-not (Test-Path .runtime/vendor/BAUM)) {
    git clone https://github.com/guoxuan-ma/BAUM.git .runtime/vendor/BAUM
    git -C .runtime/vendor/BAUM checkout 4c94fc0fa9df1882099811f83d2fe654ed1a0885
}
if (-not (Test-Path .runtime/vendor/metapone)) {
    git clone https://github.com/tianwei-yu/metapone.git .runtime/vendor/metapone
    git -C .runtime/vendor/metapone checkout a854cf41e0743894176d0f698bbe0979eb827565
}
if (-not (Test-Path .runtime/core_env/Scripts/python.exe)) {
    & $Python -m venv .runtime/core_env
}
$analysisPython = Join-Path $projectRoot '.runtime/core_env/Scripts/python.exe'
& $analysisPython -m pip install -r requirements-tested.txt
& $analysisPython -m pip install --no-deps -r benchmark/requirements-validation.txt
& $analysisPython -m pip install --target .runtime/python_baselines mummichog==2.7.0 pyreadr==0.5.9 numpy==2.5.4 scipy==1.18.1 networkx==3.7 matplotlib==3.11.2
& $analysisPython -m pip install --no-deps --target .runtime/diagnostics arviz-stats==1.3.3
& $analysisPython -m pip install '.[report]'
if (-not $RscriptPath) {
    $foundR = Get-Command Rscript.exe -ErrorAction SilentlyContinue
    if ($foundR) { $RscriptPath = $foundR.Source }
    else {
        $RscriptPath = Get-ChildItem 'C:/Program Files/R' -Filter Rscript.exe -Recurse | Sort-Object FullName -Descending | Select-Object -First 1 -ExpandProperty FullName
    }
}
if (-not $RscriptPath) { throw 'Rscript was not found. Supply -RscriptPath with an installed R interpreter.' }
& $RscriptPath benchmark/install.R
& $analysisPython benchmark/acquire.py
& $RscriptPath benchmark/export_author.R
& $RscriptPath benchmark/export_spike.R
& $analysisPython benchmark/prepare.py
& $analysisPython benchmark/standard_panel.py
if (-not (Test-Path data/reference/structure_crosswalk.csv)) {
    & $analysisPython benchmark/structure_crosswalk.py
    & $analysisPython benchmark/standard_panel.py
}
Write-Output 'Inputs and baseline environments prepared. Follow benchmark/README.md for analysis commands.'
