$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
$env:PYTHONUTF8 = "1"; $env:PYTHONPATH = "."; $py = ".venv\Scripts\python.exe"
& $py -m src.data_io.fetch_static; if ($LASTEXITCODE) { exit 1 }; & $py -m src.data_io.fetch_mast
exit $LASTEXITCODE
