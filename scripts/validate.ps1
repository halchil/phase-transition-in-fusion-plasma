$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
$env:PYTHONUTF8 = "1"; $env:PYTHONPATH = "."; $py = ".venv\Scripts\python.exe"
& $py -m src.analysis.validate
exit $LASTEXITCODE
