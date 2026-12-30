$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
$env:PYTHONUTF8 = "1"; $env:PYTHONPATH = "."; $py = ".venv\Scripts\python.exe"
& $py -m uvicorn api.main:app --port 8000
exit $LASTEXITCODE
