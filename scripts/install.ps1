$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
$env:PYTHONUTF8 = "1"; $env:PYTHONPATH = "."; $py = ".venv\Scripts\python.exe"
uv venv --python 3.12 .venv; uv pip install --python .venv\Scripts\python.exe -r requirements.lock; Push-Location web; npm ci; Pop-Location
exit $LASTEXITCODE
