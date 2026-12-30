$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
.venv\Scripts\python.exe -m http.server 3000 --bind 127.0.0.1 --directory web\out
exit $LASTEXITCODE
