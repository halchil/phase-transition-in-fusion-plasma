$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)
$env:PYTHONUTF8 = "1"; $env:PYTHONPATH = "."; $py = ".venv\Scripts\python.exe"
& $py -m theory.equations.build; & $py -m scripts.export_web; Push-Location web; npm run build; Pop-Location
exit $LASTEXITCODE
