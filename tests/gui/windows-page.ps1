# CI only: start the container on Windows with packaging/windows/run-docker.bat, projects folder on the C: drive, and
# run an example and a newly drawn project through the page in Edge.
param([string]$Image = "birdsbeak-tcad:ci", [string]$Example = "ucbcmos161", [string]$Devices = "nmos_cap")
$ErrorActionPreference = "Stop"
# Docker Desktop turns C:\Users\... into the engine's path; a plain engine wants that path itself
New-Item -ItemType Directory -Force C:\tcad_projects | Out-Null
$env:TCAD_PROJECTS = "/mnt/c/tcad_projects"
$env:BIRDSBEAK_IMAGE = $Image
$env:BIRDSBEAK_VIEWER_TOKEN = "wafer-fab-page-test"
Start-Process cmd.exe -ArgumentList "/c packaging\windows\run-docker.bat > launcher.log 2>&1" -WindowStyle Hidden
foreach ($i in 1..120) {
    try { Invoke-WebRequest http://127.0.0.1:8765/fab.html -UseBasicParsing -TimeoutSec 5 | Out-Null; break } catch { Start-Sleep 1 }
}
# the launcher opens the page in the browser by itself (up to v0.47 it never did where localhost tries IPv6 first)
$opened = $false
foreach ($i in 1..60) {
    if (Get-CimInstance Win32_Process -Filter "Name='msedge.exe'" | Where-Object { $_.CommandLine -match "8765/fab.html" }) { $opened = $true; break }
    Start-Sleep -Milliseconds 500
}
"the launcher opened the browser: $opened"
Get-Content launcher.log
python -m pip install -q playwright
python tests/gui/drive_fab.py "http://localhost:8765/fab.html#t=wafer-fab-page-test" $Example out --devices $Devices --hours 0.6 --channel msedge
$code = $LASTEXITCODE
python tests/gui/drive_new_project.py "http://localhost:8765/fab.html#t=wafer-fab-page-test" out/new --channel msedge
if ($LASTEXITCODE) { $code = 1 }
if (-not $opened) { Write-Host "PROBLEM the launcher did not open the browser"; $code = 1 }
if (-not (Test-Path "C:\tcad_projects\$Example\runs\fab\report.html")) { Write-Error "no report in the projects folder on C:"; $code = 1 }
exit $code
