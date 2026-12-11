# Install (or update) and run an lmc-transits worker on Windows. Served by the coordinator:
#
#   iwr http://<coordinator-host>:8770/bootstrap/worker.ps1 -OutFile worker.ps1
#   $env:LMC_TOKEN = "<token>"; powershell -ExecutionPolicy Bypass -File .\worker.ps1 --slots 8
#
# Needs Tailscale running on this PC. GPU use needs an NVIDIA driver (nvidia-smi on PATH).
$ErrorActionPreference = "Stop"
$Coord = if ($env:LMC_COORDINATOR) { $env:LMC_COORDINATOR } else { "__COORDINATOR__" }
$Base = Join-Path $env:LOCALAPPDATA "lmc-transits"
$Venv = Join-Path $Base "venv"
$Conf = Join-Path $env:USERPROFILE ".config\lmc-transits"
New-Item -ItemType Directory -Force -Path $Conf | Out-Null
if ($env:LMC_TOKEN) { Set-Content -Path (Join-Path $Conf "token") -Value $env:LMC_TOKEN -NoNewline }
if (-not (Test-Path (Join-Path $Conf "token"))) { throw "No token: set `$env:LMC_TOKEN first." }

if (-not (Get-Command uv -ErrorAction SilentlyContinue)) {
  powershell -ExecutionPolicy Bypass -c "irm https://astral.sh/uv/install.ps1 | iex"
  $env:Path = "$env:USERPROFILE\.local\bin;$env:Path"
}
$Py = Join-Path $Venv "Scripts\python.exe"
if (-not (Test-Path $Py)) { uv venv --python 3.12 $Venv }
$Extra = ""
if (Get-Command nvidia-smi -ErrorAction SilentlyContinue) { $Extra = "[gpu]" }

while ($true) {
  $Wheel = (Invoke-RestMethod "$Coord/dist/info").wheel
  uv pip install --python $Py --quiet --reinstall-package lmc-transits "lmc-transits$Extra @ $Coord/dist/$Wheel"
  & (Join-Path $Venv "Scripts\lmc.exe") --coordinator $Coord worker --auto-update @args
  if ($LASTEXITCODE -ne 75) { exit $LASTEXITCODE }
  Write-Host "updating worker..."
}
