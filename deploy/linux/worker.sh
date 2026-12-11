#!/usr/bin/env bash
# Install (or update) and run an lmc-transits worker on Linux or macOS. Served by the coordinator:
#
#   curl -fsSL http://<coordinator-host>:8770/bootstrap/worker.sh -o worker.sh
#   LMC_TOKEN=<token> bash worker.sh [worker options, e.g. --slots 6]
#
# The worker code comes from the coordinator, so every machine runs the same version.
# When the coordinator's code changes, the worker drains, exits with code 75, and this
# loop reinstalls and restarts it.
set -euo pipefail
COORD="${LMC_COORDINATOR:-__COORDINATOR__}"
BASE="${LMC_HOME:-$HOME/.local/share/lmc-transits}"
VENV="$BASE/venv"
CONF="${LMC_CONFIG_DIR:-$HOME/.config/lmc-transits}"

if [ -n "${LMC_TOKEN:-}" ]; then
  mkdir -p "$CONF"; (umask 077; printf '%s\n' "$LMC_TOKEN" > "$CONF/token")
fi
[ -s "$CONF/token" ] || { echo "no token: set LMC_TOKEN=... (from ~/.config/lmc-transits/token on the coordinator)"; exit 1; }

if ! command -v uv >/dev/null 2>&1; then
  export PATH="$HOME/.local/bin:$PATH"
  command -v uv >/dev/null 2>&1 || curl -LsSf https://astral.sh/uv/install.sh | sh
fi
[ -x "$VENV/bin/python" ] || uv venv --python 3.12 "$VENV"

EXTRA=""
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then EXTRA="[gpu]"; fi

while true; do
  WHEEL=$(curl -fsS "$COORD/dist/info" | "$VENV/bin/python" -c 'import json,sys; print(json.load(sys.stdin)["wheel"])')
  uv pip install --python "$VENV/bin/python" --quiet --reinstall-package lmc-transits \
    "lmc-transits${EXTRA} @ $COORD/dist/$WHEEL"
  set +e
  "$VENV/bin/lmc" --coordinator "$COORD" worker --auto-update "$@"
  rc=$?
  set -e
  if [ "$rc" -ne 75 ]; then exit "$rc"; fi
  echo "updating worker…"
done
