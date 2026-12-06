#!/bin/zsh
# Writes research/out/gate/gate.json, then copies research/out into the booted simulator's app container
# (Application Support/OpenAstro/Exports). Local only. Usage: viz/tools/stage_exports.sh [udid|booted]
set -e
ROOT=/Users/hunter/Dev/OpenAstro
mkdir -p "$ROOT/research/out/gate"
python3 "$ROOT/harness/ledger.py" gate --json > "$ROOT/research/out/gate/gate.json"
DEV=${1:-booted}
C=$(xcrun simctl get_app_container "$DEV" org.dicyaninlabs.openastro data)
DST="$C/Library/Application Support/OpenAstro/Exports"
mkdir -p "$DST"
for d in H001 H002 H004 H005 H010 H019 scan_volume gate; do
  rm -rf "$DST/$d"; cp -R "$ROOT/research/out/$d" "$DST/$d"
done
echo "staged to $DST"
