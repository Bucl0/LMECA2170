#!/usr/bin/env bash
# Usage: ./run_terrains.sh        (from any directory)
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
EXE="$ROOT/code/build/exec/4_complete_project"

if [[ ! -x "$EXE" ]]; then
  echo "Executable not found: $EXE" >&2
  echo "Build it first: cmake -S code -B code/build && cmake --build code/build -j" >&2
  exit 1
fi

cd "$ROOT"
mkdir -p results
for tr in 0 1 2 3; do
  d="results/terrain_$tr"
  rm -rf "$d"; mkdir -p "$d"
  echo "=== terrain $tr ==="
  ( cd "$d" && timeout 1800 "$EXE" --dam-break --terrain "$tr" -T 1 -dt 0.1 -o 1.0 \
        > run.log 2>&1 ) || { echo "Terrain $tr failed; see $d/run.log" >&2; exit 1; }
  ls "$d/snaps"
done
python3 "$ROOT/plot_terrains.py"
