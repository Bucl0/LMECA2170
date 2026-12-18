#!/usr/bin/env bash
# Usage: ./run_terrains.sh        (from the repo root)
EXE="$(pwd)/code/build/exec/4_complete_project"
mkdir -p results
for tr in 0 1 2 3; do
  d="results/terrain_$tr"
  rm -rf "$d"; mkdir -p "$d"
  echo "=== terrain $tr ==="
  ( cd "$d" && timeout 1800 "$EXE" --dam-break --terrain $tr -T 1 -dt 0.1 -o 1.0 \
        > run.log 2>&1 ; echo "exit: $?" )
  ls "$d/snaps"
done
python3 plot_terrains.py