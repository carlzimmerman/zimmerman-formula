#!/bin/sh
# QW5_G0B_SURFACE / qw5_surf_run.sh — the lane's runs.
#   6 null-arm cells (P1/C1, the frozen device) + 8 continuation cells
#   (MS, S1/S2; the direct logM_b = 10.75 benchmark and the 10.45/11.5 record cells).
# Each run's own capture lands in _scratch/log_<arm>_<footing>_<M>.out; the assembled
# table is qw5_surf_runs.out. Reproducible with python3 -I -B in this folder.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE"
mkdir -p _scratch
CASES="B canonical 9.0
B canonical 10.45
B canonical 11.5
B alt 9.0
B alt 10.45
B alt 11.5
MS canonical 9.0
MS canonical 10.45
MS canonical 10.75
MS canonical 11.5
MS alt 9.0
MS alt 10.45
MS alt 10.75
MS alt 11.5"
echo "$CASES" | xargs -L1 -P3 sh -c 'arm=$0; ft=$1; M=$2; mkdir -p _scratch; python3 -B qw5_surf_engine.py "$arm" "$ft" "$M" > "_scratch/log_${arm}_${ft}_${M}.out" 2>&1'
{
  echo "QW5_G0B_SURFACE — the 14 runs (6 null-arm control cells + 8 continuation cells)"
  echo "frozen device fld1_shells.py 0d9227c7d5 with csd1_shells.py c7b3195af1 insertions;"
  echo "ARM=B null (control C1) / ARM=MS the multi-stream continuation (S1 rank charge, S2 wall off)."
  echo ""
  for arm in B MS; do
    for ft in canonical alt; do
      for M in 9.0 10.45 10.75 11.5; do
        f="_scratch/log_${arm}_${ft}_${M}.out"
        if [ -f "$f" ]; then grep -v 'qwen_4_push wave\|pooled; adopts' "$f"; fi
      done
    done
  done
  echo ""
  echo "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never"
  echo "pooled; adopts nothing; changes no gate word."
} > qw5_surf_runs.out
echo "wrote qw5_surf_runs.out"

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
