#!/bin/bash
# KGD1: the dwarf kappa grid, one process at a time (about 1 min each, 1.7 GB peak).
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
cd "$(dirname "$0")" || exit 1
for K in 0.30 0.40 0.46065886596178063 0.50 0.60 0.80 1.20 2.00; do
  nice -n 15 python3 -I -B kgd1_dwarf_run.py "$K" > /dev/null 2>&1 || echo "run $K failed"
done
KGD1_MUTATE=1 nice -n 15 python3 -I -B kgd1_dwarf_run.py 0.46065886596178063 > /dev/null 2>&1 || echo "mutate run failed"
echo done
