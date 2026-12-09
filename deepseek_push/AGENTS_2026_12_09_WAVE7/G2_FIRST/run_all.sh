#!/bin/bash
# G2_FIRST: re-run every number and the Lean certificate.
# Nothing here touches any other lane's files.  Read-only inputs, pinned in g2_algebra.py.
set -u
cd "$(dirname "$0")"
ABS="$(pwd)"
LEAN_DIR="$ABS/../../../fable_independent_2026/lean_2026"   # the repo's Mathlib project

echo "== 1. algebra"
python3 g2_algebra.py > run_algebra.log 2>&1 || { echo "FAILED algebra"; exit 1; }
tail -2 run_algebra.log

echo "== 2. bins (population + 1056-point grid, ~3 min)"
python3 g2_bins.py > run_bins.log 2>&1 || { echo "FAILED bins"; exit 1; }
tail -2 run_bins.log

echo "== 3. pooled gamma (~3 min)"
python3 g2_pool.py > run_pool.log 2>&1 || { echo "FAILED pool"; exit 1; }
tail -2 run_pool.log

echo "== 4. Lean certificate"
( cd "$LEAN_DIR" && lake env lean "$ABS/G2_FIRST.lean" ) > G2_FIRST_lean.out 2>&1
if [ $? -ne 0 ]; then echo "FAILED lean"; tail -20 G2_FIRST_lean.out; exit 1; fi
( cd "$LEAN_DIR" && lake env lean "$ABS/G2_FIRST_MUTATE.lean" ) > G2_FIRST_MUTATE_lean.out 2>&1
MUT=$?
if [ $MUT -eq 0 ]; then echo "MUTANT DID NOT BITE"; exit 1; fi
echo "  certificate exit 0; mutant exit $MUT (bites)"

echo "== 5. checks"
python3 g2_check.py || exit 1
echo "ALL OK"
