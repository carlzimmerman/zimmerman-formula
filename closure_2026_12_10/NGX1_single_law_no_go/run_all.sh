#!/bin/bash
# NGX1 end to end (nice 15; preemptible; checkpoints in work/). kappa = 1/2 and 5.41 FITTED. Footings never pooled.
set -u
cd "$(dirname "$0")"
nice -n 15 python3 -B ngx1_search.py --workers 4 > run_search.log 2>&1
nice -n 15 python3 -B ngx1_search_d7.py > run_search_d7.log 2>&1
nice -n 15 python3 -B ngx1_controls.py --no-k1 > /dev/null 2>&1
nice -n 15 python3 -B ngx1_controls.py > /dev/null 2>&1; echo "controls exit $?"
NGX1_MUTATE=U nice -n 15 python3 -B ngx1_controls.py --k1-only > /dev/null 2>&1; echo "MUTATE-U exit $?"
NGX1_MUTATE=1 nice -n 15 python3 -B ngx1_controls.py --k1-only > /dev/null 2>&1; echo "MUTATE-1 (information) exit $?"
for M in "" U 1; do NGX1_MUTATE=$M nice -n 15 python3 -B ngx1_controls.py --k1-only --k1prime > /dev/null 2>&1; done   # D6 (information)
python3 -B ngx1_report.py > run_report.log
python3 -B ngx1_flip_setA.py > /dev/null
lean NGX1.lean > NGX1_lean.out 2>&1; echo "exit $?" >> NGX1_lean.out
lean NGX1_MUTATE.lean > NGX1_MUTATE_lean.out 2>&1; echo "exit $?" >> NGX1_MUTATE_lean.out
cat NGX1_lean.out NGX1_MUTATE_lean.out
