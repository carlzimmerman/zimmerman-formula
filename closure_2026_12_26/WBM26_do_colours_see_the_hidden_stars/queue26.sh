#!/bin/bash
# WBM26: chances, colour weights (3 at once), made-up colours, reading. No real speed is loaded.
cd "$(dirname "$0")" || exit 1
{ for z in U R N; do echo "chances $z"; done; for m in "0.04 1" "0 1" "0.08 1" "0.04 2" "0.04 HI1" "0.04 LO1"; do for z in N R U; do echo "weights $z $m"; done; done; } | xargs -P 3 -L 1 python3 -B wbm26.py
for z in U R N; do echo "made $z"; done | xargs -P 3 -L 1 python3 -B wbm26.py > made.out 2>&1
cat made.out; echo "queue26 done"
