#!/bin/bash
# WBM30: after C1, and only if it passed: every row on the real changes, the checks, the words. Runs once.
cd "$(dirname "$0")" || exit 1; export OMP_NUM_THREADS=1; NP=${NP:-5}
python3 -B wbm30_c1.py > c1.out || { echo "C1 failed; nothing was opened"; exit 1; }
python3 -B wbm30_read.py row main || exit 1
( for r in zones heavy few many ru1 ru25 cut two stars near far ruwe105 th10 no5; do echo $r; done; ) | xargs -P $NP -I{} nice python3 -B wbm30_read.py row {} || exit 1
python3 -B wbm30_read.py checks && python3 -B wbm30_read.py word > read.out && echo "read"
