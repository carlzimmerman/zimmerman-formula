#!/bin/bash
# WBM14, afterwards: random halves, real pairs and made-up skies.   bash wbm14_halves.sh CUT
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rm -f ../../_external_data/wbm14/halves_*_$1_*.npz
for f in canonical alt; do for a in 0 20 40; do echo "run $f $1 real $a $((a+20))"; done; for w in N B; do for a in 0 4 8 12; do echo "run $f $1 $w $a $((a+4))"; done; done; done | nice -n 10 xargs -P 4 -L 1 python3 -B -W ignore wbm14_halves.py
