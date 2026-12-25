#!/bin/bash
# WBM14 parts C, D: made-up skies through all steps, 64 per footing.   bash wbm14_teach.sh "CUTS"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for c in $1; do for a in 0 8 16 24 32 40 48 56; do for f in canonical alt; do echo "skies $f $c $a $((a+8))"; done; done; done | nice -n 10 xargs -P 5 -L 1 python3 -B -W ignore wbm14_teach.py
