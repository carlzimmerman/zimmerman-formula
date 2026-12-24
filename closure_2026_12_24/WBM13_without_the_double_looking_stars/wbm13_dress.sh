#!/bin/bash
# WBM13: all made-up skies, 96 per case.   bash wbm13_dress.sh CASE...
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for c in "$@"; do for l in N R U; do for a in 0 12 24 36 48 60 72 84; do echo "$c $l $a $((a+12))"; done; done; done | nice -n 10 xargs -P 6 -L 1 python3 -B -W ignore wbm13_dress.py
