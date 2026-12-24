#!/bin/bash
# WBM13: the two readings of every made-up sky.   bash wbm13_known.sh "CASES" "CUTS"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for k in $2; do for c in $1; do for f in canonical alt; do echo "$f $c $k"; done; done; done | nice -n 10 xargs -P 6 -L 1 python3 -B -W ignore wbm13_known.py numbers
