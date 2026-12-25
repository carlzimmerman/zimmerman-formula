#!/bin/bash
# WBM14: made-up skies of the close lists, 96 per case.   bash wbm14_dress.sh "CASES" "LISTS"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for c in $1; do for l in $2; do for a in 0 12 24 36 48 60 72 84; do echo "$c $l $a $((a+12))"; done; done; done | nice -n 10 xargs -P 6 -L 1 python3 -B -W ignore wbm14_dress.py
