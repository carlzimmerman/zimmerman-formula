#!/bin/bash
# WBM14 parts C, D: made-up skies of the rows, 32 per footing.   bash wbm14_rows.sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for t in "p20 middle" "p20 close" "p20faint both" "all both"; do for a in 0 8 16 24; do for f in canonical alt; do set -- $t; echo "$2 $f $1 $a $((a+8))"; done; done; done | nice -n 10 xargs -P 5 -L 1 bash -c 'TRAIN=$0 python3 -B -W ignore wbm14_teach.py skies $1 $2 $3 $4'
