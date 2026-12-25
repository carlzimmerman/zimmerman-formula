#!/bin/bash
# WBM14, afterwards: parts C and D without the feature that soaks up the law's own rise.   bash wbm14_noangle.sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 DROP="angle apart"
for t in both middle; do for f in canonical alt; do for a in 0 8 16 24; do echo "$t skies $f p20 $a $((a+8))"; done; echo "$t real $f p20"; done; done | nice -n 10 xargs -P 4 -L 1 bash -c 'TRAIN=$0 python3 -B -W ignore wbm14_teach.py "$@"'
