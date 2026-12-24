#!/bin/bash
# WBM11 part C: the real pairs on every set of skies, main first, four at a time.   bash wbm11_readall.sh
export OMP_NUM_THREADS=2
for c in main directions speeds more fewer nohidden; do for f in canonical alt; do echo "$c $f"; done; done | nice -n 10 xargs -P 4 -L 1 python3 -B -W ignore wbm11_weak.py read
