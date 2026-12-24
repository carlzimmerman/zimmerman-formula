#!/bin/bash
# WBM11 part C: all skies, five jobs at a time.   bash wbm11_chain.sh
export OMP_NUM_THREADS=2
for row in "main 1.17 central" "directions 1.68 central" "speeds 2.71 central" "more 1.17 more" "fewer 1.17 fewer" "nohidden 1.17 none"; do
for z in R U; do for g in N B_canonical B_alt; do echo "$row $z $g 64"; done; done; done | nice -n 10 xargs -P 5 -L 1 python3 -B -W ignore wbm11_weak.py dress
