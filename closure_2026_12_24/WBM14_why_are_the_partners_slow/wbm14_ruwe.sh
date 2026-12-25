#!/bin/bash
# WBM14: 64 made-up skies of each wide list whose hidden stars ask colours and RUWE.   bash wbm14_ruwe.sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for a in 0 8 16 24 32 40 48 56; do for l in N R U; do echo "dress $l $a $((a+8))"; done; done | nice -n 10 xargs -P 5 -L 1 python3 -B -W ignore wbm14_ruwe.py
