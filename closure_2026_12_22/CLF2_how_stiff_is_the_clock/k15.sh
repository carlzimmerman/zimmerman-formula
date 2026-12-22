#!/bin/bash
# information rows, halos ending at 1.5 R_3: mocks, then the fits. Run from this folder with CLF2_SCRATCH set.
for f in canonical alt; do for r in 0,1,2 4,6.3,10 16,25,40; do ( python3 -B clf2_fit.py mock $f 1.5 $r > /dev/null 2>&1; python3 -B clf2_fit.py real $f 1.5 $r > /dev/null 2>&1 ) & done; done; wait; grep -h WORD clf2_fit_k1.5_m*_real_*.out
