#!/bin/bash
# WBM28, departure D1: 8 more made-up skies for each planted answer, before the real speeds are opened
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for f in 4 6 8 10; do for a in "0 0" "1 1" "2 2" "2.5 1"; do echo "$a $f $((f+2))"; done; done | xargs -P 5 -L 1 sh -c 'nice python3 -B wbm28.py plant old $0 $1 $2 $3 > more_$0_$1_$2.out 2>&1'; echo done
