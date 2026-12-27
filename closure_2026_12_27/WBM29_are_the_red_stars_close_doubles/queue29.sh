#!/bin/bash
# WBM29: the eight numbers for each colour model and law, then the made-up colours (C2); the reading is started by hand after C2
cd "$(dirname "$0")"; P="nice python3 -B wbm29.py"; export OMP_NUM_THREADS=1
$P parts 1 zones > parts_a.out 2>&1 & $P parts 1 old > parts_b.out 2>&1 & $P parts 2 zones > parts_c.out 2>&1 & wait
$P parts HI1 zones > parts_d.out 2>&1 & $P parts LO1 zones > parts_e.out 2>&1 & wait
$P made 0 > made_0.out 2>&1 & $P made 0.1 > made_1.out 2>&1 & wait; echo "queue29 done"
