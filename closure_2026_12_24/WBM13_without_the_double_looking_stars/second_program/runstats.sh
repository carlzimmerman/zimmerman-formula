#!/bin/bash
export OMP_NUM_THREADS=1
for i in 0 1 2; do nice -n 10 python3 -B stats.py $i 3 > s$i.tmp 2>&1 & done
wait
cat s?.tmp > stats.out; rm s?.tmp
