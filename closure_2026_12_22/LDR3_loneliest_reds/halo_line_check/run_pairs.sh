#!/bin/bash
# makes every simulated sample of hl_pairs.py, two at a time
export OMP_NUM_THREADS=1; cd "$(dirname "$0")"
for x in 0 1 2; do for n in 0 0.1; do echo um B $x $n 7; for s in 7 8 9; do echo simba B $x $n $s; echo simba C $x $n $s; done; done; done > cache/jobs.txt
xargs -P 2 -L 1 python3 -W ignore -B hl_pairs.py < cache/jobs.txt > cache/pairs.log 2>&1
