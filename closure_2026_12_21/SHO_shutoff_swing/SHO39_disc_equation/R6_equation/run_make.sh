#!/bin/bash
cd "$(dirname "$0")" || exit 9
mkdir -p store out
export OMP_NUM_THREADS=1
for i in 0 1 2; do nice -n 10 python3 -B r6_make.py $i 3 > out/make_$i.out 2>&1 & done
wait
