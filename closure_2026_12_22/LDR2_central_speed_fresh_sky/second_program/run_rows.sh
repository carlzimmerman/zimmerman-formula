#!/bin/bash
# all stress rows, one process per footing (two in all), in pieces of four rows
cd "$(dirname "$0")"
for i in 0 4 8 12 16 20 24 28 32 36; do OMP_NUM_THREADS=1 python3 s7_rows.py $1 $i $((i+4)) >> tmp/s7_$1.out 2>&1; done
