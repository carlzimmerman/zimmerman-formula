#!/bin/bash
# SHO38 step 4: the real fit, ten independent parts, then the words. About one minute.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; mkdir -p parts
for p in lead0 lead1 lead2 lead3 est sys0 sys1 sys2 sys3 split; do python3 -B s38_run.py $p real > parts/log_$p.txt 2>&1 & done; wait
grep -il "error" parts/log_*.txt; python3 -B s38_words.py real > s38_real.out; cat s38_real.out
