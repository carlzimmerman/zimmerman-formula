#!/bin/bash
# tables four at a time, then all fits in four workers; restartable
cd "$(dirname "$0")"; W=../../_external_data/hbm4/work
[ -e $W/X_nok_C.npy ] || for t in main err0 err6 nok; do nice -n 10 python3 run_real.py tables $t > $W/tab_$t.log 2>&1 & done; wait
for k in 0 1 2 3; do nice -n 10 python3 run_real.py fit $k 4 > $W/fit_$k.log 2>&1 & done; wait
echo finished > $W/real_finished
