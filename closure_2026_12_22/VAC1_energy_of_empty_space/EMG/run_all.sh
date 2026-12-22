#!/bin/bash
# every output again, about 3 minutes; the two MUTATE runs must exit 1
cd "$(dirname "$0")" || exit 9; export OMP_NUM_THREADS=1
for s in emg emg2 emg3; do (python3 -W ignore -B $s.py > $s.out 2>&1; echo "exit $?" >> $s.out) & done
for s in emg emg3; do (MUTATE=1 python3 -W ignore -B $s.py > ${s}_MUTATE.out 2>&1; echo "exit $?" >> ${s}_MUTATE.out) & done
wait
