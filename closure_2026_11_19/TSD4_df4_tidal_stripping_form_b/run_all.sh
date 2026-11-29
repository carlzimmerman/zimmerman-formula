#!/bin/bash
# runs the TSD4 N-body set, three at a time; logs in runs/*.log
cd "$(dirname "$0")"; mkdir -p runs
export OMP_NUM_THREADS=1
for grp in "iso newton_iso p5_a40" "p8_a40 p12_a40 p5_a100" "p8_a100 p12_a100 p8_a40_M3" "p5_a40_M3 p8_a40_rt20 p8_a40_alt" "MUT_x30"; do
  for n in $grp; do python3 -I tsd4_nbody.py $n > runs/$n.log 2>&1 & done
  wait
done
echo ALLDONE
