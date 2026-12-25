#!/bin/bash
# WBM16 second program: the one reading. Start once, after the download says DONE:   ./second_run.sh > second_run.out 2>&1
# Stops if the lock is shut, if it was run before, or if G1 or G2 fails. About one to two hours with 3 processes.
set -e
cd "$(dirname "$0")"
export W2_MODE=${W2_MODE:-real}
P="nice -n 10 python3 -B"; BIG=../../../_external_data/wbm16_second; OUT=$BIG/$W2_MODE; mkdir -p $OUT
if [ -e $OUT/result.json ]; then echo "read once already: $OUT/result.json is there"; exit 1; fi
if [ ! -e g5.json ]; then echo "the known answers (G5) are missing"; exit 1; fi
if [ $W2_MODE = real ]; then
  $P w2_lib.py lock
  $P w2_lib.py run 3 "w2_read.py 0 3" "w2_read.py 1 3" "w2_read.py 2 3"
fi
$P w2_lib.py run 3 "w2_fit.py 0 3" "w2_fit.py 1 3" "w2_fit.py 2 3"
$P w2_gate.py
./w2_chain.sh ${1:-50} ${2:-20} ${3:-8}
$P w2_word.py
echo; echo "== SHOWN: part 1 on WBM15's own stars, with the measured shares of the lists"
if [ $W2_MODE = real ]; then
  mkdir -p $BIG/own; cp $BIG/dry/visits_?.npz $BIG/dry/fit_?.npz $BIG/own/; export W2_MODE=own
  $P w2_noise.py tune base
  for r in TURNS MATCHED; do $P w2_lib.py run 3 "w2_noise.py $r base 0 3 50" "w2_noise.py $r base 1 3 50" "w2_noise.py $r base 2 3 50"; done
  $P w2_word.py
fi
