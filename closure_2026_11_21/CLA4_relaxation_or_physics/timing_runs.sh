#!/bin/bash
# CLA4 pre-freeze timing on a throwaway seed (999, never graded): run each config ~70 s, read the step rate, delete the checkpoint.
cd "$(dirname "$0")"
for cfg in "92 0.444444 58" "76 0.197531 58" "80 0.666667 50" "58 0.444444 58"; do
  set -- $cfg
  nice -n 19 python3 -B cla4_nbody.py H 9.4 999 $1 $2 9.224 $3 0 fix > logs/timing_$1.log 2>&1 &
  P=$!; sleep 75; kill -TERM $P; wait $P
  echo "Ng $1 eps $2 modes $3:"; grep -E "step|SIGTERM|resumed|Error" logs/timing_$1.log | tail -3
  rm -f runs/cla4_H_T9.4_s999_*
done
