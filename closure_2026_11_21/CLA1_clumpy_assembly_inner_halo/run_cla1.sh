#!/bin/bash
# one heavy job at a time; each run checkpoints and resumes; skip finished runs
cd "$(dirname "$0")"
while read k m s n e; do
  [ -z "$k" ] && continue
  nice -n 19 python3 -B cla1_nbody.py $k $m $s $n $e >> logs/nbody.log 2>&1 || { echo "job $k $m $s $n $e exited $?" >> logs/nbody.log; exit 1; }
done < jobs.txt
echo ALL DONE >> logs/nbody.log
