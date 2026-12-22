#!/bin/bash
# MBF11: run a queue of calibration jobs one after another (one process at a time per queue; two queues at most).
# usage: run_lane.sh <lane-name> job1 job2 ...   (a job ending in _MUT2 runs with MBF11_MUTATE=2)
cd "$(dirname "$0")"
lane=$1; shift
echo "lane $lane pid $$ start $(date '+%H:%M:%S')" >> logs/lanes.txt
for j in "$@"; do
  m=0; case "$j" in *_MUT2) m=2;; esac
  echo "$(date '+%H:%M:%S') start $j" >> logs/lane_$lane.txt
  MBF11_MUTATE=$m OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    nice -n 10 python3 -B mbf11_calib.py --job "$j" > logs/$j.log 2>&1
  echo "$(date '+%H:%M:%S') end $j exit $?" >> logs/lane_$lane.txt
done
echo "lane $lane end $(date '+%H:%M:%S')" >> logs/lanes.txt
