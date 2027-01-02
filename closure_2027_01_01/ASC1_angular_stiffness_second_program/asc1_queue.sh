#!/bin/sh
# ASC1: the remaining steps, one after another, at low priority. Each writes its own output file.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p ../../_external_data/asc1
L=../../_external_data/asc1/queue.log
for s in discs sab fine sat; do
  echo "$(date '+%d %b %H:%M:%S %Z')  starts: $s" >> $L
  nice -n 10 python3 -W ignore -B asc1_run.py $s > ../../_external_data/asc1/run_$s.log 2>&1 || echo "$(date '+%d %b %H:%M:%S %Z')  failed: $s" >> $L
  echo "$(date '+%d %b %H:%M:%S %Z')  ended: $s" >> $L
done
echo "$(date '+%d %b %H:%M:%S %Z')  all done" >> $L
