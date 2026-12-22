#!/bin/bash
# runs the job lines of a queue file one after the other (nice, single-threaded); log per job
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
q="$1"
while true; do
  line=$(head -1 "$q" 2>/dev/null)
  [ -z "$line" ] && break
  tail -n +2 "$q" > "$q.tmp" && mv "$q.tmp" "$q"
  echo "$(date +%H:%M:%S) START $line" >> "$q.done"
  env $line > "logs/$(echo $line | tr ' =' '__' | tr -cd 'A-Za-z0-9_.').log" 2>&1
  echo "$(date +%H:%M:%S) END rc=$? $line" >> "$q.done"
done
