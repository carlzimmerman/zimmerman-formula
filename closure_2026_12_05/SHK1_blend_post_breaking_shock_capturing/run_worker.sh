#!/bin/bash
# SHK1 worker: runs the jobs of work/jobs_wK.txt one at a time (a finished job is skipped by the script itself).
# Before each job: free disk >= 152 GB (DEPARTURES C1, C3) and memory free >= 20 %; otherwise wait (disk: stop).
# Usage (repo root): bash closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/run_worker.sh K
# kappa = 1/2 and 5.41 FITTED. Adopts nothing.
F=closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing
while read -r job; do
  [ -z "$job" ] && continue
  free=$(df -k . | awk 'NR==2{printf "%d", $4*1024/1e9}')
  if [ "$free" -lt 152 ]; then echo "DISK $free GB < 152: stop before $job" >> $F/work/worker_$1.log; exit 2; fi
  while true; do
    m=$(memory_pressure | tail -1 | grep -o '[0-9]*%' | tr -d '%')
    [ "$m" -ge 20 ] && break
    echo "memory $m % < 20: waiting" >> $F/work/worker_$1.log; sleep 60
  done
  echo "$(date -u +%H:%M:%S) disk $free mem $m start $job" >> $F/work/worker_$1.log
  caffeinate -i nice -n 17 python3 -I -B $F/$job >> $F/work/worker_$1.log 2>&1
  echo "$(date -u +%H:%M:%S) end rc $? $job" >> $F/work/worker_$1.log
done < $F/work/jobs_w$1.txt
echo "$(date -u +%H:%M:%S) WORKER DONE" >> $F/work/worker_$1.log
