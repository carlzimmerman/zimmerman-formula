#!/bin/bash
# SNK1 launcher: wait (bounded, 5 h) until ESW1 part B's runner (PID file) has ended, confirm free memory, then run the
# driver under caffeinate. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
cd "$(dirname "$0")"
PID=$(cat ../ESW1_early_switch_k1/logs/run_b_a.pid)
for i in $(seq 1 600); do
  kill -0 "$PID" 2>/dev/null || break
  sleep 30
done
if kill -0 "$PID" 2>/dev/null; then echo "$(date -u) ESW1 still running after 5 h; not starting" >> logs/drive.out; exit 4; fi
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) ESW1 runner $PID ended; done flag: $(ls ../ESW1_early_switch_k1/run_b_a.done 2>/dev/null)" >> logs/drive.out
for i in $(seq 1 60); do
  FREE=$(vm_stat | awk '/Pages free/ {f=$3} /Pages inactive/ {n=$3} END {print int((f+n)*16384/1e9)}')
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) free+inactive ${FREE} GB" >> logs/drive.out
  [ "$FREE" -ge 6 ] && break
  sleep 30
done
date -u +%Y-%m-%dT%H:%M:%SZ > logs/drive_start.txt
caffeinate -i python3 -B snk1_drive.py >> logs/drive.out 2>&1
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) driver exit $?" >> logs/drive.out
