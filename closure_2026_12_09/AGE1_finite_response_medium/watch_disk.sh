#!/bin/bash
# usage: watch_disk.sh <pid>  -- SIGSTOPs the run below 5 GB free on this volume, SIGCONTs it above 8 GB; exits with the run.
pid="$1"; stopped=0
while kill -0 "$pid" 2>/dev/null; do
  free=$(df -g . | awk 'NR==2{print $4}')
  if [ "$free" -lt 5 ] && [ $stopped -eq 0 ]; then kill -STOP "$pid"; stopped=1; echo "$(date -u +%H:%M:%S) paused at ${free} GB"; fi
  if [ "$free" -gt 8 ] && [ $stopped -eq 1 ]; then kill -CONT "$pid"; stopped=0; echo "$(date -u +%H:%M:%S) resumed at ${free} GB"; fi
  sleep 20
done
