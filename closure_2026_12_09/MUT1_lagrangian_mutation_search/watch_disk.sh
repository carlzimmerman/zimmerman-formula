#!/bin/bash
# MUT1 watchdog (D5): pause the job and its children while free disk < 15 GB; resume when free disk > 20 GB.
# No memory or swap condition.  usage: watch_disk.sh PID TAG
JOB=$1; TAG=$2; cd "$(dirname "$0")" || exit 1
echo "watchdog (D5, disk only: pause < 15 GB, resume > 20 GB) attached to $JOB $(date -u +%FT%TZ)" >> watchdog_${TAG}.log
kill -CONT $JOB; pkill -CONT -P $JOB 2>/dev/null; paused=0
while kill -0 $JOB 2>/dev/null; do
  disk=$(df -g / | awk 'NR==2 {print $4}')
  if [ $paused = 0 ] && [ "${disk:-999}" -lt 15 ]; then
    pkill -STOP -P $JOB 2>/dev/null; kill -STOP $JOB; paused=1; echo "PAUSE $(date -u +%T) disk ${disk} GB" >> watchdog_${TAG}.log
  elif [ $paused = 1 ] && [ "${disk:-0}" -gt 20 ]; then
    kill -CONT $JOB; pkill -CONT -P $JOB 2>/dev/null; paused=0; echo "RESUME $(date -u +%T) disk ${disk} GB" >> watchdog_${TAG}.log
  fi
  sleep 20
done
echo "job $JOB ended $(date -u +%FT%TZ)" >> watchdog_${TAG}.log
