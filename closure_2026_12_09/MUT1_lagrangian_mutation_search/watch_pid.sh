#!/bin/bash
# MUT1 watchdog attached to a running process id (D2): pause while free memory < 20 %, free disk < DISK_LINE_GB, or
# swap used grows by more than 2 GB over its value at attach; resume when all recover.  usage: watch_pid.sh PID TAG LINE_GB
JOB=$1; TAG=$2; DISK_LINE_GB=$3; cd "$(dirname "$0")" || exit 1
swap0=$(sysctl -n vm.swapusage | awk '{gsub("M","",$6); print int($6)}')
echo "watchdog attached to $JOB $(date -u +%FT%TZ), disk line ${DISK_LINE_GB} GB, swap at attach ${swap0} MB (D2-D4)" >> watchdog_${TAG}.log
kill -CONT $JOB; pkill -CONT -P $JOB 2>/dev/null; paused=0
while kill -0 $JOB 2>/dev/null; do
  mem=$(memory_pressure | awk -F': ' '/free percentage/ {gsub("%","",$2); print $2}')
  disk=$(df -g / | awk 'NR==2 {print $4}')
  swap=$(sysctl -n vm.swapusage | awk '{gsub("M","",$6); print int($6)}')
  if [ "${mem:-100}" -lt 20 ] || [ "${disk:-999}" -lt "$DISK_LINE_GB" ] || [ $(( ${swap:-0} - ${swap0:-0} )) -gt 2048 ]; then
    [ $paused = 0 ] && { pkill -STOP -P $JOB 2>/dev/null; kill -STOP $JOB; paused=1; echo "PAUSE $(date -u +%T) mem ${mem}% disk ${disk} GB swap ${swap} MB" >> watchdog_${TAG}.log; }
  elif [ $paused = 1 ]; then
    kill -CONT $JOB; pkill -CONT -P $JOB 2>/dev/null; paused=0; echo "RESUME $(date -u +%T) mem ${mem}% disk ${disk} GB" >> watchdog_${TAG}.log
  fi
  sleep 20
done
echo "job $JOB ended $(date -u +%FT%TZ)" >> watchdog_${TAG}.log
