#!/bin/bash
# ASG1 runner: one process, nice 17, caffeinate, OMP 1, with a watchdog that pauses (SIGSTOP) the job while free
# memory < 20 % or free disk < DISK_LINE_GB, and resumes (SIGCONT) when both recover.  usage: run_asg1.sh [--mutate]
cd "$(dirname "$0")" || exit 1
DISK_LINE_GB=${DISK_LINE_GB:-157}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TAG=main; [ "$1" = "--mutate" ] && TAG=MUTATE
caffeinate -i nice -n 17 python3 asg1.py "$@" > run_${TAG}.log 2>&1 &
JOB=$!
echo "job $JOB started $(date -u +%FT%TZ), disk line ${DISK_LINE_GB} GB" > watchdog_${TAG}.log
swap0=$(sysctl -n vm.swapusage | awk '{gsub("M","",$6); print int($6)}')
echo "swap used at start ${swap0} MB; pause if it grows by more than 2048 MB" >> watchdog_${TAG}.log
paused=0
while kill -0 $JOB 2>/dev/null; do
  mem=$(memory_pressure | awk -F': ' '/free percentage/ {gsub("%","",$2); print $2}')
  disk=$(df -g / | awk 'NR==2 {print $4}')
  swap=$(sysctl -n vm.swapusage | awk '{gsub("M","",$6); print int($6)}')
  if [ "${mem:-100}" -lt 20 ] || [ "${disk:-999}" -lt "$DISK_LINE_GB" ] || [ $(( ${swap:-0} - ${swap0:-0} )) -gt 2048 ]; then
    [ $paused = 0 ] && { pkill -STOP -P $JOB 2>/dev/null; kill -STOP $JOB; paused=1; echo "PAUSE $(date -u +%T) mem ${mem}% disk ${disk} GB" >> watchdog_${TAG}.log; }
  elif [ $paused = 1 ]; then
    kill -CONT $JOB; pkill -CONT -P $JOB 2>/dev/null; swap0=$(sysctl -n vm.swapusage | awk '{gsub("M","",$6); print int($6)}')
echo "swap used at start ${swap0} MB; pause if it grows by more than 2048 MB" >> watchdog_${TAG}.log
paused=0; echo "RESUME $(date -u +%T) mem ${mem}% disk ${disk} GB" >> watchdog_${TAG}.log
  fi
  sleep 20
done
wait $JOB; rc=$?
echo "job exit $rc $(date -u +%FT%TZ)" >> watchdog_${TAG}.log
exit $rc
