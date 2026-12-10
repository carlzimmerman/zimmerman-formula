#!/bin/bash
# JLS1 disk watchdog (FROZEN_CRITERIA.md section 8): keyed ONLY on free disk, never on swap.
# Pauses the run's processes (SIGSTOP) below 15 GB free and RESUMES them (SIGCONT) at or above 17 GB.
# Exits when the run's parent process is gone. Usage: bash watchdog.sh parts/pids.txt watchdog.log
PIDF="$1"; LOG="$2"; PAUSED=0
while [ ! -s "$PIDF" ]; do sleep 5; done
PIDS=$(cat "$PIDF"); PARENT=${PIDS##* }
echo "$(date -u +%FT%TZ) watching pids $PIDS" >> "$LOG"
while kill -0 "$PARENT" 2>/dev/null; do
  FREE=$(df -g . | awk 'NR==2{print $4}')
  if [ "$PAUSED" = 0 ] && [ "$FREE" -lt 15 ]; then
    kill -STOP $PIDS 2>/dev/null; PAUSED=1; echo "$(date -u +%FT%TZ) PAUSE free ${FREE} GB" >> "$LOG"
  elif [ "$PAUSED" = 1 ] && [ "$FREE" -ge 17 ]; then
    kill -CONT $PIDS 2>/dev/null; PAUSED=0; echo "$(date -u +%FT%TZ) RESUME free ${FREE} GB" >> "$LOG"
  fi
  sleep 30
done
echo "$(date -u +%FT%TZ) parent gone; watchdog exits" >> "$LOG"
