#!/bin/bash
# G11R1 disk watchdog (copied from GLX1) (FROZEN_CRITERIA.md section 6): keyed ONLY on free disk, never on swap.
# SIGSTOP the run's whole process tree below 15 GB free; SIGCONT at or above 20 GB. Exits when the parent is gone.
# Usage: bash watchdog.sh <parent pid> <log>
PARENT="$1"; LOG="$2"; PAUSED=0
tree() { local p=$1; echo $p; for c in $(pgrep -P $p); do tree $c; done; }
echo "$(date -u +%FT%TZ) watching $PARENT" >> "$LOG"
while kill -0 "$PARENT" 2>/dev/null; do
  FREE=$(df -g . | awk 'NR==2{print $4}')
  if [ "$PAUSED" = 0 ] && [ "$FREE" -lt 15 ]; then
    kill -STOP $(tree $PARENT) 2>/dev/null; PAUSED=1; echo "$(date -u +%FT%TZ) PAUSE free ${FREE} GB" >> "$LOG"
  elif [ "$PAUSED" = 1 ] && [ "$FREE" -ge 20 ]; then
    kill -CONT $(tree $PARENT) 2>/dev/null; PAUSED=0; echo "$(date -u +%FT%TZ) RESUME free ${FREE} GB" >> "$LOG"
  fi
  sleep 30
done
echo "$(date -u +%FT%TZ) parent gone; watchdog exits" >> "$LOG"
