#!/bin/bash
# LAW1 card: background, preemptible (SIGTERM -> checkpoint), disk watchdog pauses at 15 GB free.
cd "$(dirname "$0")"
python3 -B law1_card.py > run_card.log 2>&1 &
PID=$!
while kill -0 $PID 2>/dev/null; do
  FREE=$(df -g . | awk 'NR==2{print $4}')
  echo "$(date -u +%H:%M:%S) free ${FREE} GB" >> watchdog_card.log
  if [ "$FREE" -lt 15 ]; then echo "free < 15 GB: SIGTERM $PID" >> watchdog_card.log; kill -TERM $PID; fi
  sleep 30
done
echo "card process ended" >> watchdog_card.log
