#!/bin/bash
# DR4EA1 phase B waiter (owner decision 2026-12-03h: phase B runs after phase A on the same at most 2 DataLink connections).
# Waits, polling every 10 minutes, until phase A's FETCH_STATE (data/FETCH_STATE) reads DONE or "STOPPED: transfer cap" AND no
# phase A fetch process is alive; any other phase A state (RUNNING, or STOPPED for another reason, which the lead restarts)
# keeps it waiting, so phase A and phase B never use DataLink at the same time. Then it checks the free disk (>= 150 GB), writes
# phase B's FETCH_STATE "RUNNING", starts the phase B fetch (ea1b_fetch.py, 2 connections, anonymous, its own 60 GB cap) in the
# background and runs the phase B driver (ea1b_driver.sh), which waits for that fetch to end.
# It never touches phase A's processes, FETCH_STATE, manifest or queues. A file data/phaseB/WAITER_STOP ends it before it starts
# anything. Start:  nohup caffeinate -i nice -n 10 bash closure_2026_12_03/DR4EA1_epoch_screen/ea1b_start_after_A.sh &
# kappa = 1/2 FITTED; footings never pooled; nothing adopted.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT" || exit 9
LANE="closure_2026_12_03/DR4EA1_epoch_screen"
DATA_A="real_research/data/widebinaries/dr4ea1"
DATA_B="$DATA_A/phaseB"
STATUS="$LANE/driver_status_phaseB.txt"
mkdir -p "$DATA_B"
say() { local m="$(date -u +%Y-%m-%dT%H:%M:%SZ) $*"; echo "$m" >> "$DATA_B/waiter.log"; echo "$m" > "$STATUS.tmp"; mv "$STATUS.tmp" "$STATUS"; }
phase_a_fetch_alive() { ps -axo command | grep -q "[e]a1a_fetch.py run"; }
say "phase B waiter start (pid $$): waiting for phase A's FETCH_STATE DONE (or 'STOPPED: transfer cap') and no phase A fetch process"
last=""
while true; do
  [ -f "$DATA_B/WAITER_STOP" ] && { say "WAITER_STOP present: waiter ends, nothing started"; exit 0; }
  st="$(head -1 "$DATA_A/FETCH_STATE" 2>/dev/null || echo MISSING)"
  if [ "$st" != "$last" ]; then say "phase A FETCH_STATE: $st (waiting)"; last="$st"; fi
  case "$st" in
    DONE*|"STOPPED: transfer cap"*)
      if phase_a_fetch_alive; then sleep 60; continue; fi
      sleep 120                                     # let phase A's own driver see the state first; then re-check
      st2="$(head -1 "$DATA_A/FETCH_STATE" 2>/dev/null || echo MISSING)"
      if [ "$st2" = "$st" ] && ! phase_a_fetch_alive; then break; fi ;;
  esac
  sleep 600
done
free_gb="$(df -k "$DATA_B" | awk 'NR==2 {print int($4 / 1000000)}')"
if [ "$free_gb" -lt 150 ]; then say "STOPPED: free disk ${free_gb} GB < 150 GB; phase B fetch not started"; exit 1; fi
say "phase A fetch ended ($st); free disk ${free_gb} GB; starting the phase B fetch and driver"
echo "RUNNING" > "$DATA_B/FETCH_STATE"
( cd "$LANE" && nohup caffeinate -i nice -n 10 python3 -B ea1b_fetch.py run --batch 25 --conn 2 >> "$ROOT/$DATA_B/fetch.out" 2>&1 & echo $! > "$ROOT/$DATA_B/fetch.pid" )
say "phase B fetch started (pid $(cat "$DATA_B/fetch.pid")); phase B driver starting"
exec nice -n 10 bash "$LANE/ea1b_driver.sh" >> "$DATA_B/driver.out" 2>&1
