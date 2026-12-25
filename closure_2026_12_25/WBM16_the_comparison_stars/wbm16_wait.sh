#!/bin/bash
# WBM16: waits for the fetch to say DONE, then starts the one reading (wbm16_run.sh), once and never again.
# It opens no star itself: it reads the fetch's one-word state and, at DONE, asks the lock (wbm16_lib.open_ok).
# Before the reading it checks that rules, programs and lists are the tested ones (wbm16_programs.sha256).
# Last line of _external_data/wbm16/wait.log says how it ended; exit 0 read, 1 the reading stopped by itself, 2 the fetch needs help, 3 refused (nothing opened).
# Start: nohup caffeinate -i nice -n 10 bash closure_2026_12_25/WBM16_the_comparison_stars/wbm16_wait.sh > /dev/null 2>&1 &
# WBM16_WAIT_TEST=folder: the same steps with that folder's FETCH_STATE, lock.sh, run.sh, fetch_alive and programs.sha256; the real reading is out of reach
set -u
cd "$(dirname "$0")" || exit 9; T=${WBM16_WAIT_TEST:-}; ROOT="$(cd ../.. && pwd)"
if [ -n "$T" ]; then
  D="$T"; O="$T"; SUMS="$T/programs.sha256"; POLL=1; GONE=3; RUNLOG="$T/run.log"
  lock() { bash "$T/lock.sh"; }; reading() { bash "$T/run.sh"; }; alive() { [ -f "$T/fetch_alive" ]; }
else
  D="$ROOT/real_research/data/widebinaries/dr4ea1"; O="$ROOT/_external_data/wbm16"; SUMS="wbm16_programs.sha256"; POLL=300; GONE=6; RUNLOG="wbm16_run.log"
  lock() { python3 -B -c 'import sys, wbm16_lib as L; sys.exit(0 if L.open_ok() else 1)'; }; reading() { NPROC=3 bash wbm16_run.sh; }
  alive() { pgrep -f "ea1a_fetch.py run" > /dev/null || pgrep -f "ea1a_keepalive.sh" > /dev/null; }
fi
say() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O/wait.log"; }
end() { c=$1; shift; say "END $c: $*"; exit "$c"; }
[ -d "$O/READING_STARTED" ] && end 3 "the reading was started before; it runs once"
mkdir "$O/WAITING" 2>/dev/null || { p=$(cat "$O/WAITING/pid" 2>/dev/null); if [ -n "$p" ] && kill -0 "$p" 2>/dev/null; then say "another waiter runs (pid $p); this one leaves"; exit 3; fi; }
echo $$ > "$O/WAITING/pid"; say "waiting, pid $$"
gone=0
while [ "$(head -1 "$D/FETCH_STATE" 2>/dev/null)" != "DONE" ]; do
  if alive; then gone=0; else gone=$((gone + 1)); [ $gone -ge $GONE ] && end 2 "no fetch and no watchdog alive, state '$(head -1 "$D/FETCH_STATE" 2>/dev/null)'; nothing was opened"; fi
  sleep $POLL
done
say "the fetch says DONE"
lock >> "$O/wait.log" 2>&1 || end 3 "the lock stays shut: the record is not complete; nothing was opened"
shasum -a 256 -c "$SUMS" > "$O/sums.log" 2>&1 || { grep -v ": OK" "$O/sums.log" >> "$O/wait.log"; end 3 "rules, programs or lists are not the tested ones; nothing was opened"; }
mkdir "$O/READING_STARTED" 2>/dev/null || end 3 "the reading was started before; it runs once"
say "rules, programs and lists are the tested ones; the reading starts"
reading > "$RUNLOG" 2>&1; c=$?
[ $c = 0 ] && end 0 "the reading ran to its end" || end 1 "the reading stopped by itself (code $c); see its log"
