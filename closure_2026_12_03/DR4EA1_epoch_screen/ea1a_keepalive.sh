#!/bin/bash
# DR4EA1 phase A keepalive (owner decision 2026-12-04, "keep it running and report when phase A finishes";
# prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-04_DR4EA1_KEEP_RUNNING.md). Restarts the phase A fetch and driver after a
# stop caused by the service, with the SAME command and limits, from the manifest. Nothing else changes.
#
#   restartable : FETCH_STATE "STOPPED: DataLink refused the connection ..." (early resets)
#                 FETCH_STATE "STOPPED: <queue> batch <k> failed <n> times ..." (server errors / timeouts)
#   never       : login request or redirect, HTTP 429 persisting, free disk < 25 GB (Carl's decision 2026-12-25, D-EA1-L18; was 150), STOP_REQUEST, any other stop,
#                 the same batch stopping the fetch twice in a row while other requests were delivered (owner decision
#                 2026-12-05: if nothing was delivered in the 4,200 s before the stop, the whole service was refusing and
#                 the restart goes ahead) -> "GAVE UP" and exit 2
#   cap         : at most 8 restarts in any 24 hours. A restartable stop that finds 8 already does not give up (owner
#                 decision 2026-12-05c, "Yes, wait it out"): the watchdog waits until enough of the oldest restarts are
#                 more than 24 hours old for the count to fall below 8, then handles the stop as usual (DEPARTURES D-EA1-L12)
#   ends (0)    : FETCH_STATE DONE or "STOPPED: transfer cap" (the driver goes on to S5-S7), or a KEEPALIVE_STOP file
#
# A restart: wait 30 minutes after the stop is seen; check the state is unchanged, no fetch is alive and no STOP_REQUEST;
# wait (up to 30 minutes) for the old driver to end on the STOPPED state; start the fetch; wait for RUNNING; start a new
# driver. Every step is a line in data/keepalive.log and the lane's keepalive_status.txt.
# On start the 24-hour restart count and the last restart's batch are rebuilt from keepalive.log (RESTART lines after the
# last GAVE UP), so a new watchdog keeps the earlier restarts (DEPARTURES D-EA1-L11).
# Start:  nohup caffeinate -i nice -n 10 bash closure_2026_12_03/DR4EA1_epoch_screen/ea1a_keepalive.sh >/dev/null 2>&1 &
# Test overrides (scratch only): EA1_KA_DATA, EA1_KA_STATUS, EA1_KA_FETCH, EA1_KA_DRIVER, EA1_KA_POLL, EA1_KA_COOL,
# EA1_KA_DRVWAIT (seconds per driver-wait step), EA1_KA_WINDOW (the delivery window, 4,200 s).
# kappa = 1/2 FITTED; footings never pooled; nothing adopted.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT" || exit 9
LANE="closure_2026_12_03/DR4EA1_epoch_screen"
DATA="${EA1_KA_DATA:-real_research/data/widebinaries/dr4ea1}"
STATUS="${EA1_KA_STATUS:-$LANE/keepalive_status.txt}"
FETCH="${EA1_KA_FETCH:-$LANE/ea1a_fetch.py}"          # started as: python3 -B $FETCH run
DRIVER="${EA1_KA_DRIVER:-$LANE/ea1a_driver.sh}"       # started as: bash $DRIVER
POLL="${EA1_KA_POLL:-300}"
COOL="${EA1_KA_COOL:-1800}"
DRVWAIT="${EA1_KA_DRVWAIT:-60}"
WINDOW="${EA1_KA_WINDOW:-4200}"
MAXDAY=8
MINFREE=25                                             # GB; the same floor as ea1a_fetch.py's MIN_FREE (D-EA1-L18)
NODRIVER="${EA1_KA_NODRIVER:-0}"                       # 1: a restart starts the fetch only, never the S5-S7 driver (D-EA1-L18)
FBASE="$(basename "$FETCH")"; DBASE="$(basename "$DRIVER")"

say() { local m="$(date -u +%Y-%m-%dT%H:%M:%SZ) $*"; echo "$m" >> "$DATA/keepalive.log"; echo "$m" > "$STATUS.tmp"; mv "$STATUS.tmp" "$STATUS"; }
giveup() { say "GAVE UP: $*; the fetch stays stopped; the owner or lead decides"; exit 2; }
state() { head -1 "$DATA/FETCH_STATE" 2>/dev/null || echo MISSING; }
# processes by their own command line (python / bash only), never the shell that runs this check
fetch_pids() { ps -axo pid=,comm= | awk '$2 ~ /[Pp]ython/ {print $1}' | while read -r p; do
  ps -o args= -p "$p" 2>/dev/null | grep -qE "$FBASE run( |$)" && echo "$p"; done; }
driver_pids() { ps -axo pid=,comm= | awk '$2 ~ /bash$/ {print $1}' | while read -r p; do
  ps -o args= -p "$p" 2>/dev/null | grep -qE "^(/bin/)?bash [^ ]*$DBASE$" && echo "$p"; done; }
mtime() { stat -f %m "$1" 2>/dev/null || echo 0; }
free_gb() { df -k "$DATA" | awk 'NR==2 {print int($4 / 1000000)}'; }

last_tok=""
restarts=""
now=$(date +%s)
while IFS= read -r line; do                        # rebuild from the log: restarts in 24 h, the last restart's batch
  case "$line" in *" GAVE UP: "*) last_tok=""; continue ;; esac
  t=$(date -j -u -f "%Y-%m-%dT%H:%M:%SZ" "${line%% *}" +%s 2>/dev/null) || continue
  [ $((now - t)) -lt 86400 ] && restarts="$restarts $t"
  case "$line" in *" after: "*) last_tok="$(echo "${line#* after: }" | grep -oE '[A-Z0-9]+ batch [0-9]+' | head -1)" ;; esac
done < <(grep -E " (RESTART [0-9]+ in 24 h: |GAVE UP: )" "$DATA/keepalive.log" 2>/dev/null)
say "keepalive start (pid $$); poll ${POLL} s, cool-down ${COOL} s, at most ${MAXDAY} restarts in 24 h; from the log: $(echo $restarts | wc -w | tr -d ' ') restarts in 24 h, last restart's batch '${last_tok}'"
while true; do
  [ -f "$DATA/KEEPALIVE_STOP" ] && { say "KEEPALIVE_STOP present: keepalive ends"; exit 0; }
  st="$(state)"
  case "$st" in
    DONE*|"STOPPED: transfer cap"*) say "phase A fetch ended ($st); keepalive ends$([ "$NODRIVER" = 1 ] && echo ", no driver runs" || echo ", the driver goes on")"; exit 0 ;;
    RUNNING*)
      if [ -z "$(fetch_pids)" ]; then
        sleep 120
        [ "$(state)" = "$st" ] && [ -z "$(fetch_pids)" ] && giveup "FETCH_STATE reads RUNNING but no fetch process is alive"
      fi
      sleep "$POLL"; continue ;;
  esac
  if ! echo "$st" | grep -qE '^STOPPED: (DataLink refused the connection|[A-Z0-9]+ batch [0-9]+ failed [0-9]+ times)'; then
    giveup "stop not restartable ($st)"
  fi
  tok="$(echo "$st" | grep -oE '[A-Z0-9]+ batch [0-9]+' | head -1)"
  if [ -n "$tok" ] && [ "$tok" = "$last_tok" ]; then
    gap=$(( $(mtime "$DATA/FETCH_STATE") - $(mtime "$DATA/manifest.jsonl") ))   # stop time minus the last delivery
    [ "$gap" -lt "$WINDOW" ] && giveup "the same batch ($tok) stopped the fetch twice in a row while other requests were delivered (last delivery ${gap} s before the stop) ($st)"
    say "the same batch ($tok) stopped the fetch twice in a row, but nothing was delivered in the ${gap} s before the stop (the whole service was refusing; owner decision 2026-12-05): restart as usual"
  fi
  now=$(date +%s); n=0; keep=""
  for t in $restarts; do [ $((now - t)) -lt 86400 ] && { n=$((n + 1)); keep="$keep $t"; }; done
  restarts="$keep"
  if [ "$n" -ge "$MAXDAY" ]; then                   # owner decision 2026-12-05c: wait for the 24 h window, then as usual
    free_at=$(( $(printf '%s\n' $restarts | sort -n | sed -n "$((n - MAXDAY + 1))p") + 86400 ))
    say "fetch stopped ($st); $n restarts in the last 24 hours (cap $MAXDAY): waiting until $(date -u -r "$free_at" +%Y-%m-%dT%H:%M:%SZ) for the count to fall below $MAXDAY (owner decision 2026-12-05c), then the usual cool-down"
    while [ "$(date +%s)" -lt "$free_at" ]; do
      [ -f "$DATA/KEEPALIVE_STOP" ] && { say "KEEPALIVE_STOP present: keepalive ends"; exit 0; }
      [ -f "$DATA/STOP_REQUEST" ] && giveup "STOP_REQUEST present"
      [ "$(state)" != "$st" ] && break
      s=$(( free_at - $(date +%s) )); [ "$s" -gt "$POLL" ] && s="$POLL"; [ "$s" -gt 0 ] && sleep "$s"
    done
    [ "$(state)" != "$st" ] && say "FETCH_STATE changed during the wait for the 24-hour window ($(state)); not restarting"
    continue                                         # back to the top: the state is read again and the count is below the cap
  fi
  say "fetch stopped ($st); restart after a ${COOL} s cool-down"
  sleep "$COOL"
  [ -f "$DATA/KEEPALIVE_STOP" ] && { say "KEEPALIVE_STOP present: keepalive ends"; exit 0; }
  [ -f "$DATA/STOP_REQUEST" ] && giveup "STOP_REQUEST present"
  [ "$(state)" != "$st" ] && { say "FETCH_STATE changed during the cool-down ($(state)); not restarting"; continue; }
  [ -n "$(fetch_pids)" ] && { say "a fetch process is alive ($(fetch_pids | tr '\n' ' ')); not restarting"; continue; }
  for i in $(seq 1 30); do [ -z "$(driver_pids)" ] && break; sleep "$DRVWAIT"; done
  [ -n "$(driver_pids)" ] && giveup "the old driver ($(driver_pids | tr '\n' ' ')) is still alive"
  [ "$(free_gb)" -lt "$MINFREE" ] && giveup "free disk $(free_gb) GB < $MINFREE GB"
  nohup caffeinate -i nice -n 10 python3 -B "$FETCH" run >> "$DATA/fetch.out" 2>&1 < /dev/null &
  ok=0
  for i in $(seq 1 120); do [ "$(state)" != "$st" ] && { ok=1; break; }; sleep 1; done
  [ "$ok" = 1 ] || giveup "the restarted fetch wrote no new state within 120 s ($(state))"
  last_tok="$tok"
  restarts="$restarts $(date +%s)"
  if [ "$(state)" = "RUNNING" ] && [ "$NODRIVER" = "1" ]; then
    say "RESTART $((n + 1)) in 24 h: fetch pid $(fetch_pids | tr '\n' ' ')no driver (EA1_KA_NODRIVER=1) after: $st"
  elif [ "$(state)" = "RUNNING" ]; then
    nohup caffeinate -i nice -n 10 bash "$DRIVER" >> "$DATA/driver_restart.log" 2>&1 < /dev/null &
    sleep 5
    say "RESTART $((n + 1)) in 24 h: fetch pid $(fetch_pids | tr '\n' ' ')driver pid $(driver_pids | tr '\n' ' ')after: $st"
  else
    say "RESTART $((n + 1)) in 24 h: the fetch ended at once ($(state)); no driver started"
  fi
done
