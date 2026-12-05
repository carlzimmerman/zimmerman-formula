#!/bin/bash
# Stand-in tests for the DR4EA1 watchdog after owner decision 2026-12-05c ("Yes, wait it out"; D-EA1-L12): at the cap of
# 8 restarts in 24 h the watchdog waits for the 24-hour window instead of giving up. A to D and F are the D-EA1-L11 tests,
# unchanged; E1 to E5 replace L11's test E (which expected GAVE UP at the cap). Scratch directories only; stand-in fetch
# and driver scripts; no network; the real fetch, driver and watchdog are never matched (different script names).
# usage: bash run_tests.sh <keepalive.sh to test> <stand-in fetch.py> <stand-in driver.sh> <scratch dir>
KA="$1"; FF="$2"; FD="$3"; T="$4"
now=$(date +%s)
ts() { date -u -r "$1" +%Y-%m-%dT%H:%M:%SZ; }
stop() { echo "STOPPED: DataLink refused the connection (reset before any byte) for 4200 s (A1 batch $1)"; }
mk() {  # name, manifest age in s
  d="$T/$1"; rm -rf "$d"; mkdir -p "$d"; : > "$d/keepalive.log"; echo DONE > "$d/seq"
  echo '{}' > "$d/manifest.jsonl"; touch -t "$(date -r $((now - $2)) +%Y%m%d%H%M.%S)" "$d/manifest.jsonl"
}
run() {  # name -> exit code, last log line
  d="$T/$1"
  EA1_KA_DATA="$d" EA1_KA_STATUS="$d/status" EA1_KA_FETCH="$FF" EA1_KA_DRIVER="$FD" EA1_KA_POLL=1 EA1_KA_COOL=2 \
    EA1_KA_DRVWAIT=1 KA_FAKE_LIFE=3 bash "$KA" > /dev/null 2>&1
  echo $?
}
pass=0; fail=0
check() { if [ "$2" = 1 ]; then pass=$((pass + 1)); echo "  PASS $1"; else fail=$((fail + 1)); echo "  FAIL $1"; sed 's/^/      /' "$T/$3/keepalive.log"; fi; }
has() { grep -q -- "$2" "$T/$1/keepalive.log" && echo 1 || echo 0; }

echo "A rebuild from the log (one restart 30 h ago, 176 restart then GAVE UP, 194 restart 1 h ago); a different batch stops"
mk A 100
{ echo "$(ts $((now - 108000))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 100)"
  echo "$(ts $((now - 34000))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 176)"
  echo "$(ts $((now - 29000))) GAVE UP: the same batch (A1 batch 176) stopped the fetch twice in a row ($(stop 176)); the fetch stays stopped"
  echo "$(ts $((now - 3600))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 194)"; } >> "$T/A/keepalive.log"
stop 200 > "$T/A/FETCH_STATE"
rc=$(run A)
check "A start line: 2 restarts in 24 h, last batch 'A1 batch 194'" "$(has A "2 restarts in 24 h, last restart's batch 'A1 batch 194'")" A
check "A different batch restarts (RESTART 3), then ends on DONE (exit 0)" "$( [ "$rc" = 0 ] && has A 'RESTART 3 in 24 h' || echo 0)" A

echo "B same batch twice, nothing delivered for 5,000 s (the whole service refusing) -> restart as usual"
mk B 5000
echo "$(ts $((now - 3600))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 194)" >> "$T/B/keepalive.log"
stop 194 > "$T/B/FETCH_STATE"
rc=$(run B)
check "B logs the service-wide reading" "$(has B 'but nothing was delivered in the 50[0-9][0-9] s before the stop')" B
check "B restarted (RESTART 2) and ended on DONE (exit 0)" "$( [ "$rc" = 0 ] && has B 'RESTART 2 in 24 h' || echo 0)" B

echo "C same batch twice, a delivery 100 s before the stop -> GAVE UP"
mk C 100
echo "$(ts $((now - 3600))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 194)" >> "$T/C/keepalive.log"
stop 194 > "$T/C/FETCH_STATE"
rc=$(run C)
check "C GAVE UP (exit 2) naming the deliveries" "$( [ "$rc" = 2 ] && has C 'GAVE UP: the same batch (A1 batch 194) stopped the fetch twice in a row while other requests were delivered' || echo 0)" C
check "C no restart" "$( [ "$(has C 'RESTART 2')" = 0 ] && echo 1 || echo 0)" C

echo "D a GAVE UP after the last restart clears the batch: same batch, recent delivery -> restart"
mk D 100
{ echo "$(ts $((now - 7200))) RESTART 1 in 24 h: fetch pid 1 driver pid 2 after: $(stop 194)"
  echo "$(ts $((now - 3600))) GAVE UP: something else; the fetch stays stopped"; } >> "$T/D/keepalive.log"
stop 194 > "$T/D/FETCH_STATE"
rc=$(run D)
check "D restarted (exit 0)" "$( [ "$rc" = 0 ] && has D 'RESTART 2 in 24 h' || echo 0)" D

cap() {  # name, age of the oldest restart in s (seven more inside the last 7 h); seeded lines carry "pid seeded", so a
         # pattern "fetch pid [^s]" matches only a restart the tested watchdog made itself (its pid list may be empty)
  for i in 1 2 3 4 5 6 7; do echo "$(ts $((now - 3600 * i))) RESTART $i in 24 h: fetch pid seeded driver pid seeded after: $(stop $((300 + i)))"; done >> "$T/$1/keepalive.log"
  echo "$(ts $((now - $2))) RESTART 8 in 24 h: fetch pid seeded driver pid seeded after: $(stop 308)" >> "$T/$1/keepalive.log"
}
tsec() { date -j -u -f "%Y-%m-%dT%H:%M:%SZ" "$1" +%s; }

echo "E1 the cap: 8 restarts in 24 h (rebuilt from the log), the oldest leaves the window in about 12 s -> wait, then restart"
now=$(date +%s); mk E1 5000
cap E1 $((86400 - 12)); free1=$((now - 86400 + 12 + 86400))
stop 400 > "$T/E1/FETCH_STATE"
rc=$(run E1)
check "E1 no GAVE UP" "$( [ "$(has E1 'GAVE UP')" = 0 ] && echo 1 || echo 0)" E1
check "E1 logs the wait, until the oldest restart is 24 h old" "$(has E1 "8 restarts in the last 24 hours (cap 8): waiting until $(ts $free1)")" E1
rl="$(grep 'RESTART 8 in 24 h: fetch pid [^s]' "$T/E1/keepalive.log" | tail -1)"
check "E1 restarted as the 8th in 24 h, not before the window freed, after the cool-down, and ended on DONE (exit 0)" \
  "$( [ "$rc" = 0 ] && [ -n "$rl" ] && [ "$(tsec "${rl%% *}")" -ge $((free1 + 2)) ] && has E1 'restart after a 2 s cool-down' || echo 0)" E1

echo "E2 nine restarts in 24 h: waits until the second-oldest leaves the window"
now=$(date +%s); mk E2 5000
cap E2 $((86400 - 14)); echo "$(ts $((now - 86400 + 6))) RESTART 9 in 24 h: fetch pid seeded driver pid seeded after: $(stop 309)" >> "$T/E2/keepalive.log"
stop 401 > "$T/E2/FETCH_STATE"
rc=$(run E2)
check "E2 logs 9 restarts and waits for the second-oldest" "$(has E2 "9 restarts in the last 24 hours (cap 8): waiting until $(ts $((now + 14)))")" E2
check "E2 restarted (RESTART 8) and ended on DONE (exit 0)" "$( [ "$rc" = 0 ] && has E2 'RESTART 8 in 24 h: fetch pid [^s]' || echo 0)" E2

echo "E3 KEEPALIVE_STOP during the wait -> the watchdog ends (exit 0), no restart"
now=$(date +%s); mk E3 5000
cap E3 $((86400 - 3600))
stop 402 > "$T/E3/FETCH_STATE"
( sleep 4; touch "$T/E3/KEEPALIVE_STOP" ) &
rc=$(run E3); wait
check "E3 ended on KEEPALIVE_STOP during the wait (exit 0), no restart" \
  "$( [ "$rc" = 0 ] && [ "$(has E3 'waiting until')" = 1 ] && [ "$(has E3 'KEEPALIVE_STOP present')" = 1 ] && [ "$(has E3 'fetch pid [^s]')" = 0 ] && [ "$(has E3 'the fetch ended at once')" = 0 ] && echo 1 || echo 0)" E3

echo "E4 STOP_REQUEST during the wait -> GAVE UP (exit 2)"
now=$(date +%s); mk E4 5000
cap E4 $((86400 - 3600))
stop 403 > "$T/E4/FETCH_STATE"
( sleep 4; touch "$T/E4/STOP_REQUEST" ) &
rc=$(run E4); wait
check "E4 GAVE UP on STOP_REQUEST during the wait (exit 2)" "$( [ "$rc" = 2 ] && has E4 'GAVE UP: STOP_REQUEST present' || echo 0)" E4

echo "E5 FETCH_STATE changes during the wait (another hand ended it: DONE) -> no restart, the watchdog ends (exit 0)"
now=$(date +%s); mk E5 5000
cap E5 $((86400 - 3600))
stop 404 > "$T/E5/FETCH_STATE"
( sleep 4; echo DONE > "$T/E5/FETCH_STATE" ) &
rc=$(run E5); wait
check "E5 logs the change, ends on DONE (exit 0), no restart" \
  "$( [ "$rc" = 0 ] && [ "$(has E5 'FETCH_STATE changed during the wait for the 24-hour window (DONE)')" = 1 ] && [ "$(has E5 'fetch pid [^s]')" = 0 ] && [ "$(has E5 'the fetch ended at once')" = 0 ] && echo 1 || echo 0)" E5

echo "F unchanged stops: login request -> GAVE UP"
mk F 5000
echo "STOPPED: DataLink asked for a login or redirected (HTTP 302); no session handles the owner's login" > "$T/F/FETCH_STATE"
rc=$(run F)
check "F login stop not restarted (exit 2)" "$( [ "$rc" = 2 ] && has F 'stop not restartable' || echo 0)" F

echo "RESULT: $pass PASS, $fail FAIL"
