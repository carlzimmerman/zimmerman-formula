#!/bin/bash
# DR4EA1 phase A driver (frozen criteria section 1: S4 -> S5 -> S6 -> commit -> S7).
#   1. waits for the DataLink fetch to end: FETCH_STATE "DONE", or "STOPPED: transfer cap ..." (both go on); any other
#      STOPPED state ends the driver with a status line (the owner or lead decides)
#   2. S5: ea1a_detect.py s5 (K checks, null calibration, controls, injection map, twins); S6: ea1a_h4ea.py
#   3. commits the S5 and S6 outputs with explicit paths (no velocity column has been opened by any code of this lane)
#   4. O5 prune (raw field rows outside the injection subset), A4 cross-tab is information only (not in this chain)
#   5. S7: ea1a_s7.py (the 250 pc POST HOC run; the first code of this lane that opens the velocity column); commits
#      RESULT.md and the S7 outputs
# Any failure stops the driver with a status line; nothing is retried automatically.
#   --dry-run : does not wait for the fetch, runs S5 and S6 on whatever is delivered (EA1_DRY=1: P5 / K1 failures do not
#               stop it), writes the outputs into a dry-run folder, commits nothing and stops before S7.
# kappa = 1/2 FITTED; footings never pooled; nothing adopted.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT" || exit 9
LANE="closure_2026_12_03/DR4EA1_epoch_screen"
DATA="real_research/data/widebinaries/dr4ea1"
STATUS="$LANE/driver_status.txt"
DRY=0
[ "${1:-}" = "--dry-run" ] && DRY=1
PY="python3 -B"
say() { local m="$(date -u +%Y-%m-%dT%H:%M:%SZ) $*"; echo "$m" >> "$DATA/driver.log"; echo "$m" > "$STATUS.tmp"; mv "$STATUS.tmp" "$STATUS"; }
fail() { say "STOPPED: $*"; exit 1; }
say "driver start (pid $$, dry run $DRY)"

# ---------------------------------------------------------------- 1. wait for the fetch
if [ "$DRY" = "0" ]; then
  while true; do
    st="$(head -1 "$DATA/FETCH_STATE" 2>/dev/null || echo MISSING)"
    case "$st" in
      DONE*) say "fetch DONE"; break ;;
      "STOPPED: transfer cap"*) say "fetch stopped at the transfer cap; going on with what was delivered"; break ;;
      STOPPED*) fail "the fetch stopped ($st); driver ends, no S5 run" ;;
      RUNNING*) sleep 600 ;;
      *) sleep 600 ;;
    esac
  done
fi

# ---------------------------------------------------------------- 2. S5 and S6
OUTS="s5_calibration.json s5_controls.json s5_kchecks.json s5_injection.json s5_hashes.json S5_SUMMARY.md s6_h4ea.json s6_h4ea.out"
if [ "$DRY" = "1" ]; then
  say "S5 (dry run) ..."
  EA1_DRY=1 nice -n 10 $PY "$LANE/ea1a_detect.py" s5 >> "$DATA/driver.log" 2>&1 || fail "S5 dry run failed (exit $?)"
else
  say "S5 ..."
  nice -n 10 $PY "$LANE/ea1a_detect.py" s5 >> "$DATA/driver.log" 2>&1 || fail "S5 stopped (exit $?): see $DATA/detect.log"
fi
say "S6 ..."
nice -n 10 $PY "$LANE/ea1a_h4ea.py" >> "$DATA/driver.log" 2>&1 || fail "S6 failed (exit $?)"

if [ "$DRY" = "1" ]; then
  mkdir -p "$DATA/dry_run"
  for f in $OUTS; do [ -f "$LANE/$f" ] && mv "$LANE/$f" "$DATA/dry_run/$f"; done
  say "DRY RUN COMPLETE: S5 and S6 ran on the delivered batches; outputs moved to $DATA/dry_run/; nothing committed; S7 not run"
  exit 0
fi

# ---------------------------------------------------------------- 3. commit S5 and S6 outputs (explicit paths)
PATHS=""
for f in $OUTS; do [ -f "$LANE/$f" ] || fail "missing output $f"; PATHS="$PATHS $LANE/$f"; done
git add -- $PATHS || fail "git add of S5 / S6 outputs failed"
git commit -q -F - -- $PATHS <<EOF || fail "git commit of S5 / S6 outputs failed"
DR4EA1 phase A S5 + S6 outputs (committed before any pair velocity is opened)

K checks, null calibration from field stars only, positive controls P1-P5, injection map, twins T1-T3 (S5) and H4-EA from the
measured injection map (S6), with hashes (s5_hashes.json). No code of this lane has opened the 250 pc catalogue's velocity
column. The screen cannot separate Newton from a 10 % boost at 3 sigma. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
EOF
say "S5 and S6 outputs committed: $(git log -1 --format=%h)"

# ---------------------------------------------------------------- 4. O5 prune
nice -n 10 $PY "$LANE/ea1a_detect.py" prune >> "$DATA/driver.log" 2>&1 || fail "prune failed (exit $?)"

# ---------------------------------------------------------------- 5. S7, the 250 pc POST HOC run
say "S7 (250 pc, POST HOC) ..."
nice -n 10 $PY "$LANE/ea1a_s7.py" >> "$DATA/driver.log" 2>&1 || fail "S7 failed (exit $?)"
P7="$LANE/RESULT.md $LANE/s7_result.json $LANE/s7_posthoc.out"
git add -- $P7 || fail "git add of S7 outputs failed"
git commit -q -F - -- $P7 <<EOF || fail "git commit of S7 outputs failed"
DR4EA1 phase A S7: the 250 pc POST HOC run (information only)

R, E, E-complement, E x RUWE terciles, E x over-luminosity; gamma-hat by the frozen pipeline CLI and r_b by DP8's CLI, both
footings; references from DR4CS1's conditioned mocks; H4-EA from S6. Every 250 pc number is POST HOC; the registered label
stays UNDECIDED on both footings. The screen cannot separate Newton from a 10 % boost at 3 sigma. kappa = 1/2 FITTED. Footings
never pooled. Adopts nothing.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
EOF
say "DONE: S7 committed $(git log -1 --format=%h); phase B held for the owner's own word"
exit 0
