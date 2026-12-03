#!/bin/bash
# DR4EA1 phase B driver (frozen criteria section 1 step S8; owner decision 2026-12-03h; DEPARTURES D-EA1-B01..):
#   1. waits for phase B's DataLink fetch to end: data/phaseB/FETCH_STATE "DONE" or "STOPPED: transfer cap ..." go on; any
#      other STOPPED state ends the driver with a status line (the owner or lead decides)
#   2. S5B (ea1b_detect.py s5: calibration on shell field stars, P5, K checks, injection map on the 5,000, T1 / T2) and S6B
#      (ea1b_h4ea.py: H4-EA for the shell population); commits their outputs with explicit paths
#   3. O5 prune of phase B's raw field rows outside the injection subset
#   4. waits (up to 72 h) for phase A's s5_controls.json to be committed (P1-P4 are phase A's)
#   5. predictions for E / E1 (velocity-free) and the scorer twins; commits them with explicit paths
#   6. scores E and E1 (the velocity file is joined here, once); commits RESULT_PHASE_B.md, s8b_result.json, s8b_score.out
# Any failure stops the driver with a status line; nothing is retried automatically.
#   --dry-run : a MOCK phase B (ea1b_dryrun.py: phase A's delivered epoch rows relabelled; mock velocities) through every step,
#               with the commit points simulated (the paths that would be committed are listed, nothing is committed), outputs
#               in data/phaseB_dry/out/; it finishes without manual steps.
# At most 3 processes (2 workers), nice 10. kappa = 1/2 FITTED; footings never pooled; nothing adopted.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT" || exit 9
LANE="closure_2026_12_03/DR4EA1_epoch_screen"
DATA="real_research/data/widebinaries/dr4ea1/phaseB"
DRY=0
[ "${1:-}" = "--dry-run" ] && DRY=1
PY="nice -n 10 python3 -B"
if [ "$DRY" = "1" ]; then
  DATA="real_research/data/widebinaries/dr4ea1/phaseB_dry"
  STATUS="$DATA/driver_status_dry.txt"
  mkdir -p "$DATA"
  export EA1B_DATA="$ROOT/$DATA" EA1B_OUT="$ROOT/$DATA/out" EA1_DRY=1 EA1B_NPER="${EA1B_NPER:-10}"
  OUTDIR="$DATA/out"
else
  STATUS="$LANE/driver_status_phaseB.txt"
  OUTDIR="$LANE"
fi
mkdir -p "$DATA"
LOG="$DATA/driver.log"
say() { local m="$(date -u +%Y-%m-%dT%H:%M:%SZ) $*"; echo "$m" >> "$LOG"; echo "$m" > "$STATUS.tmp"; mv "$STATUS.tmp" "$STATUS"; }
fail() { say "STOPPED: $*"; exit 1; }
# commit (or, in the dry run, simulate the commit of) explicit paths
commit_paths() {
  local msg="$1"; shift
  local paths=""
  for f in "$@"; do [ -f "$OUTDIR/$f" ] || fail "missing output $f"; paths="$paths $OUTDIR/$f"; done
  if [ "$DRY" = "1" ]; then
    say "COMMIT POINT (simulated, dry run): would run: git add --$paths && git commit -F - --$paths"
    for f in "$@"; do
      if [ -n "$(find "$LANE" -maxdepth 1 -name "$f" -newer "$DATA/.dry_start" 2>/dev/null)" ]; then fail "dry run wrote the lane file $LANE/$f"; fi
    done
    return 0
  fi
  local try=0
  while true; do                                   # another session may hold the index lock for a moment: up to 5 tries
    if git add -- $paths && printf '%s\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n' "$msg" | git commit -q -F - -- $paths; then
      break
    fi
    try=$((try + 1)); [ "$try" -ge 5 ] && fail "git add / commit failed 5 times ($(echo "$msg" | head -1))"
    sleep 60
  done
  say "committed $(git log -1 --format=%h -- $paths): $(echo "$msg" | head -1)"
}
say "phase B driver start (pid $$, dry run $DRY)"

# ---------------------------------------------------------------- 1. wait for phase B's fetch
if [ "$DRY" = "0" ]; then
  while true; do
    st="$(head -1 "$DATA/FETCH_STATE" 2>/dev/null || echo MISSING)"
    case "$st" in
      DONE*) say "phase B fetch DONE"; break ;;
      "STOPPED: transfer cap"*) say "phase B fetch stopped at the transfer cap; going on with what was delivered"; break ;;
      STOPPED*) fail "the phase B fetch stopped ($st); driver ends, no S5B run" ;;
      *) sleep 600 ;;
    esac
  done
else
  say "dry run: building the MOCK phase B data directory ..."
  $PY "$LANE/ea1b_dryrun.py" make >> "$LOG" 2>&1 || fail "dry make failed (exit $?)"
  touch "$DATA/.dry_start"
fi

# ---------------------------------------------------------------- 2. S5B and S6B, commit
say "S5B (shell field calibration, K checks, injection map) ..."
$PY "$LANE/ea1b_detect.py" s5 >> "$LOG" 2>&1 || fail "S5B stopped (exit $?): see $DATA/detect.log"
say "S6B (H4-EA, shell population) ..."
$PY "$LANE/ea1b_h4ea.py" >> "$LOG" 2>&1 || fail "S6B failed (exit $?)"
commit_paths "DR4EA1 phase B S5B + S6B outputs (the DR4CS1 shell; committed before E / E1 are built)

Null calibration from shell field stars only (250-500 pc), P5, K checks, the injection map on the 5,000 injection-subset stars,
twins T1-T3 (S5B) and H4-EA for the shell population from the measured map (S6B), with hashes. Positive controls are phase A's.
No pair velocity read. Registered before DR4CS1 unsealed; E / E1 are scored after DR4CS1's aggregate words were printed. The
screen cannot separate Newton from a 10 % boost at 3 sigma. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing." \
  s5b_calibration.json s5b_kchecks.json s5b_injection.json s5b_hashes.json S5B_SUMMARY.md s6b_h4ea.json s6b_h4ea.out

# ---------------------------------------------------------------- 3. O5 prune
$PY "$LANE/ea1b_detect.py" prune >> "$LOG" 2>&1 || fail "prune failed (exit $?)"

# ---------------------------------------------------------------- 4. phase A's control results (P1-P4)
if [ "$DRY" = "1" ]; then
  $PY "$LANE/ea1b_dryrun.py" controls >> "$LOG" 2>&1 || fail "dry controls failed"
  CTRL=(--controls "$ROOT/$DATA/controls_for_dry_run.json")
  RARGS=(--dry-run --R "${EA1B_DRY_R:-16}" --twin-n 16)
else
  n=0
  until [ -n "$(git log -1 --format=%h -- "$LANE/s5_controls.json" 2>/dev/null)" ] && git diff --quiet HEAD -- "$LANE/s5_controls.json"; do
    [ "$n" -ge 72 ] && fail "phase A's s5_controls.json not committed after 72 h of waiting; E / E1 not scored"
    [ "$n" = 0 ] && say "waiting for phase A's committed s5_controls.json (P1-P4) ..."
    sleep 3600; n=$((n + 1))
  done
  CTRL=()
  RARGS=()
fi

# ---------------------------------------------------------------- 5. predictions (velocity-free) and scorer twins, commit
say "predictions for E / E1 (mocks, H4-EA, planned separation, G-twin-B on E) ..."
$PY "$LANE/ea1b_score.py" predict "${RARGS[@]+"${RARGS[@]}"}" "${CTRL[@]+"${CTRL[@]}"}" >> "$LOG" 2>&1 || fail "predictions stopped (exit $?): see $OUTDIR/s8b_predict.out"
say "scorer twins ..."
$PY "$LANE/ea1b_twins.py" >> "$LOG" 2>&1
TWRC=$?
commit_paths "DR4EA1 phase B: E / E1 predictions (velocity-free) and the scorer's planted-error twins, committed before the velocities are joined

E = R pairs whose two stars pass the screen; E1 = C1 + E. References from DR4CS1's conditioned per-pair mocks of their own pairs,
H4-EA in place of H4, the planned separation, G-twin-B on E; twins: footing swap, NOT EVALUABLE below 1,000 pairs, control-failure
propagation, a planted companion population cut at the injection-predicted rate. Registered before DR4CS1 unsealed; scored after
DR4CS1's aggregate words were printed. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing." \
  s8b_predictions.json s8b_predict.out s8b_twins.json s8b_twins.out
[ "$TWRC" = "0" ] || fail "a scorer twin did not bite (s8b_twins.json); E / E1 not scored"

# ---------------------------------------------------------------- 6. score E and E1, commit
if [ "$DRY" = "1" ]; then
  $PY "$LANE/ea1b_dryrun.py" velocities >> "$LOG" 2>&1 || fail "dry velocities failed"
  SARGS=(--dry-run --sealed "$ROOT/$DATA/mock_velocity.csv")
else
  SARGS=()
fi
say "scoring E and E1 ..."
$PY "$LANE/ea1b_score.py" score "${SARGS[@]+"${SARGS[@]}"}" >> "$LOG" 2>&1 || fail "scoring stopped (exit $?): see $OUTDIR/s8b_score.out"
commit_paths "DR4EA1 phase B RESULT: the shell's screened sets E and E1 (registered secondaries beside DR4CS1's words)

Gamma-hat by the frozen pipeline CLI and r_b by DP8's CLI on E and E1, both footings; references from DR4CS1's conditioned mocks;
H4-EA in place of H4; DR4CS1's renamed words. Registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were
printed. E / E1 never change DR4CS1's words. The screen cannot separate Newton from a 10 % boost at 3 sigma. kappa = 1/2 FITTED.
Footings never pooled. Adopts nothing." \
  RESULT_PHASE_B.md s8b_result.json s8b_score.out
if [ "$DRY" = "1" ]; then
  say "DRY RUN COMPLETE: mock phase B through S5B, S6B, predictions, twins and scoring on mock velocities; outputs in $OUTDIR; nothing committed"
else
  say "DONE: phase B scored and committed $(git log -1 --format=%h)"
fi
exit 0
