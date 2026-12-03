#!/bin/bash
# LNG2: wait for the DR4CS1 shell download to end (status line not RUNNING, or no w1s_extract.py process; checked every
# 10 min with ps, never pgrep -f), then resume the three FIRE-2 m11 re-fetchers, then score when all six profiles exist.
# Usage: bash auto_resume_and_score.sh DOWNLOAD_ROOT
set -u
LANE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(cd "$LANE/../.." && pwd)"; DL="$1"
ST="$ROOT/closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_status.txt"
cs1_running() {
  local s; s=$(grep -m1 '^status:' "$ST" 2>/dev/null | awk '{print $2}')
  [ "$s" = "RUNNING" ] || return 1
  ps -axo command | grep -v grep | grep -q 'w1s_extract.py' || return 1
  return 0
}
while cs1_running; do echo "$(date -u +%FT%TZ) DR4CS1 still running; waiting 10 min"; sleep 600; done
echo "$(date -u +%FT%TZ) DR4CS1 shell download ended (status: $(grep -m1 '^status:' "$ST" | awk '{print $2}')); resuming FIRE-2 fetch"
cd "$LANE"
for L in "m11q_res880" "m11b_res2100 m11e_res7100" "m11d_res7100 m11h_res7100"; do
  T=$(echo $L | cut -c1-4); echo "--- RESUMED $(date -u +%FT%TZ)" >> fetch2_$T.log
  REDO=1 SIMS="$L" bash fetch_reduce_list.sh "$DL/dl_$T" >> fetch2_$T.log 2>&1 &
done
wait
for N in m11b m11d m11e m11h m11i m11q; do [ -s "fire2_profiles/$N.npz" ] || { echo "MISSING profile $N; not scoring"; exit 6; }; done
echo "$(date -u +%FT%TZ) all six profiles present; scoring"
python3 lng2_joint.py > lng2_run.log 2>&1; echo "lng2_joint exit $?"
LNG2_LONGEST=1 python3 lng2_joint.py > lng2_longest_info.log 2>&1; echo "longest-branch info run exit $?"
echo AUTO_DONE
