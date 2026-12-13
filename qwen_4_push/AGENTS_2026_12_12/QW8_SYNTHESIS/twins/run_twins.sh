#!/usr/bin/env bash
# QW8_SYNTHESIS — twins (must exit 1: the assertion must be false in the record) and controls
# (must exit 0). Run from anywhere; paths are relative to this lane.
set -u
LANE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$LANE" || exit 2
echo "QW8_SYNTHESIS twins/controls — $(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "======================================================================"
nfail=0
for t in T1 T2 T3 T4 T5 T6; do
  out=$(python3 -B scripts/qw8syn_twins.py "$t" 2>&1); rc=$?
  last=$(printf '%s\n' "$out" | tail -1)
  if [ "$rc" -eq 1 ]; then verdict="BITES"; else verdict="**PASSED (criteria wrong)**"; nfail=$((nfail+1)); fi
  printf '%-4s exit %d  %-26s %s\n' "$t" "$rc" "$verdict" "$last"
done
echo "----------------------------------------------------------------------"
for c in C1 C2 C3 C4 C5; do
  out=$(python3 -B scripts/qw8syn_twins.py "$c" 2>&1); rc=$?
  first=$(printf '%s\n' "$out" | head -1)
  if [ "$rc" -eq 0 ]; then verdict="PASS"; else verdict="**FAILED (control broken)**"; nfail=$((nfail+1)); fi
  printf '%-4s exit %d  %-26s %s\n' "$c" "$rc" "$verdict" "$first"
done
echo "======================================================================"
if [ "$nfail" -eq 0 ]; then
  echo "TWINS 6/6 BITE ON CONTENT; CONTROLS 5/5 PASS"
else
  echo "A TWIN PASSED OR A CONTROL FAILED ($nfail) — THE CRITERIA ARE WRONG; see DEPARTURES"
fi
echo
echo "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
exit "$nfail"
