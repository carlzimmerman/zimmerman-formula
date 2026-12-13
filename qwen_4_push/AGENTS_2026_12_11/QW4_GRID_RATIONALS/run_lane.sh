#!/usr/bin/env bash
# QW4_GRID_RATIONALS runner — reproduces every number in REPORT.md and
# QW4_GRID_RATIONALS_results.json, in the frozen order (FROZEN_CRITERIA.md sec 7).
#
#   C0  python3 -B astra_63_push/unheld.py            -> control_C0_unheld_replay.out (exit 0)
#   C2  qw4_rational_enclose.py --selftest            -> control_C2_enclosure_selftest.out (exit 0)
#   C1  qw4_grid_certify.py                           -> certify_six_cases.out +
#                                                       QW4_GRID_RATIONALS_results.json (exit 0)
#   T1  qw4_grid_certify.py --mutate low-muR          -> mutate_T1_low_muR.out (exit 2 = CAUGHT)
#   T2  qw4_grid_certify.py --mutate outer-jump       -> mutate_T2_outer_jump.out (exit 2 = CAUGHT)
#
# Exit-code semantics (FROZEN_CRITERIA.md sec 7): a twin run exits NONZERO precisely
# because the planted premise FAILS — that nonzero exit is the evidence the twin fails
# on content. Exit 4 would mean the twin PASSED on planted content (criteria wrong).
# Run from anywhere; all paths resolve against this script's location.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
cd "$repo"
fail=0

echo "== C0 control: verbatim replay of astra_63_push/unheld.py =="
_c0tmp=$(mktemp)
python3 -B astra_63_push/unheld.py > "$_c0tmp" 2>&1
c0=$?
# The capture keeps unheld.py's stdout VERBATIM; the lane termination line is
# appended after a marked separator so the file ends with it (brief: every
# deliverable file ends with the termination line).
{
  cat "$_c0tmp"
  printf '\n[QW4_GRID_RATIONALS lane note: everything above is the verbatim stdout of\n[astra_63_push/unheld.py at pin fbb4b0d5be, exit %s; the note below is appended by the lane]\n' "$c0"
  printf 'qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never\npooled; adopts nothing; changes no gate word.\n'
} > "$here/control_C0_unheld_replay.out"
rm -f "$_c0tmp"
echo "C0 exit $c0 (need 0)"
[ $c0 -eq 0 ] || fail=1

echo "== C2 control: enclosure selftest vs math.* =="
python3 -B "$here/qw4_rational_enclose.py" --selftest > "$here/control_C2_enclosure_selftest.out" 2>&1
c2=$?
echo "C2 exit $c2 (need 0)"
[ $c2 -eq 0 ] || fail=1

echo "== C1 control + six-case certification (also runs both mutants internally) =="
python3 -B "$here/qw4_grid_certify.py" > "$here/certify_six_cases.out" 2>&1
c1=$?
echo "C1 exit $c1 (need 0)"
[ $c1 -eq 0 ] || fail=1

echo "== T1 twin: planted low muR (rM * 97/100) must be CAUGHT at K6 =="
python3 -B "$here/qw4_grid_certify.py" --mutate low-muR > "$here/mutate_T1_low_muR.out" 2>&1
t1=$?
echo "T1 exit $t1 (need 2 = PREMISE FAILS as planted; 4 would mean the twin passed)"
[ $t1 -eq 2 ] || fail=1

echo "== T2 twin: planted high outer mass jump (shell 1/20 at R) must be CAUGHT at K9 =="
python3 -B "$here/qw4_grid_certify.py" --mutate outer-jump > "$here/mutate_T2_outer_jump.out" 2>&1
t2=$?
echo "T2 exit $t2 (need 2 = PREMISE FAILS as planted; 4 would mean the twin passed)"
[ $t2 -eq 2 ] || fail=1

echo "== termination-line check on committed deliverables =="
for f in FROZEN_CRITERIA.md REPORT.md DEPARTURES.md SOURCES.md \
         qw4_rational_enclose.py qw4_grid_certify.py run_lane.sh \
         control_C0_unheld_replay.out control_C2_enclosure_selftest.out \
         certify_six_cases.out mutate_T1_low_muR.out mutate_T2_outer_jump.out \
         QW4_GRID_RATIONALS_results.json; do
  p="$here/$f"
  [ -f "$p" ] || { echo "MISSING $f"; fail=1; continue; }
  if tail -c 400 "$p" | grep -qF "adopts nothing; changes no gate word."; then
    echo "ok  termination line present: $f"
  else
    echo "BAD termination line missing/not at end: $f"; fail=1
  fi
done

echo "== absolute-path scan on committed outputs =="
# Patterns are built at RUNTIME from git and the environment, so this script
# never hardcodes an absolute path (or home-dir literal) inside itself.
root=$(git -C "$repo" rev-parse --show-toplevel 2>/dev/null || echo "$repo")
_home="${HOME:-}"
pats=(-e "$root/")
[ -n "$_home" ] && pats+=(-e "${_home%/}/")
hits=$(grep -rlF "${pats[@]}" \
     "$here/FROZEN_CRITERIA.md" "$here/REPORT.md" "$here/DEPARTURES.md" "$here/SOURCES.md" \
     "$here/qw4_rational_enclose.py" "$here/qw4_grid_certify.py" "$here/run_lane.sh" \
     "$here/control_C0_unheld_replay.out" "$here/control_C2_enclosure_selftest.out" \
     "$here/certify_six_cases.out" "$here/mutate_T1_low_muR.out" "$here/mutate_T2_outer_jump.out" \
     "$here/QW4_GRID_RATIONALS_results.json" 2>/dev/null)
if [ -n "$hits" ]; then
  echo "BAD absolute path found in:"; echo "$hits"; fail=1
else
  echo "ok  no absolute repo paths in committed outputs"
fi

if [ $fail -eq 0 ]; then
  echo "QW4_GRID_RATIONALS RUN OK"
else
  echo "QW4_GRID_RATIONALS RUN FAILED"
fi
exit $fail

# The termination line, verbatim, at the physical end of this deliverable
# (as shell comments, so the file remains executable bash):
# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
