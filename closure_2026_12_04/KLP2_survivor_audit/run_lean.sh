#!/bin/bash
# KLP2 stage 4: compile every Farkas certificate and the two planted twins exactly as KFP1's lean_run.txt shows
# (lake env lean <relative path> from fable_independent_2026/lean_2026); nothing in that project is edited; no lake update,
# no lake clean. Writes lean_run.txt with the commands, the sha256 of each .lean file and the full output.
# Adapted from closure_2026_12_04/KLP1_kernel_linear_programme/run_lean.sh (f31b82e084). Usage: bash run_lean.sh
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
PROJ="$HERE/../../fable_independent_2026/lean_2026"
OUT="$HERE/lean_run.txt"
REL="../../closure_2026_12_04/KLP2_survivor_audit/lean"
{
  echo "KLP2 Lean run log. Certified under the stated inputs (see each file's header); nothing is adopted."
  echo "Toolchain: $(cd "$PROJ" && lake env lean --version 2>&1 | head -1)"
  echo "lean-toolchain: $(cat "$PROJ/lean-toolchain"); project folder fable_independent_2026/lean_2026 used unchanged."
  echo
  echo "Commands (run from fable_independent_2026/lean_2026):"
  for f in "$HERE"/lean/KLP2_*.lean; do echo "  lake env lean $REL/$(basename "$f")"; done
  echo
  echo "sha256:"
  (cd "$HERE/lean" && shasum -a 256 KLP2_*.lean)
  echo
} > "$OUT"
for f in "$HERE"/lean/KLP2_*.lean; do
  b=$(basename "$f")
  start=$(date +%s)
  res=$(cd "$PROJ" && nice -n 10 lake env lean "$REL/$b" 2>&1); rc=$?
  end=$(date +%s)
  {
    echo "=== $b (exit $rc, $((end - start)) s) ==="
    echo "$res"
    echo
  } >> "$OUT"
  echo "$b exit $rc $((end - start)) s" >> "$HERE/lean_progress.log"
done
echo "ALLDONE" >> "$HERE/lean_progress.log"
