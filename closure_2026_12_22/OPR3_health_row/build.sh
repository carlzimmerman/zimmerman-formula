#!/bin/bash
# OPR3: compile this lane's Lean files again from source into an empty folder, one process at a time. Writes compile.txt.
# First recompile_record.py builds, from source, every repository module they import (and the record's own S14b
# theorems named in RESULT.md); it writes compile_record.txt. Mathlib is taken as built. Nothing is downloaded.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=$(mktemp -d "${TMPDIR:-/tmp}/opr3_XXXXXX")
python3 "$H/recompile_record.py" "$BD" || exit 1
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
trap 'rm -rf "$BD"' EXIT
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2; : > "$H/compile.txt"
for m in OPR3_Abstract OPR3_Exists OPR3_Medium OPR3_Galaxy OPR3_Twin OPR3_Shell OPR3_RecordAxioms; do
  "$LEAN" -R "$H" -o "$BD/$m.olean" "$H/$m.lean" > "$BD/raw" 2>&1; e=$?
  echo "$m.lean exit $e" >> "$H/compile.txt"; sed "s#$ROOT/##g" "$BD/raw" >> "$H/compile.txt"
done
rm -rf "$BD"
if grep -q "sorryAx\|exit [1-9]" "$H/compile.txt" "$H/compile_record.txt"; then echo FAILED; exit 1; fi
if grep -nE "\b(sorry|admit|native_decide)\b|^axiom" "$H"/OPR3_*.lean; then echo "forbidden word"; exit 1; fi
echo "all files accepted"
