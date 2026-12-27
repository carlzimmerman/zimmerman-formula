#!/bin/bash
# SPS2: compile the lane from source into an empty folder:  bash build.sh
# Needs elan and the built Mathlib of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2); reads that folder, writes nothing into it.
# Writes compile.txt (SPS2_Main: exit code, axioms) and compile_MUTATE.txt (the six altered statements, which must be refused).
# The build folder (a few MB) is made in TMPDIR and removed at the end.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=$(mktemp -d "${TMPDIR:-/tmp}/sps2_XXXXXX")
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
"$LEAN" -R "$H" -o "$BD/SPS2_Main.olean" "$H/SPS2_Main.lean" > "$BD/main.raw" 2>&1; echo "SPS2_Main.lean exit $?" >> "$BD/main.raw"
"$LEAN" -R "$H" "$H/SPS2_MUTATE.lean" > "$BD/mut.raw" 2>&1; echo "SPS2_MUTATE.lean exit $?" >> "$BD/mut.raw"
sed -e "s#$ROOT/##g" -e "s#\.\./\.\./##g" "$BD/main.raw" | grep -vE "linter|^Hint|^  \[apply\]|^Note|^$|not explicitly referenced" > "$H/compile.txt"
sed -e "s#$ROOT/##g" -e "s#\.\./\.\./##g" "$BD/mut.raw" > "$H/compile_MUTATE.txt"
rm -rf "$BD"
ok=$(grep -c "SPS2_Main.lean exit 0" "$H/compile.txt"); ax=$(grep -c "depends on axioms" "$H/compile.txt")
std=$(grep "depends on axioms" "$H/compile.txt" | grep -c "\[propext, Classical.choice, Quot.sound\]$")
s=$(grep -ci "sorry" "$H/compile.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt"); bad=$(grep -c "SPS2_MUTATE.lean exit 0" "$H/compile_MUTATE.txt")
if [ "$ok" = 1 ] && [ "$ax" = 17 ] && [ "$std" = 17 ] && [ "$s" = 0 ] && [ "$e" = 6 ] && [ "$bad" = 0 ]; then
  echo "ACCEPTED: SPS2_Main compiles, 17 theorems on Lean's three standard axioms alone, no sorry; all six altered statements refused (6 errors)"
else echo "FAILED main_ok=$ok axioms_lines=$ax standard=$std sorry=$s mutate_errors=$e mutate_ok=$bad"; exit 1; fi
