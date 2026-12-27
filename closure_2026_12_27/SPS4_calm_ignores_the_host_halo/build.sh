#!/bin/bash
# SPS4: compile the lane from source into an empty folder:  bash build.sh
# Needs elan and the built Mathlib of fable_independent_2026/lean_2026 (as SPS2); reads that folder, writes nothing into it.
# Writes compile.txt (SPS4_Main: exit code, axioms) and compile_MUTATE.txt (six altered statements, each must be refused).
# The build folder is made in TMPDIR and removed at the end.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=$(mktemp -d "${TMPDIR:-/tmp}/sps4_XXXXXX")
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
"$LEAN" -R "$H" -o "$BD/SPS4_Main.olean" "$H/SPS4_Main.lean" > "$BD/main.raw" 2>&1; echo "SPS4_Main.lean exit $?" >> "$BD/main.raw"
: > "$BD/mut.raw"
for i in 1 2 3 4 5 6; do
  "$LEAN" -R "$H" "$H/SPS4_MUTATE_$i.lean" >> "$BD/mut.raw" 2>&1; echo "SPS4_MUTATE_$i.lean exit $?" >> "$BD/mut.raw"
done
sed -e "s#$ROOT/##g" -e "s#\.\./\.\./##g" "$BD/main.raw" | grep -vE "linter|^Hint|^  \[apply\]|^Note|^$|not explicitly referenced" > "$H/compile.txt"
sed -e "s#$ROOT/##g" -e "s#\.\./\.\./##g" "$BD/mut.raw" > "$H/compile_MUTATE.txt"
rm -rf "$BD"
ok=$(grep -c "SPS4_Main.lean exit 0" "$H/compile.txt"); ax=$(grep -c "depends on axioms" "$H/compile.txt")
std=$(grep "depends on axioms" "$H/compile.txt" | grep -c "\[propext, Classical.choice, Quot.sound\]$")
s=$(grep -ci "sorry" "$H/compile.txt"); refused=$(grep -cE "SPS4_MUTATE_[1-6].lean exit [1-9]" "$H/compile_MUTATE.txt")
if [ "$ok" = 1 ] && [ "$ax" = 21 ] && [ "$std" = 21 ] && [ "$s" = 0 ] && [ "$refused" = 6 ]; then
  echo "ACCEPTED: SPS4_Main compiles, 21 theorems on Lean's three standard axioms alone, no sorry; all six altered statements refused"
else echo "FAILED main_ok=$ok axioms_lines=$ax standard=$std sorry=$s refused=$refused"; exit 1; fi
