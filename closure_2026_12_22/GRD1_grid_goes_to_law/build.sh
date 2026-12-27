#!/bin/bash
# GRD1: compile the whole lane from source into an empty folder:  bash build.sh [JOBS]   (files that do not need each other compile together, two at a time unless JOBS says otherwise).
# Writes compile.txt (every file, exit codes, axioms) and compile_MUTATE.txt (the altered statements, which must be refused). The modules DRV1, ELV1, SOB1 of the repository's Lean project and Mathlib
# are taken as built there. Nothing is downloaded. The build folder is left in TMPDIR (about 50 MB).
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=$(mktemp -d "${TMPDIR:-/tmp}/grd1_XXXXXX"); mkdir "$BD/log"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN BD ROOT H LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
ALL=$(cd "$H" && ls GRD1_*.lean | sed 's/\.lean//' | grep -v MUTATE)
cat > "$BD/one.sh" <<'X'
#!/bin/bash
"$LEAN" -R "$H" -o "$BD/$1.olean" "$H/$1.lean" > "$BD/log/$1.raw" 2>&1; echo "$1.lean exit $?" >> "$BD/log/$1.raw"; sed -e "s#$ROOT/##g" "$BD/log/$1.raw" > "$BD/log/$1"; touch "$BD/log/$1.done"
X
chmod +x "$BD/one.sh"
{ printf 'all:'; for m in $ALL GRD1_MUTATE; do printf ' %s/log/%s.done' "$BD" $m; done; echo
  for m in $ALL GRD1_MUTATE; do printf '%s/log/%s.done:' "$BD" $m; for i in $(grep '^import GRD1_' "$H/$m.lean" | sed 's/import //'); do printf ' %s/log/%s.done' "$BD" $i; done; printf '\n\t@%s/one.sh %s\n' "$BD" $m; done; } > "$BD/Makefile"
make -s -j "${1:-2}" -f "$BD/Makefile" all
for m in $ALL; do cat "$BD/log/$m"; done > "$H/compile.txt"; cat "$BD/log/GRD1_MUTATE" > "$H/compile_MUTATE.txt"
want=$(echo $ALL | wc -w | tr -d ' '); n=$(grep -c "\.lean exit 0" "$H/compile.txt"); m=$(grep -ci "error: Type mismatch" "$H/compile_MUTATE.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt")
odd=$(grep "depends on axioms" "$H/compile.txt" | grep -vc "\[propext, Classical.choice, Quot.sound\]"); s=$(grep -c "sorry" "$H/compile.txt")
if [ "$n" = "$want" ] && [ "$m" = 5 ] && [ "$e" = 5 ] && [ "$odd" = 0 ] && [ "$s" = 0 ]; then echo "all $n files accepted, all five altered statements refused, no axiom beyond Lean's three"; else echo "FAILED accepted=$n of $want refused=$m errors=$e odd=$odd sorry=$s"; exit 1; fi
