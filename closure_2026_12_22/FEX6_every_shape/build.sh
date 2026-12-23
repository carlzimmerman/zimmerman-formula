#!/bin/bash
# FEX6: compile the whole chain again from source into an empty folder (the FEX1, FEX2, FEX4, FEX5 files and the gravity modules it stands on included). Writes compile.txt and compile_MUTATE.txt beside this file.
# The modules DRV1, ELV1 and SOB1 of the repository's Lean project and Mathlib are taken as built there. Nothing is downloaded. Files that do not need each other compile together, at most five at once (first argument changes that).
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); G=$ROOT/astra_63_push/gravity; F=$ROOT/closure_2026_12_22/FEX1_field_everywhere; F5=$ROOT/closure_2026_12_22/FEX5_field_smooth
BD=$(mktemp -d "${TMPDIR:-/tmp}/fex6_XXXXXX"); mkdir "$BD/S2b" "$BD/log"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
ALL="S2b/FormB Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace FEX1_Statement FEX2_Statement FEX4_Statement FEX1_A1 FEX1_A23 FEX1_B FEX1_Main FEX2_P FEX2_M FEX2_U FEX2_Main FEX2_Physical FEX4_Smooth FEX5_Statement FEX5_S FEX5_F FEX5_R FEX5_C FEX5_L2 FEX5_L3 FEX5_L4 FEX5_Join FEX5_Main FEX6_Statement FEX6_A FEX6_B FEX6_H FEX6_C FEX6_D FEX6_V FEX6_F FEX6_Main FEX6_twins FEX6_Review"
cat > "$BD/one.sh" <<'X'
#!/bin/bash
# one.sh ROOTDIR MODULE : compile one file; the log keeps no absolute path
n=$(basename "$2"); "$LEAN" -R "$1" -o "$BD/$2.olean" "$1/$2.lean" > "$BD/log/$n.raw" 2>&1; echo "$n.lean exit $?" >> "$BD/log/$n.raw"
sed -e "s#$ROOT/##g" "$BD/log/$n.raw" > "$BD/log/$n"; touch "$BD/log/$n.done"
X
chmod +x "$BD/one.sh"; export LEAN BD ROOT
where() { case "$1" in FEX6*) echo "$H";; FEX5*) echo "$F5";; FEX*) echo "$F";; *) echo "$G";; esac; }
{ printf 'all:'; for m in $ALL FEX6_MUTATE; do printf ' %s/log/%s.done' "$BD" "$(basename $m)"; done; echo
  for m in $ALL FEX6_MUTATE; do d=$(where $m); printf '%s/log/%s.done:' "$BD" "$(basename $m)"
    for i in $(grep '^import' "$d/$m.lean" | sed 's/import //; s/\./\//g'); do case " $ALL " in *" $i "*) printf ' %s/log/%s.done' "$BD" "$(basename $i)";; esac; done
    printf '\n\t@%s/one.sh %s %s\n' "$BD" "$d" "$m"; done; } > "$BD/Makefile"
make -s -j "${1:-5}" -f "$BD/Makefile" all
: > "$H/compile.txt"; for m in $ALL; do cat "$BD/log/$(basename $m)" >> "$H/compile.txt"; done; cat "$BD/log/FEX6_MUTATE" > "$H/compile_MUTATE.txt"; rm -rf "$BD"
want=$(echo $ALL | wc -w | tr -d ' '); n=$(grep -c "\.lean exit 0" "$H/compile.txt"); m=$(grep -c "error: Type mismatch" "$H/compile_MUTATE.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt")
odd=$(grep "depends on axioms" "$H/compile.txt" | grep -vc "\[propext, Classical.choice, Quot.sound\]")
if grep -q "sorry" "$H/compile.txt"; then echo "sorry found"; exit 1; fi
if [ "$n" = "$want" ] && [ "$m" = 4 ] && [ "$e" = 4 ] && [ "$odd" = 0 ]; then echo "all $n files accepted, all four altered statements refused, no axiom beyond Lean's three"; else echo "FAILED n=$n of $want m=$m e=$e odd=$odd"; exit 1; fi
