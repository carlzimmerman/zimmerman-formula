#!/bin/bash
# compile IND_FEX.lean on top of the FEX chain (sources in ../../FEX1_field_everywhere, as in its build.sh), writes compile_fex.txt. About 17 modules.
H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../../.." && pwd); G=$R/astra_63_push/gravity; F=$R/closure_2026_12_22/FEX1_field_everywhere; BD=$(mktemp -d "${TMPDIR:-/tmp}/indfex_XXXXXX"); mkdir "$BD/S2b"
cd "$R/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
one() { "$LEAN" -R "$1" -o "$BD/$2.olean" "$1/$2.lean" > "$BD/raw" 2>&1; echo "$2.lean exit $?" >> "$BD/log"; }
one "$G" S2b/FormB; for m in Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace; do one "$G" $m; done
for m in FEX1_Statement FEX2_Statement FEX1_A1 FEX1_A23 FEX1_B FEX2_P FEX2_M FEX2_U FEX1_Main FEX2_Main FEX2_Physical; do one "$F" $m; done
one "$H" IND_FEX; sed -e "s#$R/##g" "$BD/raw" "$BD/log" > "$H/compile_fex.txt"; rm -rf "$BD"
if grep "exit" "$H/compile_fex.txt" | grep -qv "exit 0" || grep -q sorryAx "$H/compile_fex.txt"; then echo FAILED; exit 1; else echo OK; fi
