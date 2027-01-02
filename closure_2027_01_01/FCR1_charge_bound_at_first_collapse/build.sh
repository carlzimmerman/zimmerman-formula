#!/bin/bash
# FCR1: compile FCR1.lean with the pinned Lean and Mathlib of fable_independent_2026/lean_2026 (read only) and list the axioms of every theorem.
H="$(cd "$(dirname "$0")" && pwd)"; T="$(mktemp -d)"; F="$T/FCR1_ax.lean"
cat "$H/FCR1.lean" > "$F"
for t in no_charge_is_newton enough_charge_is_law between monotone_in_charge joining_dilutes; do echo "#print axioms FCR1.$t" >> "$F"; done
cd "$H/../../fable_independent_2026/lean_2026" && lake env lean "$F"; e=$?
grep -c sorry "$H/FCR1.lean" | sed 's/^/lines with sorry in FCR1.lean: /'; echo "exit $e"
