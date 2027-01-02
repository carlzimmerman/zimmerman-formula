#!/bin/bash
# FMZ1: compile FMZ1.lean with the pinned Lean and Mathlib of fable_independent_2026/lean_2026 (read only) and list the axioms of every theorem.
H="$(cd "$(dirname "$0")" && pwd)"; T="$(mktemp -d)"; F="$T/FMZ1_ax.lean"
cat "$H/FMZ1.lean" > "$F"
for t in k2_n2 k2_o3n2 few_cannot ordered measured_short all_below shift_keeps_order sabotaged_above; do echo "#print axioms FMZ1.$t" >> "$F"; done
cd "$H/../../fable_independent_2026/lean_2026" && lake env lean "$F"; e=$?
grep -c sorry "$H/FMZ1.lean" | sed 's/^/lines with sorry in FMZ1.lean: /'; echo "exit $e"
