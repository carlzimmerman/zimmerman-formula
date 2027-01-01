#!/bin/bash
# CPT1: compile CPT1.lean with the pinned Lean and Mathlib of fable_independent_2026/lean_2026 (read only) and list the axioms of every theorem.
H="$(cd "$(dirname "$0")" && pwd)"; T="$(mktemp -d)"; F="$T/CPT1_ax.lean"
cat "$H/CPT1.lean" > "$F"
for t in same_path same_flow_ratio same_flow_region patch_bound rest_stays_bound circular_unbound_iff largest_loss record_share; do echo "#print axioms CPT1.$t" >> "$F"; done
cd "$H/../../fable_independent_2026/lean_2026" && lake env lean "$F"; e=$?
grep -c sorry "$H/CPT1.lean" | sed 's/^/lines with sorry in CPT1.lean: /'; echo "exit $e"
