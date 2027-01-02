#!/bin/bash
# UNL4: compile UNL4.lean with the pinned Lean and Mathlib of fable_independent_2026/lean_2026 (read only) and list the axioms of every theorem.
H="$(cd "$(dirname "$0")" && pwd)"; T="$(mktemp -d)"; F="$T/UNL4_ax.lean"
cat "$H/UNL4.lean" > "$F"
for t in threshold_is_D0 let_go_point full_amount short_iff share_541 rest_pull_factored no_rest_below rest_pull_strictMono; do echo "#print axioms UNL4.$t" >> "$F"; done
cd "$H/../../fable_independent_2026/lean_2026" && lake env lean "$F"; e=$?
grep -c sorry "$H/UNL4.lean" | sed 's/^/lines with sorry in UNL4.lean: /'; echo "exit $e"
