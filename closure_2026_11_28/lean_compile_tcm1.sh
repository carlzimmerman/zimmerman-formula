#!/bin/bash
# compile the TCM1 certificate and its twin, one at a time; store output and exit code beside them
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; L=closure_2026_11_28/TCM1_tensor_cone_matched
cd "$ROOT/fable_independent_2026/lean_2026" || exit 9
lake env lean ../../$L/TCM1.lean > "$ROOT/$L/compile.txt" 2>&1; echo "exit $?" >> "$ROOT/$L/compile.txt"
lake env lean ../../$L/TCM1_MUTATE.lean > "$ROOT/$L/compile_MUTATE.txt" 2>&1; echo "exit $?" >> "$ROOT/$L/compile_MUTATE.txt"
sed -i '' "s|$ROOT/||g; s|$HOME|<home>|g" "$ROOT/$L/compile.txt" "$ROOT/$L/compile_MUTATE.txt"
echo "LEAN DONE"
