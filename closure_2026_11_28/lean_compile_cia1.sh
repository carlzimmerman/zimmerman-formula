#!/bin/bash
# compile the CIA1 certificate and its twin, one at a time; store output and exit code beside them
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; L=closure_2026_11_28/CIA1_gs4_24110_ci21_aperture_search
cd "$ROOT/fable_independent_2026/lean_2026" || exit 9
lake env lean ../../$L/CIA1.lean > "$ROOT/$L/compile.txt" 2>&1; echo "exit $?" >> "$ROOT/$L/compile.txt"
lake env lean ../../$L/CIA1_MUTATE.lean > "$ROOT/$L/compile_MUTATE.txt" 2>&1; echo "exit $?" >> "$ROOT/$L/compile_MUTATE.txt"
sed -i '' "s|$ROOT/||g; s|$HOME|<home>|g" "$ROOT/$L/compile.txt" "$ROOT/$L/compile_MUTATE.txt"
echo "LEAN DONE"
