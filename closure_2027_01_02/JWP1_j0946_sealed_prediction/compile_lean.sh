#!/bin/bash
# Compiles JWP1.lean and its twin with the repository's Lean project; writes compile.txt and compile_MUTATE.txt.
H="$(cd "$(dirname "$0")" && pwd)"
R="$(cd "$H/../.." && pwd)"
cd "$R/fable_independent_2026/lean_2026" || exit 2
for n in JWP1 JWP1_MUTATE; do
  o="$H/compile.txt"; [ "$n" = JWP1_MUTATE ] && o="$H/compile_MUTATE.txt"
  { time lake env lean "../../closure_2027_01_02/JWP1_j0946_sealed_prediction/$n.lean"; } > "$o" 2>&1
  echo "exit $?" >> "$o"
done
