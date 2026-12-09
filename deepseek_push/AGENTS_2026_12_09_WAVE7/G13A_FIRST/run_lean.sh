#!/bin/sh
# Recompile the lane's Lean files with the repo's local Mathlib build (no network).
set -e
P="$(cd "$(dirname "$0")/../../.." && pwd)/fable_independent_2026/lean_2026"
LP="$P/.lake/build/lib/lean"
for d in "$P"/.lake/packages/*/; do [ -d "$d/.lake/build/lib/lean" ] && LP="$LP:$d/.lake/build/lib/lean"; done
cd "$(dirname "$0")"
LEAN_PATH="$LP" lean G13A_FIRST.lean && echo "G13A_FIRST.lean: exit 0" | tee G13A_FIRST_lean.out
LEAN_PATH="$LP" lean G13A_FIRST_axioms.lean | tee G13A_FIRST_axioms.out
set +e
LEAN_PATH="$LP" lean G13A_FIRST_MUTATE.lean > G13A_FIRST_MUTATE_lean.out 2>&1
echo "MUTATE exit $? (must be 1)"
