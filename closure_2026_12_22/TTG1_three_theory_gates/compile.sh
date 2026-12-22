#!/bin/bash
# TTG1: the Lean file must compile with no error and standard axioms only; its altered twin (the bound 3/4 replaced by 1/2, which is false) must fail.
H="$(cd "$(dirname "$0")" && pwd)"; cd "$H/../../fable_independent_2026/lean_2026" || exit 2
lake env lean "$H/TTG1.lean" > "$H/compile.txt" 2>&1; a=$?; lake env lean "$H/TTG1_MUTATE.lean" > "$H/compile_MUTATE.txt" 2>&1; b=$?
sed -i '' "s#$H/##g" "$H/compile.txt" "$H/compile_MUTATE.txt" 2>/dev/null
echo "TTG1.lean exit $a (0 wanted), TTG1_MUTATE.lean exit $b (not 0 wanted)" | tee -a "$H/compile.txt"; grep -c sorry "$H/TTG1.lean"; [ $a -eq 0 ] && [ $b -ne 0 ]
