#!/bin/bash
# compile CLS.lean, write compile.txt. No sorry and only the standard axioms are allowed.
H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../../.." && pwd); cd "$R/fable_independent_2026/lean_2026" || exit 1
lake env lean "$H/CLS.lean" > "$H/compile.raw" 2>&1; e=$?
sed -e "s#$R/##g" "$H/compile.raw" > "$H/compile.txt"; rm "$H/compile.raw"; echo "CLS.lean exit $e" >> "$H/compile.txt"
if grep -q "sorryAx\|error" "$H/compile.txt"; then echo FAILED; exit 1; fi; tail -1 "$H/compile.txt"; exit $e
