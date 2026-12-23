#!/bin/bash
# compile the page's Lean file (copied unchanged) and the review's own. No sorry and only the standard axioms are allowed.
H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../../.." && pwd); cd "$R/fable_independent_2026/lean_2026" || exit 1
: > "$H/compile.txt"; bad=0
for f in P2F_as_found Rev; do
  lake env lean "$H/$f.lean" > "$H/compile.raw" 2>&1; e=$?
  sed -e "s#$R/##g" "$H/compile.raw" >> "$H/compile.txt"; echo "$f.lean exit $e" >> "$H/compile.txt"; [ $e -eq 0 ] || bad=1
done
rm "$H/compile.raw"
if grep -q "sorryAx\|error" "$H/compile.txt"; then bad=1; fi
if [ $bad -eq 0 ]; then echo OK; else echo FAILED; fi; exit $bad
