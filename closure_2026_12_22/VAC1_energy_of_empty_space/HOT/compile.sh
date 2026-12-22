#!/bin/bash
D=$(cd "$(dirname "$0")" && pwd)
cd "$D/../../../fable_independent_2026/lean_2026" || exit 1
for f in HOT HOT_TWINS_FALSE; do lake env lean "$D/$f.lean" > "$D/compile_$f.txt" 2>&1; echo "$f exit $?" >> "$D/compile_$f.txt"; done
