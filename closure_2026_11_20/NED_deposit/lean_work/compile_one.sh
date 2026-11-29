#!/bin/bash
# compile one certificate from the Lean project; writes <dir>/<out> with the output and "exit N"
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
rel="../../closure_2026_11_20/$1"
out="../../closure_2026_11_20/$2"
lake env lean "$rel" > "$out" 2>&1
echo "exit $?" >> "$out"
