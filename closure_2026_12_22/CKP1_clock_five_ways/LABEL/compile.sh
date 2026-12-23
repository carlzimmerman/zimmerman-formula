#!/bin/bash
# from the repository root: bash closure_2026_12_22/CKP1_clock_five_ways/LABEL/compile.sh
D=$PWD/closure_2026_12_22/CKP1_clock_five_ways
while ! mkdir "$D/board/.lean_lock" 2>/dev/null; do sleep 5; done
trap 'rmdir "$D/board/.lean_lock"' EXIT
cd fable_independent_2026/lean_2026
{ nice -n 19 lake env lean -j1 "$D/LABEL/LABEL.lean" 2>&1; echo "exit $?"; } | sed "s#$D/##" | tee "$D/LABEL/compile.txt"
