#!/bin/bash
# from the repository root; takes the lane's lean lock
D=$PWD/closure_2026_12_22/KTN1_ten_agents
L=$D/board/.lean_lock
until mkdir "$L" 2>/dev/null; do sleep 15; done
trap 'rmdir "$L"' EXIT
cd fable_independent_2026/lean_2026 || exit 1
nice -n 19 lake env lean -j1 "$D/QUANTUM/QUANTUM.lean" 2>&1 | sed "s#$D/##g" > "$D/QUANTUM/compile.txt"
echo "exit ${PIPESTATUS[0]}" >> "$D/QUANTUM/compile.txt"
