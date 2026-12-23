#!/bin/bash
# from the repository root; waits for the one Lean queue shared with KTN1
R=$PWD
L=$R/closure_2026_12_22/KTN1_ten_agents/board/.lean_lock
until mkdir "$L" 2>/dev/null; do sleep 10; done
trap 'rmdir "$L"' EXIT
cd fable_independent_2026/lean_2026
nice -n 19 lake env lean -j1 "$R/closure_2026_12_22/SXP1_sixteen_pi/SIZE/SIZE.lean" 2>&1 | sed 's|.*/SIZE.lean|SIZE.lean|' > "$R/closure_2026_12_22/SXP1_sixteen_pi/SIZE/lean.out"
echo "exit ${PIPESTATUS[0]}" >> "$R/closure_2026_12_22/SXP1_sixteen_pi/SIZE/lean.out"
