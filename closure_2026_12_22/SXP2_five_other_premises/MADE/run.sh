#!/bin/bash
# from the repository root; takes the shared python lock
D=$PWD/closure_2026_12_22/SXP2_five_other_premises/MADE
L=$PWD/closure_2026_12_22/KTN1_ten_agents/board/.py_lock
until mkdir "$L" 2>/dev/null; do sleep 5; done
trap 'rmdir "$L"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 19 python3 -B "$D/made.py" > "$D/made.out" 2>&1
MADE_MUTATE=1 nice -n 19 python3 -B "$D/made.py" > "$D/made_MUTATE.out" 2>&1
true
