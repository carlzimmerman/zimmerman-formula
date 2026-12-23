#!/bin/bash
# from the repository root; waits for the one queue shared with KTN1
L=$PWD/closure_2026_12_22/KTN1_ten_agents/board/.py_lock
until mkdir "$L" 2>/dev/null; do sleep 10; done
trap 'rmdir "$L"' EXIT
cd closure_2026_12_22/SXP1_sixteen_pi/SIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 19 python3 -B size.py > size.out 2>&1
echo "exit $?" >> size.out
MUTATE=1 nice -n 19 python3 -B size.py > size_MUTATE.out 2>&1
echo "exit $?" >> size_MUTATE.out
