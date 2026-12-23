#!/bin/bash
# from the repository root; takes the lane's python lock
D=$PWD/closure_2026_12_22/KTN1_ten_agents
L=$D/board/.py_lock
until mkdir "$L" 2>/dev/null; do sleep 15; done
trap 'rmdir "$L"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 19 python3 -B "$D/QUANTUM/quantum.py" > "$D/QUANTUM/quantum.out" 2>&1; echo "exit $?" >> "$D/QUANTUM/quantum.out"
QUANTUM_MUTATE=1 nice -n 19 python3 -B "$D/QUANTUM/quantum.py" > "$D/QUANTUM/quantum_MUTATE.out" 2>&1; echo "exit $?" >> "$D/QUANTUM/quantum_MUTATE.out"
