#!/bin/bash
# one program under the lane's Python lock: run.sh name [mutate]. Run from anywhere; the lock is given back between programs.
D="$(cd "$(dirname "$0")" && pwd)"; L="$D/../board/.py_lock"; O="$D/$1.out"
if [ "$2" = mutate ]; then export MUTATE=1; O="$D/$1_MUTATE.out"; fi
until mkdir "$L" 2>/dev/null; do sleep 15; done
trap 'rmdir "$L"' EXIT; trap 'exit 1' INT TERM
cd "$D"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 19 python3 -B "$1.py" > "$O" 2>&1; echo "exit $?" >> "$O"
