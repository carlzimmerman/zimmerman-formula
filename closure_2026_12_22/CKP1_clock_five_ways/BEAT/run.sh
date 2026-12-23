#!/bin/bash
# from the repository root: run.sh <program and arguments>, under the lane's lock
B=$PWD/closure_2026_12_22/CKP1_clock_five_ways/board; L=; while [ -z "$L" ]; do for i in 1 2; do mkdir "$B/.py_lock$i" 2>/dev/null && L="$B/.py_lock$i" && break; done; [ -z "$L" ] && sleep 5; done; trap 'rmdir "$L"' EXIT
cd closure_2026_12_22/CKP1_clock_five_ways/BEAT; time OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B "$@"
