#!/bin/bash
# run several programs one after the other under one of the lane's locks: ./run.sh "<out name>|<program> <args>" ...
cd "$(dirname "$0")/../../.." || exit 1
B=$PWD/closure_2026_12_22/CKP1_clock_five_ways/board
L=; while [ -z "$L" ]; do for i in 1 2; do mkdir "$B/.py_lock$i" 2>/dev/null && L="$B/.py_lock$i" && break; done; [ -z "$L" ] && sleep 2; done; trap 'rmdir "$L"' EXIT
for j in "$@"; do OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B closure_2026_12_22/CKP1_clock_five_ways/LATE/${j#*|} > "$LATE_TMP/${j%%|*}.log" 2>&1; done
