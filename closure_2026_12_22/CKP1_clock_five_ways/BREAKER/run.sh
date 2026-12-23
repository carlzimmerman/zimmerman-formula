#!/bin/bash
# from anywhere: run.sh <program> [args]; takes one of the lane's two places
H=$(cd "$(dirname "$0")" && pwd); B=$H/../board; L=; while [ -z "$L" ]; do for i in 1 2; do mkdir "$B/.py_lock$i" 2>/dev/null && L="$B/.py_lock$i" && break; done; [ -z "$L" ] && sleep 5; done; trap 'rmdir "$L"' EXIT
cd "$H"; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B "$@"; e=$?; echo "exit $e"; exit $e
