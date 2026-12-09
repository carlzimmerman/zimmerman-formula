#!/bin/sh
# TIDAL_REGRADE: re-run every stage in order. Each script checks its pins, writes its own .json/.out/.log,
# and exits non-zero if a control fails. kappa = 1/2 and 5.41 FITTED; no network; footings never pooled.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for s in tr_bins tr_g1 tr_fit tr_g2 tr_cross tr_nscan tr_shape tr_numbers; do
    echo "== $s"
    nice -n 15 python3 -B "$s.py" > "$s.log" 2>&1 || { echo "FAILED: $s (see $s.log)"; exit 1; }
done
echo "== all stages done"
