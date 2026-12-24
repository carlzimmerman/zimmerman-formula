#!/bin/bash
# WBM7: the skies of both readings, one busy process at a time, after the run with process id $1 has ended.  Start with: nice -n 10 bash run_rest.sh PID
cd "$(dirname "$0")" || exit 1
O=../../_external_data/wbm7
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
while kill -0 "$1" 2>/dev/null; do sleep 5; done
python3 -B wbm7.py sky $O 1 > wbm7_sky.out || exit 1
WBM7_TAG=_blue python3 -B wbm7.py sky $O/blue 1 > wbm7_sky_blue.out || exit 1
echo done > $O/chain.done
