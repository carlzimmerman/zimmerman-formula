#!/bin/bash
# WBM23 step 2: kick tables of the measured law (made-up skies only), then the skies. Finished parts are skipped, so it can be started again.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; K=../../_external_data/wbm20; O=../../_external_data/wbm23
for v in pic pic- pic+; do for f in can alt; do for s in old new solved; do [ -f "$K/kick_${s}_${v}_${f}1.npz" ] || echo "kick $s $v $f"; done; done; done | xargs -P "${1:-5}" -L 1 nice -n 10 python3 -B wbm23_sky.py >> sky.out 2>&1
echo "kicks finished $(date '+%H:%M')" >> queue23.log
for s in 100 200 300 400; do for f in can alt; do [ -f "$O/sky_${f}_1_$s.npz" ] || echo "sky $f 6 $s"; done; done | xargs -P "${1:-5}" -L 1 nice -n 10 python3 -B wbm23_sky.py >> sky.out 2>&1
echo "skies finished $(date '+%H:%M')" >> queue23.log
