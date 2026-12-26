#!/bin/bash
# WBM21 addendum A1: the same made-up skies, pairs closer than 4 arcsec left out of the fit. Finished parts are skipped, so it can be started again after a stop.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; O=../../_external_data/wbm21/a1; export WBM21_ANG=4
need() { [ -f "$O/known_$1_main_1_$2.npz" ]; }
jobs_() {
  for s in 100 200 300; do for f in can alt; do need "${f}_main" $s || echo "$f main 8 $s"; done; done
  for v in heavy light long short; do for f in can alt; do need "${f}_$v" 400 || echo "$f $v 8 400"; done; done
  for f in can alt; do need "${f}_plain-main" 500 || echo "plain $f main 8 500"; done
}
jobs_ | xargs -P "${1:-5}" -L 1 nice -n 8 python3 -B wbm21_known.py >> a1_known21.out 2>&1
echo "finished $(date '+%H:%M')" >> a1_queue21.log
