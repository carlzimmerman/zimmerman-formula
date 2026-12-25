#!/bin/bash
# Restartable: finished pieces are skipped. Skies first; the real galaxies are fitted only if control 1 says PASS on all 16.
cd "$(dirname "$0")" || exit 1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1; W=../../_external_data/hbm3
for k in $(seq 0 15); do [ -s $W/plant_$(printf %02d $k).json ] || echo $k; done | nice -n 5 xargs -P 7 -n 1 python3 -B hbm3.py plant >> hbm3_plant.log 2>&1
python3 -B hbm3_plant_sum.py > hbm3_plant_sum.out
grep -q "CONTROL 1: 16 skies.*-> PASS" hbm3_plant_sum.out || { echo "control 1 did not pass on 16 skies; real galaxies NOT fitted"; exit 1; }
echo "control 1 passed; real galaxies start"
{ for f in canonical alt; do for x in AC:base C:base A:base AC:nobright C:nobright; do echo $f:$x; done; done
echo canonical:AC:half; echo canonicalx10:AC:base; echo canonical:AC:seed2; echo alt:AC:seed2; echo R1NFW:AC:base; echo R2DC14:AC:base
for r in q02 f1 q05 nodet sig10 noadc err0 err6; do for f in canonical alt; do for s in AC C A; do echo $f:$s:$r; done; done; done; } | while IFS=: read -r f s r; do [ -s $W/run_${f}_${s}_${r}.json ] || echo $f:$s:$r; done | nice -n 5 xargs -P 7 -n 1 python3 -B hbm3.py run
python3 -B hbm3_sum.py > hbm3_sum.out 2>&1; echo "ALL DONE"
