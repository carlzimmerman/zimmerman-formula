#!/bin/bash
# information, question 5: sigma 0.03 and 0.02 again on 128^3, two seeds
cd "$(dirname "$0")" || exit 9; z=0.3125
for s in .03 .02; do for q in 2 1; do t=_sig$s; e=; [ $q = 2 ] && { t=${t}_s2; e=seed=2; }; for f in canonical alt; do echo "100 128 1 $f T1T2 sig=$s tag=$t $e"; echo "20 128 $z $f T1T2 sig=$s tag=$t $e"; done; done; done | sed 's/ *$//' | nice -n 10 xargs -P $1 -L 1 python3 -W ignore -B mesh.py run >> run_mesh5.log 2>&1
echo "run_mesh5 exit $?" >> run_mesh5.log
