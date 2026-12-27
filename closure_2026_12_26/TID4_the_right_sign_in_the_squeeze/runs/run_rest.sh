#!/bin/bash
# the remaining follow-up programs, in this mirror
cd "$(dirname "$0")"; P="nice -n 8 python3 -B -W ignore"; T2=TID2_the_shape_of_star_clusters; T3=TID3_does_the_outside_pull_stretch_star_clusters
$P $T2/tid2_common.py table > logs/common_table.log 2>&1; echo "common table $?"
rm -f ../_external_data/tid3/common/real_0.json ../_external_data/tid3/rings_*.npz
(cd $T3; $P tid3_common.py run 0 37 > ../logs/common3_run.log 2>&1; echo "common3 run $?"; $P tid3_common.py table > ../logs/common3_table.log 2>&1; echo "common3 table $?") &
(for k in nb cb cr ab qb; do for s in 1 2; do echo $k $s; done; done | xargs -P 2 -L 1 $P $T3/tid3_after.py stars > logs/after3_stars.log 2>&1; $P $T3/tid3_after.py sum > logs/after3_sum.log 2>&1; echo "after3 sum $?") & wait
