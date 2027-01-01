#!/bin/bash
# ECS1: everything, at most 5 programs at a time (about 6 minutes on a busy machine)
cd "$(dirname "$0")"
P="python3 -W ignore"
$P ecs1_points.py > ecs1_points.out 2>&1 & $P ecs1_known.py > ecs1_known.out 2>&1 & $P ecs1_known.py matter > ecs1_known_matter.out 2>&1 & $P ecs1_known.py curv > ecs1_known_curv.out 2>&1 & $P ecs1_fold.py > ecs1_fold.out 2>&1 & wait
$P ecs1_matter_check.py > ecs1_matter_check.out 2>&1 & $P ecs1_matter_check.py matter > ecs1_matter_check_matter.out 2>&1 & for n in 1 2 3; do $P ecs1_scan.py $n > ecs1_scan_$n.out 2>&1 & done; wait
$P ecs1_after.py 2 100 > ecs1_after_2_100.out 2>&1 & $P ecs1_after.py 3 100 > ecs1_after_3_100.out 2>&1 & $P ecs1_after.py 1 100 > ecs1_after_1_100.out 2>&1 & $P ecs1_after.py 3 40 > ecs1_after_3_40.out 2>&1 & $P ecs1_after.py 2 20 > ecs1_after_2_20.out 2>&1 & wait
$P ecs1_between.py 2 100 10 > ecs1_between_2_100.out 2>&1 & $P ecs1_between.py 3 100 10 > ecs1_between_3_100.out 2>&1 & $P ecs1_between.py 3 40 3 > ecs1_between_3_40.out 2>&1 & $P ecs1_between.py 2 20 3 > ecs1_between_2_20.out 2>&1 & $P ecs1_between.py 1 100 10 > ecs1_between_1_100.out 2>&1 & wait
$P ecs1_between.py 3 12 1 50 0.006 > ecs1_between_core.out 2>&1 & $P ecs1_core_scan.py > ecs1_core_scan.out 2>&1 & $P ecs1_pull_at_p.py 1 100 10 -19.109599 4.926101 > ecs1_pull_at_p_1_100.out 2>&1 & $P ecs1_pull_at_p.py 2 100 10 -16.718807 3.942083 > ecs1_pull_at_p_2_100.out 2>&1 & $P ecs1_pull_at_p.py 3 100 10 -12.999237 3.231581 > ecs1_pull_at_p_3_100.out 2>&1 & wait
$P ecs1_hidden.py 2 20 > ecs1_hidden_2_20.out 2>&1 & $P ecs1_hidden.py 1 12 > ecs1_hidden_1_12.out 2>&1 & $P ecs1_hidden.py 3 12 50 0.006 > ecs1_hidden_core.out 2>&1 & $P ecs1_hidden.py 2 25 > ecs1_hidden_2_25.out 2>&1 & $P ecs1_hidden.py 2 25.9 > ecs1_hidden_2_25.9.out 2>&1 & wait
$P ecs1_hidden.py 2 25.937 > ecs1_hidden_2_25.937.out 2>&1 & for d in 1e-1 1e-3 1e-5 1e-7; do $P ecs1_edge.py $d > ecs1_edge_$d.out 2>&1 & done; wait
for c in "2 100" "3 100" "3 40" "1 100"; do $P ecs1_join.py $c > "ecs1_join_${c/ /_}.out" 2>&1 & done; $P ecs1_join.py sizes > ecs1_sizes.out 2>&1 & wait
$P ecs1_next_slice.py 2 100 10 2 -6 -14 > ecs1_next_slice_2_100.out 2>&1 & $P ecs1_next_slice.py 3 100 10 2 -6 -11 > ecs1_next_slice_3_100.out 2>&1 & wait
$P ecs1_smooth_core.py 1 100 10 -19.109599 4.926101 .3 .15 .08 .06 .05 .04 > ecs1_smooth_core_1_100.out 2>&1 & $P ecs1_smooth_core.py 2 100 10 -16.718807 3.942083 .6 .4 .3 .25 .2 .15 > ecs1_smooth_core_2_100.out 2>&1 & $P ecs1_smooth_core.py 3 100 10 -12.999237 3.231581 .6 .45 .38 .33 .28 .22 > ecs1_smooth_core_3_100.out 2>&1 & wait
echo done
