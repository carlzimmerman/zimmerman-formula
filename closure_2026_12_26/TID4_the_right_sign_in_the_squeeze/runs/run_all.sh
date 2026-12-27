#!/bin/bash
# every follow-up program of TID2, TID3 and TIDN that uses the squeeze, once more, in this mirror
cd "$(dirname "$0")"; P="nice -n 8 python3 -B -W ignore"; T2=TID2_the_shape_of_star_clusters; T3=TID3_does_the_outside_pull_stretch_star_clusters; TN=TIDN_star_cluster_stream_paper; mkdir -p logs
g() { n=$1; shift; "$@" > logs/$n.log 2>&1 || echo "FAILED $n"; }
case "$1" in
 a) (cd $T2; $P tid2_read.py real yes > tid2_read.out) & (cd $T3; $P tid3_read.py real yes > /dev/null) & g attack2 $P $T2/tid2_attack.py & wait;;
 b) ($P $T2/tid2_onecurve.py real > $T2/tid2_onecurve_real.out) & g swing $P $T2/tid2_swing.py & g young $P $T2/tid2_young.py & wait; g young_ask $P $T2/tid2_young_ask.py sum;;
 c) g common_real $P $T2/tid2_common.py first real & g common_seen $P $T2/tid2_common.py first seen & g crossed $P $T3/tid3_crossed.py & wait;;
 d) for k in "tide 21" "tide 22" "tide 23" "tide 24" "tide-edge 21" "tide-edge 22" "tide-edge 23" "tide-edge 24" "law 21" "law 22" "law 23" "law 24" "law-edge 21" "law-edge 22" "flat 21" "flat 22" "real 0"; do echo $k; done | xargs -P 4 -L 1 $P $T2/tid2_after.py stars > logs/after_stars.log 2>&1; g after_sum $P $T2/tid2_after.py sum;;
 e) g attack3 $P $T3/tid3_attack.py & g reader3 $P $T3/tid3_reader.py & g side $P $TN/tidn_side.py & wait;;
esac
echo "done $1"
