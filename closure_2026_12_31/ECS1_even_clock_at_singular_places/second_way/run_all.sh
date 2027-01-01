#!/bin/bash
# Rebuilds the C library and reruns every final script one after the other (one process at a time); each writes its own .out
cd "$(dirname "$0")" || exit 1
clang -O2 -shared -fPIC -o libarc.dylib arc.c -lm || exit 1
run() { o=$1; shift; echo "$(date +%H:%M:%S) $*"; nice python3 "$@" > "$o.out" 2>&1 || echo "   FAILED: $*"; }
run test_known test_known.py
run test_volmax test_volmax.py
run vol_check_regular vol_check_regular.py
run q1_even_ball q1_even_ball.py
run q1_table q1_table.py
run q2_table q2_table.py
run q3a_bcrit q3a_bcrit.py
run q3b_root q3b_root.py
run q3b_rays q3b_rays.py
run local_n3 local_n3.py
run q4_main q4_main.py
run q4_final q4_final.py
run vol_check_AB vol_check_AB.py
run vol_check_q3 vol_check_q3.py
run vol_check_q3b vol_check_q3b.py
run second_variation second_variation.py
run labels labels.py
run lateB lateB.py
run volumes_n2_1 volumes.py 2,1
run volumes_n2_10 volumes.py 2,10
run volumes_n3_10 volumes.py 3,10
run smoothed_centre smoothed_centre.py
run neighbours_fit neighbours_fit.py
run smoothed_missedT smoothed_missedT.py
run n3_threshold_T n3_threshold_T.py
run crossing crossing.py
run q5_check q5_check.py
run scan_wide_n2a scan_wide.py 2 1 10
run scan_wide_n2b scan_wide.py 2 100 1000
run scan_wide_n3 scan_wide.py 3 1 10 100 1000
run scan_before scan_before.py
run scan_hidden scan_hidden.py
run plane_n2_a planeTC.py 2 100 1 10
run plane_n2_b planeTC.py 2 100 100 1000
run plane_n3_a planeTC.py 3 100 1 10
run plane_n3_b planeTC.py 3 100 100 1000
run n1_after_1 n1_after.py 1
run n1_look n1_look.py
run extras1_a extras1.py a
run extras1_b extras1.py b
run extras1_c extras1.py c
run extras2 extras2.py
run q7_lapse_at_crossing q7_lapse_at_crossing.py
echo "$(date +%H:%M:%S) done"
