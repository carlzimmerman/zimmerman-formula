#!/bin/bash
# the drift once more, in this mirror: made-up clusters of Newton recomputed with the right squeeze (168), those of the law too (80)
cd "$(dirname "$0")/TID1_does_the_tide_move_small_star_clusters"; P="nice -n 8 python3 -B -W ignore"; D=../../_external_data/tid1; L=../logs
cp ../../../lib_*.npz $D/; rm -f $D/liblaw_*.npz
(for w in 0 1 2; do $P tid1_law.py $w 3 > $L/law_$w.log 2>&1 & done; wait; for w in 0 1 2; do $P tid1_flow_ask.py law $w 3 suf=law > $L/ask_law_$w.log 2>&1 & done; wait; echo "law asked") &
(for v in "fore" "sizeup size=1.259" "sizedown size=0.794" "massup mass=1.259" "massdown mass=0.794" "calm births=virial" "loose births=open" "tight births=small" "wide births=wide" "again seed=99"; do t=${v%% *}; o=${v#* }; [ "$t" = "$o" ] && o=""; for w in 0 1 2; do $P tid1_flow_ask.py $t $w 3 $o > $L/ask_${t}_$w.log 2>&1 & done; wait; echo "asked $t"; done) &
wait; $P tid1_flow_read.py > $L/flow_read.log 2>&1; echo "read, exit $?"; $P tid1_fore.py > $L/fore.log 2>&1; echo "fore, exit $?"
