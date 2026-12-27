#!/bin/bash
# the speeds (TID1, part 2) once more, in this mirror, with the 168 recomputed clusters
cd "$(dirname "$0")/TID1_does_the_tide_move_small_star_clusters"; P="nice -n 8 python3 -B -W ignore"; L=../logs
for v in "fore" "sizeup size=1.259" "sizedown size=0.794" "massup mass=1.259" "massdown mass=0.794" "calm births=virial" "loose births=open" "tight births=small" "wide births=wide" "other doubles=other" "more doubles=more"; do t=${v%% *}; o=${v#* }; [ "$t" = "$o" ] && o=""; for w in 0 1 2 3; do $P tid1_ask.py $t $w 4 $o > $L/w_${t}_$w.log 2>&1 & done; wait; echo "speeds asked $t"; done
$P tid1_fore.py > $L/w_fore.log 2>&1; echo "forecast, exit $?"; $P tid1_read.py > $L/w_read.log 2>&1; echo "read, exit $?"
