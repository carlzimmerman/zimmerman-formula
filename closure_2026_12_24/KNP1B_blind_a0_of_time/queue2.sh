# second stage, 6 at a time. Stops if a known answer failed
cd "$(dirname "$0")"; grep -q FAIL known2.out && exit 1
for s in 1 2; do T=""; [ $s = 2 ] && T=s2
for r in "q1 1" "q45 .45"; do set -- $r; python3 -B galrun.py $1$T 6 3e11 3,6,9,10 p=1 rate=1 q=$2 seed=$s
python3 -B galrun.py t_$1$T 6 1e9 3,4,5,8 p=1 rate=1 q=$2 seed=$s; cat ../../_external_data/knp1b/gal_t_$1$T.txt >> ../../_external_data/knp1b/gal_$1$T.txt
[ $s = 1 ] && python3 -B galrun.py $1_B 6 3e11 3,6,9,10 p=1 rate=1 q=$2 both0=1; done
python3 -B grid.py 6 q1$T:3 q45$T:3; python3 -B groups.py 6 q1$T q45$T > /dev/null; done
python3 -B stage2.py; echo QUEUE DONE
