# all runs, 6 at a time. Stops if a known answer failed
cd "$(dirname "$0")"; grep -q FAIL known.out && exit 1
for s in "A" "B both0=1"; do set -- $s; S=$1; X=$2
for r in "ctl" "p1 p=1" "rate rate=1" "p05 p=.5"; do set -- $r; python3 -B galrun.py ${S}_$1 6 3e11 3,6,9,10 $2 $X; done
python3 -B galgrade.py $S | while read f t p; do FOOT=$f python3 -B galrun.py n_${S}_${t}_$f 6 3e11 3,6,9,10 p=$p $X </dev/null; sed "s/^n_//" ../../_external_data/knp1b/gal_n_${S}_${t}_$f.txt >> ../../_external_data/knp1b/gal_${S}_$t.txt; done; done
for r in "ctl" "p1 p=1" "rate rate=1" "p05 p=.5"; do set -- $r; python3 -B galrun.py S_$1 6 3e11 9 $2 seed=2; done
python3 -B galgrade.py; echo QUEUE DONE
