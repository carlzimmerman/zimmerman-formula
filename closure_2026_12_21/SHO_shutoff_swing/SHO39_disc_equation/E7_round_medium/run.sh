# run from this folder: bash run.sh
for k in round shaped iso bk0 bk; do nice -n 10 python3 -W ignore e7_setA.py $k > e7_setA_$k.out 2>&1; done
nice -n 10 python3 -W ignore e7_setA.py checks E7round E7shaped > e7_setA_checks.out 2>&1
