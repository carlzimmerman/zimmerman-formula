# voting runs, 5 processes; galaxies, clusters and control, groups, then second seeds and the easy masses
cd "$(dirname "$0")"; L=../../_external_data/gwp12b
python3 -B galrun.py vote 5 3e11,1e11,1e10,1e9 > $L/q1.log 2>&1
python3 -B grid.py 5 vote:3 ctrl:3 seed2:1 > $L/q2.log 2>&1
python3 -B groups.py 5 > $L/q3.log 2>&1
python3 -B galrun.py seed2 5 3e11,1e11 seed=2 > $L/q4.log 2>&1
python3 -B galgrade.py > $L/q5.log 2>&1; python3 -B score.py >> $L/q5.log 2>&1
