# voting runs first, 5 processes
cd "$(dirname "$0")"; L=../../_external_data/gwp13b
python3 -B grid.py 5 vote:5 ctrl:5 seed2:1 half:1 nobreak:1 > $L/q1.log 2>&1
python3 -B groups.py 5 > $L/q2.log 2>&1
python3 -B galrun.py vote 5 3e11,1e11,1e10,1e9 all > $L/q3.log 2>&1
python3 -B galrun.py seed2 5 3e11 all seed=2 > $L/q4.log 2>&1
python3 -B galrun.py half 5 3e11 6,9,11 wid=.025 cap=2e-4 tf=5e-4 > $L/q5.log 2>&1
python3 -B galgrade.py > $L/q6.log 2>&1; python3 -B score.py >> $L/q6.log 2>&1
