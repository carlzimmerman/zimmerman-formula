# voting runs first, 5 processes
cd "$(dirname "$0")"; L=../../_external_data/gwp14b
python3 -B grid.py 5 vote:7 ctrl:7 > $L/q1.log 2>&1
python3 -B groups.py 5 vote nopush > $L/q2.log 2>&1
python3 -B galrun.py vote 5 3e11,1e11,1e10,1e9 all > $L/q3.log 2>&1
python3 -B grid.py 5 nobreak:7 drag50:3 drag112:3 wb800:3 wb1000:3 > $L/q4.log 2>&1
python3 -B groups.py 5 drag50 drag112 wb800 wb1000 > $L/q5.log 2>&1
for r in "drag50 q=.1" "drag112 q=.225" "wb800 wb=800" "wb1000 wb=1000"; do set -- $r
python3 -B galrun.py $1 5 3e11 3,6,9,10 $2 > $L/q6.log 2>&1; done
python3 -B galrun.py drag50s 5 1e9 3,4,5,8 q=.1 > $L/q7.log 2>&1
python3 -B galrun.py drag112s 5 1e9 3,4,5,8 q=.225 >> $L/q7.log 2>&1
python3 -B galgrade.py > $L/q8.log 2>&1; python3 -B score.py >> $L/q8.log 2>&1; python3 -B groups.py 1 >> $L/q8.log 2>&1
