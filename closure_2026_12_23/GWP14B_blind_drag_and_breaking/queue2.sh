# after the vote was read; no vote: is the miss at 3e11 Msun firm, and do seeds, steps or choice 1 of PLAN.md turn a word?
cd "$(dirname "$0")"; L=../../_external_data/gwp14b
for r in "xseed2 seed=2" "xseed3 seed=3"; do set -- $r; python3 -B galrun.py $1 5 3e11 all $2 > $L/q9.log 2>&1; done
python3 -B galrun.py xhalf 5 3e11 3,6,9,10,11 wid=.025 cap=2e-4 tf=5e-4 ad=.025 > $L/q9.log 2>&1
python3 -B galrun.py xshells2 5 3e11 9,10,11 n=32000 > $L/q9.log 2>&1
python3 -B galrun.py xboth0 5 3e11,1e11,1e10,1e9 all both0=1 > $L/q9.log 2>&1
python3 -B extra.py 5 run > $L/q10.log 2>&1
python3 -B extra.py 1 read > $L/q11.log 2>&1; python3 -B galgrade.py >> $L/q11.log 2>&1; python3 -B score.py >> $L/q11.log 2>&1; python3 -B groups.py 1 >> $L/q11.log 2>&1
