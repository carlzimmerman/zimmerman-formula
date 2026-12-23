# after the galaxies' vote: clusters, rows, groups, 3 processes at a time
E=../../_external_data/gwp9b
while ps -axo command | grep -v grep | grep -q "galrun.py vote"; do sleep 3; done
python3 -B grid.py 3 f:own:3 > $E/cl1.log 2>&1
python3 -B grid.py 3 f:ctrl:3 f:slow:1 f:seed2:1 > $E/cl2.log 2>&1
python3 -B galrun.py slow 3 own 2 1e11 tx=10 > $E/g2.log 2>&1
python3 -B galrun.py seed2 3 own 2 1e11 seed=2 >> $E/g2.log 2>&1
python3 -B groups.py 3 > $E/grp.log 2>&1
echo finished > $E/queue_done
