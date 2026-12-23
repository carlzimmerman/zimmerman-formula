# the vote: galaxies on 3 processes, clusters then groups on 3
E=../../_external_data/gwp11b
python3 -B galrun.py vote 3 own 2 1e11,1e10,1e9,3e11 > $E/g1.log 2>&1 &
python3 -B grid.py 3 f:own:3 > $E/cl1.log 2>&1
python3 -B groups.py 3 > $E/grp.log 2>&1
wait; echo finished > $E/queue_done
