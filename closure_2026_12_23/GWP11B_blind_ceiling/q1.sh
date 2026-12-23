# known answers first; nothing that votes
E=../../_external_data/gwp11b
python3 -B grid.py 6 f:zero:1 f:ctrl:3 > $E/zero.log 2>&1
python3 -B known.py 6 > $E/known.log 2>&1; echo "exit $?" >> $E/known.log
