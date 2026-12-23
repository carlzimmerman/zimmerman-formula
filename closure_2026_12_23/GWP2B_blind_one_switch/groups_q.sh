# groups, then the shell-number scatter, after the second cluster queue
while ps -axo command | grep -v grep | grep -q "^sh q2.sh"; do sleep 5; done
python3 groups.py 2 > ../../_external_data/gwp2b/grp.log 2>&1
python3 scatter.py 2 > ../../_external_data/gwp2b/scat.log 2>&1
