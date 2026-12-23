# shell number: OWN clusters on canonical (after the voting runs), SCALED galaxies at 1e11
while ps -axo command | grep -v grep | grep -q "grid.py 3 f:old250:1 f:own:3"; do sleep 3; done
python3 scatter.py 3 > ../../_external_data/gwp3b/scat.log 2>&1
