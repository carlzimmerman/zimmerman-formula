while ps -axo command | grep -v grep | grep -q "grid.py 3 f:own:3"; do sleep 3; done
python3 grid.py 3 m:own:2 t:own:2 > ../../_external_data/gwp4b/g2.log 2>&1
