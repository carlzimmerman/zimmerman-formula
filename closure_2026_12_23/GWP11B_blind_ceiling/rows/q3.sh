# rows after the vote of the clusters; a first start also asked for "any" (every charge may be drawn for a throw): stopped after 9 minutes without a finished run
E=../../../_external_data/gwp11b
python3 -B grid.py 2 f:add:1 f:noloss:1 f:seed2:1 f:half:1 t:own:1 f:seed3:1 > $E/rows2.log 2>&1
