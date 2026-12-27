#!/bin/bash
# WBM28: made-up companions, then planted skies, before the rules' reading. At most 4 at a time.
cd "$(dirname "$0")"; P="nice python3 -B wbm28.py"
( $P lib zones; $P lib heavy ) > lib_1.out 2>&1 & ( $P lib few; $P lib many ) > lib_2.out 2>&1 & wait
$P plant old 0 0 0 4 > plant_a.out 2>&1 & $P plant old 1 1 0 4 > plant_b.out 2>&1 & $P plant old 2 2 0 4 > plant_c.out 2>&1 & $P plant old 2.5 1 0 4 > plant_d.out 2>&1 & wait
echo "queue28 done"
