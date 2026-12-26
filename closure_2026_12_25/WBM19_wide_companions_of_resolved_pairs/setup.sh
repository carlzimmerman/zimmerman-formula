#!/bin/bash
# tables with the outer orbits' own law of sizes, and what one hidden star adds; three jobs at a time
cd "$(dirname "$0")"
for i in 1 2 3 4 5 6 7 8; do echo "part $i"; done | xargs -P 3 -L 1 nice -n 8 python3 -B wbm19_lib.py
nice -n 8 python3 -B wbm19_lib.py sum > wbm19_tables.out 2>&1
(echo "kicks published"; echo "kicks slow") | xargs -P 2 -L 1 nice -n 8 python3 -B wbm19_lib.py >> wbm19_tables.out 2>&1
