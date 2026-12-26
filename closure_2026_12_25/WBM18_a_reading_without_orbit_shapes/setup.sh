#!/bin/bash
# everything that is made before a reading: libraries of orbits, tables (ten parts), what one hidden star adds. Four jobs at a time
cd "$(dirname "$0")"
(for f in newton can alt; do echo "wbm18_fit.py lib $f"; done; for i in 1 2 3 4 5 6 7 8 9 10; do echo "wbm18_tables.py part $i"; done) | xargs -P 4 -L 1 nice -n 8 python3 -B
nice -n 8 python3 -B wbm18_tables.py sum > wbm18_tables.out 2>&1
./prep.sh old solved > prep.out 2>&1; ./prep.sh new >> prep.out 2>&1
