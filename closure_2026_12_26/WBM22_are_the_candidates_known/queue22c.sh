#!/bin/bash
# WBM22: after queue22b.sh. One call at a time. The catalogues VizieR left out, then every table still open, then our 338 numbers in DR3 and DR2 if not complete.
cd "$(dirname "$0")"
while pgrep -f queue22b.sh > /dev/null; do sleep 10; done
python3 -B wbm22_columns_again.py
python3 -B wbm22_numbered.py get
python3 -B wbm22_numbers.py dr3
python3 -B wbm22_numbers.py dr2
echo "finished c"
