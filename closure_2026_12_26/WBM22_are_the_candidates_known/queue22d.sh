#!/bin/bash
# WBM22: goes on where queue22c.sh was stopped (one long table held it up for over an hour). Long tables are now read in pieces. One call at a time; what is done is skipped; a second round asks once more for what stayed open.
cd "$(dirname "$0")"
python3 -B wbm22_numbered.py get
python3 -B wbm22_numbered.py get
python3 -B wbm22_numbers.py dr3
python3 -B wbm22_numbers.py dr2
echo "finished d"
