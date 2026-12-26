#!/bin/bash
# WBM22: after queue22a.sh. One call at a time.
cd "$(dirname "$0")"; X=../../_external_data/wbm22
while pgrep -f queue22a.sh > /dev/null; do sleep 10; done
python3 -B wbm22_numbered.py get
python3 -B wbm22_numbers.py dr3
python3 -B wbm22_numbers.py dr2
echo "finished b"
