#!/bin/bash
# waits for the hidden stars' averages, then runs every known-answer case
cd "$(dirname "$0")"
while [ $(grep -c "stays under" prep.out) -lt 12 ]; do sleep 5; [ -z "$(pgrep -f wbm18_prep.py)" ] && [ $(grep -c "stays under" prep.out) -lt 12 ] && sleep 10 && [ -z "$(pgrep -f wbm18_prep.py)" ] && [ $(grep -c "stays under" prep.out) -lt 12 ] && { echo "prep ended early"; exit 1; }; done
sed -i '' 's/for k in 8 16 24; do/for k in 0 8 16 24; do/; s/echo "solved $f main 24 24"/echo "solved $f main 24 0"; echo "solved $f main 24 24"/' known_all.sh
./known_all.sh > known_all.out 2>&1
