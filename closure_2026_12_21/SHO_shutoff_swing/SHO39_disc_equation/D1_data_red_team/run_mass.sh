#!/bin/bash
# all mass changes, one process
cd "$(dirname "$0")"; for k in 0 1 2 3 4 5; do nice -n 10 python3 d1_mass.py $k || exit 1; done
