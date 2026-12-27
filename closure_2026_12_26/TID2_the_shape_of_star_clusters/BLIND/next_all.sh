#!/bin/sh
# one job at a time on the chip
cd "$(dirname "$0")"
nice -n 8 python3 -B -W ignore next_nb.py run 0 6 A,B,N2
nice -n 8 python3 -B -W ignore next_nb.py run 0 6 C
nice -n 8 python3 -B -W ignore next_nb.py run 6 14 A,B,N2,C
