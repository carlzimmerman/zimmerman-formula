#!/bin/sh
# RAD1 reported resolution check of the (ii) source: SHK1 S1 BASE canonical 10.45 at N_z = 200 and 800 (recorder copy).
export SHK1_ZGRID=equal SHK1_OUTD=fluid_runs_res SHK1_DTFAC=0.25 RAD1_REC_DIR="$1"
printf "base canonical 10.45 1.5 nan 200\nbase canonical 10.45 1.5 nan 800\n" | xargs -P 2 -L 1 sh -c '/usr/bin/time -p nice -n 19 python3 -I -B rad1_fluid.py "$0" "$1" "$2" "$3" "$4" "$5"'
