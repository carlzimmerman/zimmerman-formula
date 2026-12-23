#!/bin/bash
# w20.sh <tree> <20|21> <way>: WFI20's sum, or WFI21's graft of it, in a tree of copies
X="$(cd "$(dirname "$0")/.."; pwd)"; E="$(dirname "$X")"; if [ $2 = 20 ]; then . "$E/wfi20/env.sh"; else . "$E/wfi21/env.sh"; export WFI20_STORE="$E/wfi21/w20"; fi
export WFI14_STORE="$E/wfi14" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; s=$SECONDS
if [ $2 = 20 ]; then cd "$X/$1/closure_2026_12_22/WFI20_one_halo_hosts_found_again"; nice -n 5 python3 -W ignore -B wfi20_sum.py real $3 > "$X/run/w20_$1_$2_$3.log" 2>&1
else cd "$X/$1/closure_2026_12_22/WFI21_decade_light_own_distances"; nice -n 5 python3 -W ignore -B wfi21_later.py sum $3 > "$X/run/w20_$1_$2_$3.log" 2>&1; fi
echo "$1 $2 $3 exit $? $((SECONDS-s)) s"
