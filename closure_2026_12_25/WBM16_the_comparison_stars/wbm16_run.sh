#!/bin/bash
# WBM16: the one reading, in order. Every step refuses to start before the fetch says DONE (wbm16_lib.need_open). It stops at a failed G1 or G2 and prints which words a failed G3, G4 or G5 takes away.
# WBM16_DRY=folder bash wbm16_run.sh  runs the same steps on WBM15's stars (wbm16_dry.py)
cd "$(dirname "$0")" || exit 1; N=${NPROC:-3}; R=.; [ -n "$WBM16_DRY" ] && R="$WBM16_DRY" && export WBM16_SKYDIR="$WBM16_DRY"
py() { nice -n 10 python3 -B "$@"; }
if [ -z "$WBM16_DRY" ]; then py wbm16_split.py read $N > wbm16_split.out || { cat wbm16_split.out; exit 1; }; fi
py wbm16_count.py find > $R/wbm16_find.out || exit 1
py wbm16_count.py gates > $R/wbm16_gates_first.out || exit 1; cat $R/wbm16_gates_first.out; grep -q "^G[12].*FAIL" $R/wbm16_gates_first.out && { echo "G1 or G2 fails: no word at all"; exit 1; }
py wbm16_sky.py link > $R/wbm16_link.out || exit 1; cat $R/wbm16_link.out
if [ -n "$WBM16_DRY" ]; then printf '%s\n' "C 0 1 .935" "none 0 1 1" "slow30 0 1 .97" "LO 0 1 .96" "HI 0 1 .89" | xargs -P $N -L 1 nice python3 -B wbm16_sky.py > $R/wbm16_sky.out; else bash wbm16_sky.sh > wbm16_sky.out || exit 1; fi
printf '%s\n' main clean ten | xargs -P $N -I{} sh -c "nice -n 10 python3 -B wbm16_half.py field {} 2 > $R/wbm16_half_{}.out 2>&1" || { cat $R/wbm16_half_*.out; exit 1; }
printf '%s\n' "white 1" "white 2" "white 3" "rough 1" "rough 2" "rough 3" | xargs -P $N -L 1 sh -c "nice -n 10 python3 -B wbm16_half.py known \$0 \$1 field 1" > $R/wbm16_g5.out 2>&1; grep "PASS\|FAIL" $R/wbm16_g5.out
py wbm16_count.py gates > $R/wbm16_gates.out; cat $R/wbm16_gates.out
py wbm16_count.py read > $R/wbm16_count.out || exit 1; cat $R/wbm16_count.out
