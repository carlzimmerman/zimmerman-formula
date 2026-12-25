#!/bin/bash
# all new skies, three at a time; same kinds, seeds and ratios as closure_2026_12_24/WBM15.../second_program/s2_run.sh. Needs _external_data/wbm16/link.npy (wbm16_sky.py link)
cd "$(dirname "$0")" || exit 1
printf '%s\n' "C 0 8 .935" "C 8 16 .935" "C 16 24 .935" "none 0 8 1" "none 8 16 1" "none 16 24 1" "slow30 0 8 .97" "slow30 8 16 .97" "LO 0 8 .96" "LO 8 16 .96" "HI 0 8 .89" "HI 8 16 .89" "C 24 32 .935" "C 32 40 .935" | xargs -P 3 -L 1 nice -n 10 python3 -B wbm16_sky.py
