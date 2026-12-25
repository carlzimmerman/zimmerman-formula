#!/bin/bash
# one made-up set for part 1 through the same programs as the real stars: name, noise, number
set -e
P="nice -n 10 python3 -B"
W2_MODE=dry $P w2_test.py fake $1 $2 $3
export W2_MODE=$1
for i in 0 1 2; do $P w2_fit.py $i 3; done
$P w2_noise.py tune base
for r in TURNS MATCHED; do $P w2_noise.py $r base 0 1 8; done
[ -e ../../../_external_data/wbm16_second/$1/sky_field_C_base_0.npz ] || $P w2_sky.py C field 0 6
[ -e ../../../_external_data/wbm16_second/$1/sky_field_C_gauss_0.npz ] || $P w2_sky.py C field 0 6 gauss
$P w2_word.py
