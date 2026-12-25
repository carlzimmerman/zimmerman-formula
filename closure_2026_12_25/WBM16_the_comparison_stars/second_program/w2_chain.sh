#!/bin/bash
# steps 3 to 7 for the mode in W2_MODE; at most 3 processes. Arguments: number of sets for noise, for the main skies, for the other skies
set -e
P="nice -n 10 python3 -B"; N=$1; A=$2; B=$3; H=$((A/2)); K=$((B/2))
$P w2_lib.py run 3 "w2_noise.py tune base" "w2_noise.py tune b10" "w2_noise.py tune nom" "w2_noise.py tune pairs"
for v in base nom b10; do for r in TURNS MATCHED; do $P w2_lib.py run 3 "w2_noise.py $r $v 0 3 $N" "w2_noise.py $r $v 1 3 $N" "w2_noise.py $r $v 2 3 $N"; done; done
$P w2_lib.py run 3 "w2_sky.py C field 0 $H" "w2_sky.py C field $H $A" "w2_sky.py C field 0 $H gauss" "w2_sky.py C field 0 $B nom" "w2_sky.py C field 0 $B b10" "w2_sky.py slow30 field 0 $B" "w2_sky.py LO field 0 $B" "w2_sky.py HI field 0 $B" "w2_sky.py C pairs 0 $A" "w2_sky.py C pairs $A $((2*A))" "w2_sky.py slow30 pairs 0 $A" "w2_sky.py LO pairs 0 $A" "w2_sky.py HI pairs 0 $A"
$P w2_link.py
