#!/bin/bash
# fresh re-run of the five lanes of 2026-11-28 in a mirror copy; one process at a time
S="$1"; M="$S/rr/closure_2026_11_28"; export OMP_NUM_THREADS=1
run() { ( cd "$M/$1" && shift && nice -n 19 "$@" ) ; }
L=FLH1_field_law_cold_part_not_gathering
run $L python3 flh1_derive.py >/dev/null 2>&1; run $L python3 flh1_derive.py --mutate >/dev/null 2>&1
run $L python3 flh1_numbers.py >/dev/null 2>&1; run $L python3 flh1_numbers.py --mutate >/dev/null 2>&1
run $L python3 flh1_posthoc_A1.py >/dev/null 2>&1
L=OUT1_outlet_in_the_action
( cd "$M/$L" && nice -n 19 python3 -I -B out1_derive.py out1_derive.json > out1_derive.out 2>/dev/null
  nice -n 19 python3 -I -B out1_derive.py out1_derive_MT2.json --mutate MT2 > out1_derive_MT2.out 2>/dev/null
  nice -n 19 python3 -I -B out1_numbers.py out1_numbers.json > out1_numbers.out 2>/dev/null
  nice -n 19 python3 -I -B out1_numbers.py out1_numbers_MT1.json --mutate MT1 > out1_numbers_MT1.out 2>/dev/null
  nice -n 19 python3 -I -B out1_numbers.py out1_numbers_MT3.json --mutate MT3 > out1_numbers_MT3.out 2>/dev/null )
L=CKC1_count_key_carrier
run $L python3 -I -B ckc1.py >/dev/null 2>&1; run $L python3 -I -B ckc1.py --mutate >/dev/null 2>&1
run $L python3 -I -B ckc1_posthoc_A1.py >/dev/null 2>&1; run $L python3 -I -B ckc1_posthoc_A2.py >/dev/null 2>&1
L=TCM1_tensor_cone_matched
( cd "$M/$L" && nice -n 19 python3 -I -B tcm1_derive.py tcm1_derive.json > tcm1_derive.out 2>/dev/null
  nice -n 19 python3 -I -B tcm1_derive.py tcm1_derive_MUTATE.json MUTATE > tcm1_derive_MUTATE.out 2>/dev/null
  nice -n 19 python3 -I -B tcm1_numbers.py tcm1_numbers.json > tcm1_numbers.out 2>/dev/null
  nice -n 19 python3 -I -B tcm1_numbers.py tcm1_numbers_MUTATE.json MUTATE > tcm1_numbers_MUTATE.out 2>/dev/null
  nice -n 19 python3 -I -B tcm1_posthoc_A1.py tcm1_posthoc_A1.json > tcm1_posthoc_A1.out 2>/dev/null )
L=AEK1_aether_kinetic_law_frame
run $L python3 aek1_derive.py >/dev/null 2>&1; run $L python3 aek1_derive.py --mutate >/dev/null 2>&1
run $L python3 aek1_front.py >/dev/null 2>&1; run $L python3 aek1_front.py --mutate >/dev/null 2>&1
run $L python3 aek1_numbers.py >/dev/null 2>&1; run $L python3 aek1_numbers.py --mutate >/dev/null 2>&1
echo RERUN DONE
