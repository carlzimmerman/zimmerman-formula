#!/bin/bash
# STC1 runs, two chains of one core each. Information only.
cd "$(dirname "$0")"
chain1() {
  STC1_FEET=canonical python3 -I -B stc1.py main > log_main_canonical.txt 2>&1
  STC1_FEET=alt python3 -I -B stc1.py main > log_main_alt.txt 2>&1
  STC1_FEET=canonical,alt python3 -I -B stc1.py c5 > log_c5.txt 2>&1
  STC1_FEET=canonical python3 -I -B stc1_p1.py > log_p1_canonical.txt 2>&1
  STC1_FEET=alt python3 -I -B stc1_p1.py > log_p1_alt.txt 2>&1
}
chain2() {
  python3 -I -B stc1.py checks > log_checks_none.txt 2>&1
  STC1_SAB=SB4 python3 -I -B stc1.py checks > log_checks_SB4.txt 2>&1
  STC1_SAB=SB5 python3 -I -B stc1.py checks > log_checks_SB5.txt 2>&1
  for s in SB1 SB2 SB3 SB5; do
    for f in canonical alt; do STC1_SAB=$s STC1_FEET=$f python3 -I -B stc1.py main > log_main_${f}_$s.txt 2>&1; done
  done
}
chain1 & chain2 & wait
echo done
