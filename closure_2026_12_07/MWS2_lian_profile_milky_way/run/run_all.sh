#!/bin/bash
# MWS2: every step on every census, controls first. Logs in run/log_<step>_<tag>.txt
cd "$(dirname "$0")"
for t in N1 L1 L2 L1_MUTATE; do nice python3 -B mws2_run.py tab $t > log_tab_$t.txt 2>&1; done
for t in mcm N1 L1 L2 L1_MUTATE; do nice python3 -B mws2_run.py rows $t > log_rows_$t.txt 2>&1; echo "rows $t exit $?"; done
for t in mcm N1 L1 L2; do nice python3 -B mws2_run.py kzd1 $t > log_kzd1_$t.txt 2>&1; echo "kzd1 $t exit $?"; done
for t in L1 L2; do nice python3 -B mws2_run.py wide $t > log_wide_$t.txt 2>&1; echo "wide $t exit $?"; done
echo ALL DONE
