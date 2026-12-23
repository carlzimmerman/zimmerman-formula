#!/bin/bash
# real runs of the repaired sample. part 1: KND1 and LVM1 (KND1's checks had been read and passed); part 2: RBS1 (after its own checks)
B=../../../_external_data/mss2_blind
if [ $1 = 1 ]; then ./run.sh main kh kn lh lc
 if grep -q FAIL $B/lvm1_main/log.txt; then echo "LVM1 CHECK FAILED, not unsealed"; else ./run.sh main lu; fi
 ./run.sh main kw; echo QMAIN1 DONE
else ./run.sh main rr rb ra; echo QMAIN2 DONE; fi
