#!/bin/bash
# waits for addendum 1's output, then runs addendum 2's sabotage check and full search (one core)
cd "$(dirname "$0")"
until [ -f rsv1_addendum1.out ]; do sleep 20; done
RSV1B_SAB=SB1 python3 -I -B rsv1_addendum2.py check > /dev/null 2>&1
python3 -I -B rsv1_addendum2.py > rsv1_addendum2_run.log 2>&1
