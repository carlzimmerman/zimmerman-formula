#!/bin/bash
# known answers for part 1 (G5): made-up sets, 3 at a time, then the table (and g5.json).   ./w2_tests.sh first last "smooth rough rougher"
for k in $(seq $1 $2); do for n in $3; do echo "fake_$n$k $n $k"; done; done | xargs -P 3 -L 1 ./w2_fake.sh > ../../../_external_data/wbm16_second/fakes.log 2>&1
W2_MODE=dry python3 -B w2_test.py part1 > w2_test_part1.out 2>&1
