#!/bin/bash
# all parts of the attack on the settling rule, set A only
cd "$(dirname "$0")"
nice -n 5 python3 -B s39_attack.py keys > s39_attack_keys.out 2>&1
nice -n 5 python3 -B s39_attack.py robust > s39_attack_robust.out 2>&1
for b in 0 6 12 18; do for k in 0 1 2 3 4 5; do nice -n 5 python3 -B s39_attack.py mock $((b+k)) 2>> parts/attack_err.txt & done; wait; done
python3 -B s39_attack.py mockwords > s39_attack_mock.out 2>&1
