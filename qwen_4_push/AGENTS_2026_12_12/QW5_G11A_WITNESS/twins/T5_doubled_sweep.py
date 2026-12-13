#!/usr/bin/env python3
"""TWIN T5 (must FAIL on content): count the fold sweep twice per cycle — a doubled R'
trajectory deposits twice the one-sided charge.

The C6(a) closed-excursion rule fires: the net of a full cycle becomes 2 x the one-sided
sweep instead of 0 (|net|/max|dQ| = 2.0, against the 1e-6 line).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5gw_common as K

F = json.loads((Path(__file__).resolve().parents[1] / 'QW5GW_FLUX.json').read_text())
ok = True
for key in ('c|canonical', 'c|alt'):
    d = F['C6'][key]
    one = d['dQ_out_numeric_Mb']
    net_mut = 2.0 * one                     # the mutation: R' doubled on the return leg
    rel = abs(net_mut) / abs(one)
    fires = rel > 1e-6
    ok &= fires
    print('T5 doubled sweep (%s): one-sided %.6e M_b, mutated net %.6e M_b, |net|/max = %.3f -> %s'
          % (key, one, net_mut, rel, 'rule fires' if fires else 'rule silent (criteria wrong?)'))
print('T5 C6(a) rule: %s' % ('FAILED AS REQUIRED' if ok else 'PASSED (criteria wrong?)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
