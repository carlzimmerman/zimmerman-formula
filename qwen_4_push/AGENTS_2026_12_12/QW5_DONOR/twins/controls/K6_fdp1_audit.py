#!/usr/bin/env python3
"""CONTROL K6 (must PASS): FDP1's own audit numbers — the f range and the charge-poor
massive regions.

Reproduces f in 0.42-2.31 (canonical) / 0.47-2.54 (alt), the f = 1 crossings
2.53e12 / 4.46e12 M_sun and the negative contribution of the charge-poor regions
(-0.0299 / -0.0174 of E). This is the record's own measurement that the top-mass population
is a charge SINK, not a donor.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
import math
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

ok = True
for f in K.FOOTS:
    a = K.FDP1['budget']['K0|' + f]['audit']
    fr = [float(a['f_range'][0]), float(a['f_range'][1])]
    x = float(a['Mb_where_f_is_1'])
    neg = float(a['E_from_f_lt_1'])
    ref = (0.42, 2.31, 2.53e12, -0.0299) if f == 'canonical' else (0.47, 2.54, 4.46e12, -0.0174)
    hits = (abs(fr[0] - ref[0]) <= 5e-3 and abs(fr[1] - ref[1]) <= 5e-3
            and abs(x / ref[2] - 1.0) <= 2e-3 and abs(neg / ref[3] - 1.0) <= 5e-3)
    ok &= hits
    print('CONTROL K6 %-9s f %.6f-%.6f (record %.2f-%.2f); f=1 at %.6e M_sun (record %.2e); '
          'charge-poor contribution %+.6f (record %+.4f)'
          % (f, fr[0], fr[1], ref[0], ref[1], x, ref[2], neg, ref[3]))
print('CONTROL K6: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
