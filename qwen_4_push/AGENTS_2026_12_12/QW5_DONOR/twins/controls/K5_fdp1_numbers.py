#!/usr/bin/env python3
"""CONTROL K5 (must PASS): FDP1's z = 0.3 numbers and the Supply.lean arithmetic.

Reproduces E, D = E/A, the peak local depletion 66.9% and the summed-volume coverage 93.1%
at z = 0.3 from the committed fdp1.json and the record's own Supply.lean clauses, and prints
the z = 0 infeasibility (D = 1.40 / 1.73 > 1).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

mf = K.mass_fractions()
ok = True
F = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
A = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['A'])
for f, refE, refD in (('canonical', 0.23395952495528496, 0.5338909833210765),
                      ('alt', 0.3133378835299614, 0.715030819033885)):
    r = K.FDP1['budget']['z|' + f]['rows']['0.3']
    E, D = float(r['E']), float(r['D'])
    dE, dD = abs(E / refE - 1.0), abs(D / refD - 1.0)
    ok &= dE <= 1e-12 and dD <= 1e-12 and abs(D - E / A) <= 1e-12
    print('CONTROL K5 %-9s E %.16f (dev %.1e), D %.16f (dev %.1e), D - E/A %.1e'
          % (f, E, dE, D, dD, abs(D - E / A)))
sc = K.supply_clauses(mf['F_cut10'], mf['S'], 1.0)
peak = sc['local_shell']['fraction']
cov = (mf['F_cut10'] + K.SHELL_VOL * mf['S']) / K.DTA
ok &= abs(peak / 0.669 - 1.0) <= 2e-3 and abs(cov / 0.931 - 1.0) <= 2e-3
print('CONTROL K5 peak local depletion %.9f (record 66.9%%), summed-volume coverage %.9f (record 93.1%%)' % (peak, cov))
for f in K.FOOTS:
    D0 = float(K.FDP1['budget']['z|' + f]['rows']['0']['D'])
    ok &= D0 > 1.0
    print('CONTROL K5 %-9s z = 0: D = %.9f > 1 -> INFEASIBLE (record 1.40 / 1.73)' % (f, D0))
print('CONTROL K5: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
