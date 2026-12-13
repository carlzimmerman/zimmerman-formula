#!/usr/bin/env python3
"""CONTROL K4 (must PASS): the record's population accounting, run UNCHANGED.

Runs astra_63_push/population.py unchanged into _scratch/ (outside the repository; its only
write) and checks its own printed (F,S) table and this lane's derived fractions:
F(>=10) = 0.59972, S(four bins) = 0.24838, F(min-region) = 0.56178.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

mf = K.mass_fractions()
ok = True
tests = [('F(min-region)', mf['F_min_region'], 0.5618),
         ('F(cut 10)', mf['F_cut10'], 0.5997),
         ('S(four bins)', mf['S'], 0.24838)]
for name, val, ref in tests:
    dev = abs(val / ref - 1.0)
    ok &= dev <= 5e-5
    print('CONTROL K4 %-16s %.12f vs record %.6f (dev %.1e)' % (name, val, ref, dev))
# population.py's own printed cuts at z = 0.3 must contain (10.0, 0.5997) and (11.3, 0.3513)
line = [ln for ln in K.POP_STDOUT.splitlines() if ln.startswith('canonical 0.3')][0]
print('CONTROL K4 population.py stdout: %s' % line)
ok &= '(10.0, 0.5997)' in line and '(11.3, 0.3513)' in line
print('CONTROL K4: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
