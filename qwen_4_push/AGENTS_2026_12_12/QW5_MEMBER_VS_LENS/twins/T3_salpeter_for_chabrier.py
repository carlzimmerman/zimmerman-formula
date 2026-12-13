#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): Salpeter stellar masses substituted into the Chabrier comparison.

The prediction and the data must use the SAME IMF (FROZEN_CRITERIA section 3, the IMF-diagonal gate).  The
twin compares the member's Chabrier-mass f_DM against the Chabrier data while substituting Salpeter's M_b for
the lens side (and symmetrically).  The frozen gate |f_pred(same IMF) - f_pred(mixed IMF)| <= 1e-9 must FIRE.
Exit 1 = caught (required).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

S, _ = K.slacs_lenses()
m = K.member_stored('c', 'canonical')
f = 'canonical'


def fmed(lm_key):
    us = np.array([d['RE'] * K.KPC / K.r_M(10 ** d[lm_key], f) for d in S])
    us_t = np.geomspace(float(us.min()) * 0.9, float(us.max()) * 1.1, 40)
    ms_t = np.array([K.m2d_dim(m, u, ngl=64) for u in us_t])
    v = np.exp(np.interp(np.log(us), np.log(us_t), np.log(ms_t)))
    return float(np.median(v / (1 + v)))


f_c = fmed('lMc')
f_s = fmed('lMs')
gate = 1e-9
diff = abs(f_c - f_s)
print('T3 Salpeter_for_Chabrier : member f_DM(<R_E) with the Chabrier stellar mass = %.6f ; '
      'with the Salpeter stellar mass = %.6f' % (f_c, f_s))
print('T3 measured |f_pred(Chabrier M_b) - f_pred(Salpeter M_b)| = %.6f (%.2f f_DM points)'
      % (diff, 100 * diff))
print('T3 frozen gate (IMF-diagonal) <= %.0e -> %s' % (gate, 'FAIL (CAUGHT)' if diff > gate else 'PASS (NOT CAUGHT)'))
print('T3 the two data facts are different too: Chabrier 0.605 vs Salpeter 0.310 (mixing them changes the gap')
print('   by %.4f points).' % (100 * abs((0.605 - f_s) - (0.605 - f_c))))
if diff > gate:
    print('T3 mixed-IMF twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
print('T3 NOT CAUGHT: the frozen criteria are wrong -> DEPARTURES.md')
sys.exit(0)
