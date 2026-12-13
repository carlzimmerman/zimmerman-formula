#!/usr/bin/env python3
import math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(q / 'scripts' for q in Path(__file__).resolve().parents if (q / 'scripts').is_dir())))
import qw6ssi_common as K
S, SHA = K.Q5.slacs_lenses()
def med(k):
    return float(np.median([d[k] for d in S]))
LENS = dict(RE=med('RE'), Re_V=med('Re_V'), lMc=med('lMc'), lMs=med('lMs'), lME=med('lME'))
X = {foot: float(K.Q5.node('c', foot, 11.35)[0]['X']) for foot in K.FOOTINGS}
prof4 = K.make_profile('n4')

class Point:
    family = 'point'
    s_in = 3.0
    def mu(self, u, Re_u):
        return np.ones_like(np.asarray(u, float))
    def mu_u(self, u, Re_u):
        return np.zeros_like(np.asarray(u, float))

def verdict(gate_ok, msg):
    """A TWIN is CAUGHT (exit 1) when the gate FIRES, i.e. when gate_ok is False."""
    print(msg)
    print('GATE ' + ('PASSES -> twin NOT caught (STATEMENT FALSE)' if gate_ok else 'FIRES -> twin caught (exit 1)'))
    sys.exit(0 if gate_ok else 1)

# C4 = A4: n = 4, R_e = Re(V), no contraction -> SLX1's registered values within 1.5 points.
worst = 0.0
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        rows = [K.lens_fdm(d, foot, imf, prof4, X[foot]) for d in S]
        fmed = float(np.median([x['f_DM'] for x in rows]))
        worst = max(worst, abs(fmed - K.SLX1[(foot, imf)]))
        print('    SLX1 reproduction %-9s %-9s : here %.5f vs SLX1 %.5f' % (foot, imf, fmed, K.SLX1[(foot, imf)]))
print('C4  worst |f_here - f_SLX1| = %.5f (threshold 0.015)' % worst)
sys.exit(0 if worst <= 0.015 else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
