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

# C2 = A2: mu_b == 1 -> Q == Mph, and the point-baryon estimator reproduces QW5's record column.
pt = Point()
worst = 0.0
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        umax = math.sqrt(X[foot] * (X[foot] + 1.0))
        Qf = lambda u: K.Mph(u, X[foot])
        Quf = lambda u: np.where(np.asarray(u) <= umax, np.asarray(u) / np.sqrt(0.25 + np.asarray(u) ** 2), 0.0)
        f = float(np.median([K.fdm_from_charge(d, foot, imf, pt, Qf, Quf, umax)['f_DM'] for d in S]))
        worst = max(worst, abs(f - K.QW5_RECORD[(foot, imf)]))
print('C2  worst |f_here - f_QW5 record column| over the four cells = %.3e (threshold 2e-6)' % worst)
sys.exit(0 if worst <= 2e-6 else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
