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

# C8 = A8: mu_b == 1 is identically the record law, and the finite-size correction at 3 R_e.
dex = K.make_profile('n1')
worst = 0.0
for foot in K.FOOTINGS:
    rM = math.sqrt(K.G_SI * 1.0e10 * K.MSUN / K.A0[foot]) / K.KPC
    Re_u = 3.0 / rM * 1.678
    u = 3.0 * 1.678 * 3.0 / rM
    mu = float(dex.mu(np.array([u]), Re_u)[0])
    worst = max(worst, abs(float(K.T_of(np.array([u]), np.array([mu]))[0]) / (0.5 + math.sqrt(0.25 + u * u)) - 1.0))
print('C8  |g_ext/g_point - 1| at 3 R_e = %.4f (bound 0.05)' % worst)
sys.exit(0 if worst <= 0.05 else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
