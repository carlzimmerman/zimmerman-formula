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

# C3 = A3: mu_b(inf) = 1, the forward projection reproduces the Sersic I(R), the Hernquist half-mass.
worst = 0.0
for nm in ('n1', 'n2p5', 'n4', 'n6'):
    pr = K.make_profile(nm)
    for R in (0.05, 0.2, 0.5, 1.0, 2.0):
        val = 2.0 * R * K.quad(lambda t: pr._rho(R * math.cosh(t)) * math.cosh(t), 0, 30, limit=2000,
                               epsabs=0.0, epsrel=1e-11)[0]
        worst = max(worst, abs(val / math.exp(-pr.b * (R ** (1.0 / pr.n) - 1.0)) - 1.0))
        worst = max(worst, abs(float(pr.mu(np.array([1e9]), 1.0)[0]) - 1.0))
print('C3  worst |I_proj/I - 1| and |mu(inf) - 1| = %.3e (threshold 1e-6)' % worst)
sys.exit(0 if worst <= 1e-6 else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
