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

# T4  T = mu_b + C instead of mu_b + Q: the identity gate must fire.
rM = math.sqrt(K.G_SI * 10 ** LENS['lMc'] * K.MSUN / K.A0['canonical'])
Re_u = LENS['Re_V'] / (rM / K.KPC)
P, st, lg, zg = K.Q5.node('c', 'canonical', 11.35)
x_ta = float(P['xta']); U = 3.5 * x_ta
tg = np.linspace(math.log(1e-8), math.log(U), 2500)
Qp = K.PchipInterpolator(tg, np.array([float(K.law_charge(prof4, Re_u, np.array([math.exp(x)]))[0][0]) for x in tg]))
best = None
for c3 in np.exp(np.linspace(math.log(1e-4), math.log(3e2), 30)):
    r = K.solve_carrier(prof4, Re_u, x_ta, K.MU_BENCH * rM, U, c3, Qp=Qp)
    if 'C' in r and (best is None or r['C'][-1] < best['C'][-1]):
        best = r
Cbar = float(np.interp(math.log(x_ta), np.log(best['u']), best['C']))
Qbar = float(K.law_charge(prof4, Re_u, np.array([x_ta]))[0][0])
mu = float(prof4.mu(np.array([x_ta]), Re_u)[0])
print('T4  at u = x_ta: mu_b = %.6f, Q = %.6f, C = %.6f ; |(mu_b+C) - (mu_b+Q)| = %.6f > 1e-9'
      % (mu, Qbar, Cbar, abs(Cbar - Qbar)))
verdict(abs(Cbar - Qbar) <= 1e-9, 'T4 gate |T - (mu_b + Q)| <= 1e-9:')

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
