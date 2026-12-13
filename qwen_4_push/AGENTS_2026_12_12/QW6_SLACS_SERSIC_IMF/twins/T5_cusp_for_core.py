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

# T5  the point-baryon cusp (q2 = 1, Mph) claimed as c4 = 0: the origin-lemma gate must fire.
rM = math.sqrt(K.G_SI * 10 ** LENS['lMc'] * K.MSUN / K.A0['canonical'])
Re_u = LENS['Re_V'] / (rM / K.KPC)
uu = np.exp(np.linspace(math.log(1e-6), math.log(1e-2), 200))
q_point = np.array([float(K.Mph(u)) / u ** 2 for u in uu])
q_ext = np.array([float(K.law_charge(prof4, Re_u, np.array([u]))[0][0]) / u ** 2 for u in uu])
eta = K.MU_BENCH * rM
c4_point = -eta ** 2 * 1.0 / (4.0 * (1.0 - 1.0 + 1e-12))
print('T5  point-baryon cusp: q2 -> %.6f (the extended profile gives %.3e) ; c4 = -eta^2 q2/(4(1-q2)) -> %.3e'
      % (q_point[-1], q_ext[-1], c4_point))
verdict(abs(q_point[-1]) <= 1e-6 and abs(c4_point) <= 1e-9, 'T5 gate |q2| <= 1e-6 and c4 == 0:')

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
