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

# C7 = A5: the lane's sigma/m2d against QW5_MEMBER_VS_LENS's committed projection.
worst = 0.0
for foot in K.FOOTINGS:
    ms = K.Q5.member_stored('c', foot)
    rM = math.sqrt(K.G_SI * 10 ** K.Q5.LOG10_MB * K.MSUN / K.A0[foot])
    for kpc in (30.0, 100.0, 300.0):
        u = kpc * K.KPC / rM
        a = K.sigma_dim(ms['Qu'], u, ms['umax'], knots=ms['knots'])
        b = K.Q5.sigma_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        worst = max(worst, abs(a / b - 1.0) if b else abs(a))
        a = K.m2d_dim(ms['Qu'], u, ms['umax'], float(ms['Q'](np.array([u]))[0]), knots=ms['knots'])
        b = K.Q5.m2d_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        worst = max(worst, abs(a / b - 1.0))
print('C7  worst |mine/ref - 1| = %.3e (threshold 1e-9)' % worst)
sys.exit(0 if worst <= 1e-9 else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
