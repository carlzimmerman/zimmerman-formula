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

# T2  z_form = 0 (gamma = 0) claimed as the AC arm: the contraction gate must fire.
r0 = K.ac_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], 0.0)
r4 = K.ac_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], 4.0)
print('T2  z_form = 0: M_dark(<R_E)/M_dark,S = %.6f  ; the z_form = 4 arm gives %.6f'
      % (r0['ratio_to_spherical'], r4['ratio_to_spherical']))
verdict(r0['ratio_to_spherical'] >= 1.10, 'T2 gate M_dark,AC/M_dark,S >= 1.10:')

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
