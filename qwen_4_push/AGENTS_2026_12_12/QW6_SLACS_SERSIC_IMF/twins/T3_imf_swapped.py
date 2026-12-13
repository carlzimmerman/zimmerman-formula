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

# T3  the Salpeter target computed with the Chabrier M_b (IMF swapped): the IMF-diagonal gate must fire.
a = K.lens_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'])
b = K.lens_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], log10Mb_override=LENS['lMc'])
print('T3  f(Salpeter, same IMF) = %.6f ; f(Salpeter target, Chabrier M_b) = %.6f ; difference = %.2f points'
      % (a['f_DM'], b['f_DM'], 100 * abs(a['f_DM'] - b['f_DM'])))
verdict(abs(a['f_DM'] - b['f_DM']) <= 1e-9, 'T3 gate |f_same - f_mixed| <= 1e-9:')

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
