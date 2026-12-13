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

# C6 = A6: sha256, N = 70, the frozen medians.
import hashlib
sha = hashlib.sha256((K.REPO / K.Q5.SLACS_REL).read_bytes()).hexdigest()
fc = float(np.median([1 - d['Fc'] for d in S])); fs = float(np.median([1 - d['Fs'] for d in S]))
ok = (sha == 'd78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d' and len(S) == 70
      and abs(fc - 0.605) <= 1e-3 and abs(fs - 0.310) <= 1e-3)
print('C6  sha %s N %d f_DM,obs %.5f / %.5f' % (sha[:16] + '...', len(S), fc, fs))
sys.exit(0 if ok else 1)

print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
