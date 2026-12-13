#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the local 3-D dark fraction substituted for the projected one.

The record's f_DM(<R_E) is the PROJECTED (cylinder) dark fraction, f = 1 - 1/B with B = M_lens,2D/M_b,2D
(SLX1's estimator; SRH1R's projection verified in A3).  The twin uses the local 3-D reading Q/(1+Q) instead.
The frozen gate: f_DM must equal m2d/(1+m2d) to 1e-12; the twin's value differs by the projection factor and
the gate must FIRE.  Exit 1 = caught (required).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

m = K.member_stored('c', 'canonical')
u = 0.218   # the median SLACS u_E = R_E/r_M (2.3e11 Msun lens, 4.07 kpc)
m2d = K.m2d_dim(m, u)
f_2d = m2d / (1.0 + m2d)
Q3 = float(m['Q'](np.array([u]))[0])
f_3d = Q3 / (1.0 + Q3)
gate = 1e-12
diff = abs(f_3d - f_2d)
print('T4 local_3D_instead_of_projected : u = %.4f (%.3f kpc, the SLACS-like u_E) ; Q(<u) = %.6f ; m2d(<u) = %.6f'
      % (u, u * m['rM'] / K.KPC, Q3, m2d))
print('T4 measured: f_2D = m2d/(1+m2d) = %.9f ; f_3D = Q/(1+Q) = %.9f ; |f_3D - f_2D| = %.6e'
      % (f_2d, f_3d, diff))
print('T4 projection factor f_2D/f_3D = %.4f (the column collects dark mass from outside u)'
      % (f_2d / f_3d))
print('T4 frozen gate |f_used - m2d/(1+m2d)| <= %.0e -> %s' % (gate, 'FAIL (CAUGHT)' if diff > gate else 'PASS (NOT CAUGHT)'))
if diff > gate:
    print('T4 local-3D twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
print('T4 NOT CAUGHT: the frozen criteria are wrong -> DEPARTURES.md')
sys.exit(0)
