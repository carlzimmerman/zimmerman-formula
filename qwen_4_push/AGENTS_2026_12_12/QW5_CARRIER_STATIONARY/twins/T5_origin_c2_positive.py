#!/usr/bin/env python3
"""TWIN T5 - an inner carrier with c2 = +0.05 instead of c2 = 0 (a non-regular origin).

Attacks S5.  With c2 != 0 the origin flux C_u/(eta^2 u^2) diverges like 2 c2/(eta^2 u), so the origin
boundary slot is infinite and the functional's gradient energy diverges: the variational problem is
ill-posed.  Must FAIL on content.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import build_member                 # noqa: E402

m, info = build_member('c', 'canonical')
c2 = 0.05
B0_ref = 3.0 * m.coef[3] / m.eta ** 2                 # the member's finite origin coefficient


def flux(u):
    """C_u/(eta^2 u^2) of the mutated carrier C + c2 u^2."""
    Cu = m.Cu(np.array([u]))[0] + 2.0 * c2 * u
    return Cu / (m.eta ** 2 * u ** 2)


ratios = [1e-6, 1e-7, 1e-8]
vals = [abs(flux(r * m.um)) for r in ratios]
grow = vals[2] / vals[1]
fired = bool(vals[2] > 1e3 * abs(B0_ref) and grow > 5.0)
print('TWIN T5  c2 = +0.05 (non-regular origin): |C_u/(eta^2 u^2)| at u/u_m = 1e-6, 1e-7, 1e-8 :'
      ' %.3e %.3e %.3e (member at u -> 0: %.3e, finite)' % (vals[0], vals[1], vals[2], abs(B0_ref)))
print('   the ratio between the last two is %.1f (a 1/u divergence); the origin boundary slot is infinite'
      % grow)
print('   => %s' % ('FIRES: c2 != 0 makes the origin slot infinite, the functional ill-posed' if fired
                     else 'DOES NOT FIRE - criteria wrong, DEPARTURES'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if fired else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
