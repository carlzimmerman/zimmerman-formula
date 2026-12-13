#!/usr/bin/env python3
"""TWIN T2 - the member tested on a FREE (natural) outer end instead of the record's Dirichlet class.

Attacks S5/S8.  The member satisfies the Dirichlet class; on the free class its outer boundary slot is
F(U) k(U) != 0.  A stationarity claim that ignored the boundary condition would call this stationary.
Must FAIL on content.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import (build_member, elements, gauss_arrays, member_fields, test_functions,   # noqa: E402
                          support_endpoints, weak_form)

m, info = build_member('c', 'canonical')
TF = test_functions(m)
brk = elements(m, support_endpoints(m, TF))
wf = weak_form(m, TF, 10, brk)
w = wf['free_U_s']                                    # phi(U) = 1, phi(0) = 0
gate = 1e-5 * w['A']                                  # the frozen Dirichlet ratio threshold, same A
fired = bool(abs(w['dF']) > gate)
print('TWIN T2  free outer end: dF[phi] = %+.6e with phi(U) = 1 ; the Dirichlet gate is |dF| <= %.0e*A = %.3e'
      % (w['dF'], 1e-5, gate))
print('   boundary slot F(U) = %+.6e (measured independently: the free-end variation IS the slot)'
      % (float(m.Cu(np.array([m.U]))[0]) / (m.eta ** 2 * m.U ** 2)))
print('   => %s' % ('FIRES: the member is stationary on the Dirichlet class only, not on a free end'
                     if fired else 'DOES NOT FIRE - criteria wrong, DEPARTURES'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if fired else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
