#!/usr/bin/env python3
"""TWIN T3 - a carrier perturbed by eps*k (k vanishing at both ends, eps = 0.2).

Attacks S8.  The stationarity instrument must reject a nearby non-solution: the first variation at
C + eps*k is eps * Q[k] (the second variation), far above the gate.  Must FAIL on content.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import build_member, elements, gauss_arrays, member_fields    # noqa: E402

m, info = build_member('c', 'canonical')
brk = elements(m)
X, W = gauss_arrays(brk, 10)
C, Cu, Q, pp, Wp, Wpp = member_fields(m, X)
s = X / m.U
kv = s ** 3 * (1 - s) ** 2
dkv = (3 * s ** 2 * (1 - s) ** 2 - 2 * s ** 3 * (1 - s)) / m.U
eps = 0.2
base = (Cu + eps * dkv) / (m.eta ** 2 * X ** 2)
p2 = (Q - (C + eps * kv)) / X ** 2
Wp2 = p2 / (1 - np.abs(p2))
dF = float(np.sum(W * (base * dkv - Wp2 * kv)))
A = float(np.sum(W * (np.abs(base * dkv) + np.abs(Wp2 * kv))))
ratio = abs(dF) / A
gate = 1e-5
fired = bool(ratio > gate)
print('TWIN T3  perturbed carrier (eps = %.2f): |dF|/A = %.3e vs the frozen Dirichlet gate %.0e'
      % (eps, ratio, gate))
print('   (the analytic first variation at the perturbed carrier is eps*Q[k] = %.3e)'
      % (eps * float(np.sum(W * (dkv ** 2 / (m.eta ** 2 * X ** 2) + Wpp * kv ** 2 / X ** 2)))))
print('   => %s' % ('FIRES: the instrument detects a non-stationary carrier' if fired
                     else 'DOES NOT FIRE - criteria wrong, DEPARTURES'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if fired else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
