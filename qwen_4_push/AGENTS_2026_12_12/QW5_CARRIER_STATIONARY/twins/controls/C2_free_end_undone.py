#!/usr/bin/env python3
"""CONTROL C2 - T2's mutation undone: a Dirichlet probe with phi(U) = 0 instead of the free-end probe.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import (build_member, elements, member_fields, test_functions,   # noqa: E402
                          support_endpoints, weak_form)

m, info = build_member('c', 'canonical')
TF = test_functions(m)
brk = elements(m, support_endpoints(m, TF))
wf = weak_form(m, TF, 10, brk)
w = wf['poly_1_1']                                    # phi(0) = phi(U) = 0
passed = bool(w['ratio'] <= 1e-5)
print('CONTROL C2  same quadrature, Dirichlet probe poly_1_1: |dF|/A = %.3e vs gate 1e-05  => %s'
      % (w['ratio'], 'PASSES AS REQUIRED' if passed else 'FAILS'))
print('   (T2 used a probe with phi(U) = 1 on the same instrument; here phi(U) = %.1e)' % w['phiU'])
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if passed else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
