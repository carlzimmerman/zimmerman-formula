#!/usr/bin/env python3
"""CONTROL C1 - the member itself, all twelve Dirichlet test functions, unchanged.  Must PASS.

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
worst = max(wf[nm]['ratio'] for nm, ((f, df), kind) in TF.items() if kind == 'dirichlet')
passed = bool(worst <= 1e-5)
print('CONTROL C1  member, 12 Dirichlet test functions: worst |dF|/A = %.3e vs gate 1e-05  => %s'
      % (worst, 'PASSES AS REQUIRED' if passed else 'FAILS'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if passed else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
