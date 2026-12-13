#!/usr/bin/env python3
"""CONTROL C3 (must PASS): the carrier-first inversion is a literal identity on both |B| branches.

re-checks, with sympy, u^2 p/(1-|p|) - B = 0 for p = B/(u^2 +- B), and the origin relation
q2 = beta/(1+|beta|) with beta = -4 c4/eta^2 on each branch.  Exit 0 when all are literal zeros.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys

import sympy as sp

u, eta2, B = sp.symbols('u eta^2 B', positive=True)
ok = True
for sgn in (+1, -1):
    pp = B / (u**2 + sgn * B)
    z = sp.simplify(u**2 * pp / (1 - sgn * pp) - B)
    print('C3 branch |B| = %+d B : u^2 p/(1-|p|) - B = %s' % (sgn, z))
    ok &= (z == 0)
beta, q2 = sp.symbols('beta q2', real=True)
for bs in (+1, -1):
    sol = sp.solve(sp.Eq(q2, beta / (1 + bs * beta)), beta)[0]
    exp = sp.simplify(q2 / (1 - bs * q2))
    print('C3 branch |beta| = %+d beta : beta = %s (expected %s ; residual %s)'
          % (bs, sp.simplify(sol), exp, sp.simplify(sol - exp)))
    ok &= (sp.simplify(sol - exp) == 0)
print('C3 inversion control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
