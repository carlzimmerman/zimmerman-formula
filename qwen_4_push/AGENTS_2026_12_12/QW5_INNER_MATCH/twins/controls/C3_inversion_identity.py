#!/usr/bin/env python3
"""CONTROL C3 (must PASS): the carrier-first inversion identity (the twin T3's mutation undone).

The identity u^2 p/(1-|p|) = B holds for p = B/(u^2+|B|) on both |B| branches, and the origin balance for
q2 != 1 has a root.  Exit 0 on PASS; exit 1 otherwise.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys

import sympy as sp

u, B = sp.symbols('u B', positive=True)
ok = True
for sgn in (+1, -1):
    pp = B / (u**2 + sgn * B)
    ident = sp.simplify(u**2 * pp / (1 - sgn * pp) - B)
    print('C3 inversion branch |B| = %+d B : u^2 p/(1-|p|) - B = %s' % (sgn, ident))
    ok &= (ident == 0)
# the q2 != 1 origin balance c4 = -eta^2 q2/(4(1-|q2|)) is finite for |q2| != 1
eta, q2, c4 = sp.symbols('eta q2 c4', positive=True)
sol = sp.solve(sp.Eq(4*c4, -eta**2*q2/(1 - q2)), c4)[0]
print('C3 origin balance root : c4 =', sol)
ok &= bool(sp.simplify(sol + eta**2*q2/(4*(1 - q2))) == 0)
print('C3 control: %s' % ('PASS' if ok else 'FAILED'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
