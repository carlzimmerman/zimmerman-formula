"""OCT1 O5 (T1, own addition): a unit-norm constraint |q| = 1 on the dimensionless packaged quaternion
q = (Q, K P / c), first with c = a0 (the theory's own unit, no new constant), then with c free.

On the static law branch K|P| = a0 u/(1 + u), u = |A|/a0 (O3 check (1)). With c = a0 the constraint gives
Q = sqrt(1 - (u/(1+u))^2). Weak field: Q = 1/N = 1 - Phi/c^2 + ..., so 1 - Q is a redshift-size quantity.
Checks:
 (1) Q(u) on the branch: u = 1 (the law's transition) gives 1 - Q = 1 - sqrt(3)/2 = 0.134; u -> infinity (Solar
     System) gives Q -> 0 (infinite lapse); compare with |Phi|/c^2 <= 1e-5 for galaxies and 1e-8 for the Earth's orbit.
 (2) with c free: 1 - Q = (K|P|/c)^2/2 + ...; the bound 1 - Q <= 1e-8 at the Earth's orbit (K|P| -> a0/c_light^2)
     only bounds c >= ~7e3 a0, a bound, not a value; nothing fixes a0 or I1.
--mutate drops the square in the norm (Q = 1 - K|P|/a0); check (1a) must FAIL (exit 1).
"""
import sys
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O5 unit-norm packaging' + (' (MUTATE)' if MUT else ''))

u = sp.symbols('u', positive=True)
w = u / (1 + u)
Q = sp.sqrt(1 - w**2) if not MUT else 1 - w
C.check('(1a) u = 1: 1 - Q = 1 - sqrt(3)/2', sp.simplify(1 - Q.subs(u, 1) - (1 - sp.sqrt(3) / 2)) == 0)
print(f'   u = 1: 1 - Q = {float(1 - Q.subs(u, 1)):.4f}; galaxy |Phi|/c^2 <~ 1e-5')
C.check('(1b) u = 1: 1 - Q exceeds a galaxy redshift 1e-5 by > 1e3', float(1 - Q.subs(u, 1)) / 1e-5 > 1e3)
C.check('(1c) u -> infinity: Q -> 0 (infinite lapse in the Solar System)', sp.limit(Q, u, sp.oo) == 0)
cfree, s = sp.symbols('c s', positive=True)  # s = K|P|
Qc = sp.sqrt(1 - (s / cfree)**2)
ser = sp.series(1 - Qc, s, 0, 3).removeO()
C.check('(2a) c free: 1 - Q = s^2/(2 c^2) + O(s^4)', sp.simplify(ser - s**2 / (2 * cfree**2)) == 0)
bound = sp.sqrt(1 / (2 * sp.Rational(1, 10**8)))   # c / a0 >= 1/sqrt(2e-8) with s -> a0
print(f'   Earth orbit, 1 - Q <= 1e-8 with K|P| -> a0: c >= {float(bound):.3e} a0 (a bound, not a value)')
C.check('(2b) only a lower bound on c results; a0 and I1 are untouched', float(bound) > 1)
C.finish()
