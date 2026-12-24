"""FLUID-042: the horizon fluid (Damour) and what a calm fluid beside it can do. Units c = G = 1 unless written."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from math import pi, sqrt

print("A. the horizon's own equation. Energy: d(Sig)/dt + th Sig = -p th + z th^2, Sig = -th/8pi, p = k/8pi")
th, thd, k, z = sp.symbols('theta thetadot k zeta', real=True)
sol = sp.solve(sp.Eq(-thd/(8*sp.pi) - th**2/(8*sp.pi), -k*th/(8*sp.pi) + z*th**2), thd)[0]
print("   d theta/dt =", sp.expand(sol))
print("   with zeta = -1/16pi:", sp.expand(sol.subs(z, -1/(16*sp.pi))), " (Raychaudhuri's equation, as it must be)")
print("   growth rate of a small theta:", sp.diff(sol, th).subs(th, 0), " : zeta is not in it")
print("   the same by following a small start (k = 1), growth rate read off:")
for zz, n in [(-1/(16*pi), "horizon alone"), (0., "sum of frictions zero"), (3/(16*pi), "sum clearly positive")]:
    f = lambda t, y: y - y*y - 8*pi*zz*y*y
    s = solve_ivp(f, (0, 5), [1e-7], rtol=1e-11, atol=1e-20).y[0, -1]
    print(f"     {n:24s} {np.log(s/1e-7)/5:.6f}")

print("\nB. small answer of the push: W = (a0^2/4piG)(ln(1+E) - E/(1+E)), D = E/(1+E) = 4piG P/a0")
P, a0, G = sp.symbols('P a0 G', positive=True)
D = 4*sp.pi*G*P/a0
W = a0**2/(4*sp.pi*G)*(-sp.log(1 - D) - D)
print("   W =", sp.series(W, P, 0, 4).removeO(), "+ ...")
for a in (1., 10., 1000.):
    p = 1e-5; Dn = 4*pi*p/a
    print(f"   numbers: a0 = {a:6.0f}, P = 1e-5: W/P^2 = {a*a/(4*pi)*(-np.log1p(-Dn) - Dn)/p**2:.4f}  (2 pi = {2*pi:.4f})")
print("   a0 is absent at first order, and an even stretch makes no flux at all (P = 0).")

print("\nC. if a friction b a0 c/(4 pi G) per volume is put in by hand, over a depth L, against c^3/(16 pi G)")
print("   b a0 L = c^2/4, so with L = l c/H_L: a0/(c H_L) = 1/(4 b l)")
for n, b in [("a0 c/G, the row's words", 4*pi), ("a0 c/(4 pi G)", 1), ("a0 c/(8 pi G)", .5), ("a0 c/(16 pi G)", .25)]:
    for ln, l in [("c/H", 1), ("mean depth c/3H", 1/3)]:
        q = 1/(4*b*l)
        print(f"   friction {n:26s} L = {ln:16s} a0/(cH) = {q:6.3f}  kappa = {q*sqrt(8*pi/3):5.2f} / {q*sqrt(8*pi/3*.685):5.2f}")
print("   L = c^2/a0: a0 drops out, nothing is fixed.")
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
