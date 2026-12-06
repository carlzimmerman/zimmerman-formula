"""HOLD1 H5 (own): the largest held system, a law-regime system held at speed c (FROZEN_CRITERIA.md section 3, H5).

Deep law: v^4 = G M a0, v^2 = g r. Natural set: (a) v = c with g = a0 at R_Lambda; (b) c^4/(G a0) = de Sitter horizon
mass c^3/(2 G H_Lambda); (c) c^4/(G a0) = vacuum mass (4 pi/3) rho_DE R_Lambda^3; (d) r_M of that mass = R_Lambda.
--mutate plants the horizon mass with R = G M / c^2 (the 2 dropped): the horizon-mass known answer must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp
from hold1_common import Checker, decoys_hit, reaches

ck = Checker("verify_h5_largest_held")
G, rho, c, a0, M = sp.symbols("G rho c a0 M", positive=True)
H = sp.sqrt(sp.Rational(8, 3) * sp.pi * G * rho)  # de Sitter rate of the vacuum
RL = c / H
Mhor = c ** 3 / ((1 if ck.mutate else 2) * G * H)  # R_Lambda = 2 G M / c^2
Mvac = sp.Rational(4, 3) * sp.pi * rho * RL ** 3
ck.check("KA de Sitter horizon mass c^3/(2 G H) equals the vacuum sphere mass (4 pi/3) rho R_Lambda^3",
         sp.simplify(Mhor - Mvac) == 0)
Mflat = c ** 4 / (G * a0)  # deep-law mass whose flat speed is c
ck.check("KA flat speed of M = c^4/(G a0) is c", sp.simplify((G * Mflat * a0) ** sp.Rational(1, 4) - c) == 0)
kap = lambda a: sp.simplify(a / (c * sp.sqrt(G * rho)))
cases = {
    "(a) v = c, g = a0 at R_Lambda": sp.solve(sp.Eq(c ** 2 / RL, a0), a0)[0],
    "(b) c^4/(G a0) = horizon mass": sp.solve(sp.Eq(Mflat, Mhor), a0)[0],
    "(c) c^4/(G a0) = vacuum sphere mass": sp.solve(sp.Eq(Mflat, Mvac), a0)[0],
    "(d) r_M(c^4/(G a0)) = R_Lambda": sp.solve(sp.Eq(sp.sqrt(G * Mflat / a0), RL), a0)[0],
}
vals = {}
for k, a in cases.items():
    kv = kap(a)
    vals[k] = float(kv)
    ck.say(f"  {k}: a0 = {sp.simplify(a / (c * H))} c H_Lambda, kappa = {kv} = {float(kv):.4f}; decoys {decoys_hit(float(kv))}")
ck.check("(a) and (d) give a0 = c H_Lambda (2.894); (b) and (c) give a0 = 2 c H_Lambda (5.789)",
         reaches(vals["(a) v = c, g = a0 at R_Lambda"], 2.894, 1e-3) and reaches(vals["(d) r_M(c^4/(G a0)) = R_Lambda"], 2.894, 1e-3)
         and reaches(vals["(b) c^4/(G a0) = horizon mass"], 5.789, 1e-3) and reaches(vals["(c) c^4/(G a0) = vacuum sphere mass"], 5.789, 1e-3))
ck.check("MENU: every natural member is a named decoy; none is 1/2",
         all(decoys_hit(v) for v in vals.values()) and not any(reaches(v, 0.5) for v in vals.values()))
Z = sp.symbols("Z", positive=True)
zneed = sp.solve(sp.Eq(kap(c ** 2 / (Z * RL)), sp.Rational(1, 2)), Z)[0]
ck.check("1/2 needs the light-speed holding radius c^2/a0 = sqrt(32 pi/3) R_Lambda = 2 c/sqrt(G rho_DE)",
         sp.simplify(zneed - sp.sqrt(32 * sp.pi / 3)) == 0 and sp.simplify(zneed * RL - 2 * c / sp.sqrt(G * rho)) == 0,
         f"Z = {zneed} = {float(zneed):.4f}")
ck.finish()
