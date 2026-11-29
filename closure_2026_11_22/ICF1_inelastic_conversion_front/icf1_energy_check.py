#!/usr/bin/env python3
"""ICF1 independent check of the energy match (exact w, no harness): law layout of held charge S(r) = Q_law(r) for r <= R_e
(Plummer b 0.3, units G = a0 = M_b = 1); cost of converting delta q at r = E_W(with) - E_W(without) (held field shifted by delta q
beyond r, exterior tail S/r^2 integrated to 1e5); kinetic energy of the same delta q falling from rest at R_ta through the total
potential of baryons + held charge. Prints KE/cost and (KE - cost) in v_f^2 (= 1)."""
import numpy as np
from scipy.integrate import quad
B = 0.3
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def w(s): return -s - np.log1p(-s)
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def S_of(r, Re):
    rr = min(r, Re); y = Mb(rr) / rr**2; return slaw(y) * rr**2
def EW(Re, add_at=None, dq=0.0):
    f = lambda r: r * r * w(min((S_of(r, Re) + (dq if (add_at is not None and r > add_at) else 0.0)) / r**2, 0.999999))
    pts = [p for p in (add_at, Re) if p]; tot = 0.0; edges = [1e-3] + sorted(pts) + [1e5]
    for a, b in zip(edges[:-1], edges[1:]): tot += quad(f, a, b, limit=400)[0]
    return tot
def Phi(r, Re):    # total potential (baryons + held), zero at infinity
    M = lambda x: Mb(x) + S_of(x, Re)
    return -quad(lambda x: M(x) / x**2, r, 1e5, limit=400)[0]
print("R_e  R_ta  r/R_e   cost   KE   KE/cost  KE-cost")
for Re in (15.0, 30.0, 60.0):
    for Rta in (2 * Re, 4 * Re, 10 * Re):
        base = EW(Re)
        for f in (0.5, 0.9, 1.0):
            r = f * Re; dq = 1e-3
            cost = (EW(Re, r, dq) - base) / dq
            KE = Phi(Rta, Re) - Phi(r, Re)
            print(f"{Re:4.0f} {Rta:5.0f} {f:5.2f}  {cost:6.3f} {KE:6.3f}  {KE / cost:6.3f}  {KE - cost:+.3f}")
