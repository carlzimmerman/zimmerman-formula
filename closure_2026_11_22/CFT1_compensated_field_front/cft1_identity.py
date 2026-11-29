#!/usr/bin/env python3
"""CFT1 part A: the energy match with the held field's exterior energy ending at R_ta (compensated far field), exact w.
Same layout and definitions as ICF1/icf1_energy_check.py; cost tail integrated to R_ta instead of infinity; KE from rest at R_ta."""
import numpy as np
from scipy.integrate import quad
B = 0.3
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def w(s): return -s - np.log1p(-s)
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def S_of(r, Re):
    rr = min(r, Re); y = Mb(rr) / rr**2; return slaw(y) * rr**2
def EW(Re, Rcut, add_at=None, dq=0.0):
    f = lambda r: r * r * w(min((S_of(r, Re) + (dq if (add_at is not None and r > add_at) else 0.0)) / r**2, 0.999999))
    edges = [1e-3] + sorted(p for p in (add_at, Re) if p) + [Rcut]; tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a: tot += quad(f, a, b, limit=400)[0]
    return tot
def Phi(r, Re):
    M = lambda x: Mb(x) + S_of(x, Re); return -quad(lambda x: M(x) / x**2, r, 1e5, limit=400)[0]
print("R_e  R_ta  r/R_e   cost_comp   KE    KE-cost   predicted G M_b (1/R_e - 1/R_ta)")
for Re in (15.0, 30.0, 60.0):
    for Rta in (2 * Re, 4 * Re, 10 * Re):
        base = EW(Re, Rta)
        for f in (0.5, 1.0):
            r = f * Re; dq = 1e-3
            cost = (EW(Re, Rta, r, dq) - base) / dq; KE = Phi(Rta, Re) - Phi(r, Re)
            pred = Mb(Re) * (1 / Re - 1 / Rta)
            print(f"{Re:4.0f} {Rta:5.0f} {f:5.2f}  {cost:8.4f}  {KE:7.4f}  {KE - cost:+.4f}   {pred:+.4f}")
