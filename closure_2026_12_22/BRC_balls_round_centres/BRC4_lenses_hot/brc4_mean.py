#!/usr/bin/env python3
"""BRC4: why quick_look/lens3.py reads KRR 250.3 / 250.2 and Li 26.2 / 24.0 for T2 alone at sigma 0.05 and this lane 216 / 230 and 23 / 31. One question: what is in the ball outside the halo's edge when the cosmic mean is taken out. -> brc4_mean.out, .json. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import brc4_lib as B, blw6_lib as B6
from brc4_grade import *
import brc4_grade as GG
def lag(co, R2, f_r, f):
    """BLW6's answered(), half a shell late in mass (DEPARTURES D1)"""
    r, m = B6.answered((np.sqrt(co.e[1:] * co.e[:-1]), np.diff(np.r_[0., co.C[1:]])), f_r, f); return Matter(0., r, np.cumsum(m) - m / 2)
P = Out("brc4_mean"); RES = {}; REF = dict(canonical=(250.3, 26.2), alt=(250.2, 24.0))
P("BRC4: the cosmic mean in the ball, T2 alone, sigma 0.05. KRR | Li. Lines 73.68, 30.58. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
for f in FEET:
    for n, s in (("this lane: halo mass is the excess, constant outside", None), ("mean matter outside the edge, whole mean taken out", "filled"), ("nothing outside the edge, whole mean taken out", "empty")):
        t = table(f, Opt(t1=False, sub=s)); RES[f"{f}|{s}"] = v = krr(t, f), li(t); P(f"[{f}] {n:55s} {v[0]:6.1f} | {v[1]:5.1f}")
    keep = B.answered, B.RHOB0, GG.make_halo; B.answered, B.RHOB0, GG.make_halo = lag, 6.7, lambda M, z, *a, **k: (halo(M, z, 91), float(par(M, z)[1])); t = table(f, Opt(t1=False, sub="empty")); B.answered, B.RHOB0, GG.make_halo = keep; RES[f"{f}|shells"] = v = krr(t, f), li(t); P(f"[{f}] {'the same with BLW6s halo shells and its mean of 6.7':55s} {v[0]:6.1f} | {v[1]:5.1f}")
    P(f"[{f}] quick_look/lens3.py {'':35s} {REF[f][0]:6.1f} | {REF[f][1]:5.1f}")
P("\nMass in the ball that T2 reads, over the halo's mass plus galaxy, 1e10 and 1e11 Msun of ordinary matter at z 0.3:"); rho = (1 + X5) * RHOB0 * 1.3 ** 3
for Mb in (1e10, 1e11): M = Mb + float(m200(Mb)) * X5 / (1 + X5); x = np.array([300., 600, 1000, 1500, 2000]); R2 = float(par(float(m200(Mb)), .3)[1]); P(f"  {Mb:.0e}: at {x.astype(int).tolist()} kpc, filled {(1 - 4 * math.pi / 3 * rho * np.minimum(x, R2) ** 3 / M).round(3).tolist()}, empty {(1 - 4 * math.pi / 3 * rho * x ** 3 / M).round(2).tolist()}")
P.check("filled equals this lane", all(abs(RES[f"{f}|filled"][k] / RES[f"{f}|None"][k] - 1) < .02 for f in FEET for k in (0, 1)), "counting the mean matter and taking it out again changes nothing (2 per cent)")
P.check("empty gives lens3.py", all(abs(RES[f"{f}|shells"][0] / REF[f][0] - 1) < .05 and abs(RES[f"{f}|shells"][1] / REF[f][1] - 1) < .08 for f in FEET), "with BLW6's halo shells: KRR within 5 per cent and Li within 8")
P.end(RES)
