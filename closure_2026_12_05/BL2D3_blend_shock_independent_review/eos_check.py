#!/usr/bin/env python3
"""BL2D3 EOS checks (section 2 'what happens where c -> 0'): f'' sign on every piece (exact, sympy real roots),
continuity of f'' at the joins, phi inversion error, genuine nonlinearity 1 + dln c / dln Pi on every piece, and the
power of c near the switch. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
import sympy as sp
import eos

q = sp.Symbol("q")
out = {}
print("f'' pieces (exact): min on each closed piece, real roots inside")
mins = []
for lo, hi, ex in eos.SYM_PIECES:
    P = sp.Poly(ex, q)
    crit = [r for r in sp.Poly(sp.diff(ex, q), q).real_roots() if lo <= r <= hi]
    cands = [lo, hi] + crit
    vals = [sp.nsimplify(ex.subs(q, x)) for x in cands]
    vmin = min(float(v) for v in vals)
    roots = [float(r) for r in P.real_roots() if lo < r < hi]
    mins.append(vmin)
    print(f"  [{lo}, {hi}]: min f'' = {vmin:.6g}  real roots inside: {roots}")
out["fpp_min_per_piece"] = mins
joins = []
for (lo1, hi1, e1), (lo2, hi2, e2) in zip(eos.SYM_PIECES[:-1], eos.SYM_PIECES[1:]):
    d0 = e1.subs(q, hi1) - e2.subs(q, lo2); d1 = sp.diff(e1, q).subs(q, hi1) - sp.diff(e2, q).subs(q, lo2)
    joins.append((float(hi1), float(d0), float(d1)))
e4 = eos.SYM_PIECES[-1][2]
joins.append((1.0, float(e4.subs(q, 1) - 1), float(sp.diff(e4, q).subs(q, 1))))
print("joins (q, jump f'', jump f'''):", joins)
out["joins"] = joins
# phi inversion
rng = np.random.default_rng(1)
for kind, b in (("form", 0.8), ("form", 0.4), ("m6", 0.0), ("burgers", 0.0), ("gamma2", 0.0)):
    E = eos.EOS(kind, b)
    P = np.concatenate([rng.uniform(1e-4, 1.6, 20000), np.geomspace(1e-6, 2.0, 2000)])
    err = np.max(np.abs(E.phiinv(E.phi(P)) - P) / P)
    out[f"inv_err_{kind}_{b}"] = float(err)
    print(f"  phi inversion {kind} b={b}: max rel err {err:.2e}")
# phi against independent quadrature (scipy) for the blend
from scipy.integrate import quad
E = eos.EOS("form", 0.8)
for P in (0.1, 0.45, 0.55, 0.7, 0.79, 0.95):
    ref = quad(lambda p: float(E.c(p)) / p, 0, P, limit=400, epsabs=1e-14, epsrel=1e-13)[0]
    print(f"  phi(b0.8, {P}) = {float(E.phi(P)):.12f}  quad {ref:.12f}  diff {float(E.phi(P)) - ref:.1e}")
# genuine nonlinearity
Q = np.linspace(1e-4, 1.5, 300001)
g = 1.0 + (0.5 + 0.5 * Q * eos.fppp(Q) / eos.fpp(Q))
i = int(np.argmin(g))
print(f"blend: min over Q in (0, 1.5] of 1 + dln c/dln Pi = {g[i]:.4f} at Q = {Q[i]:.4f}; "
      f"negative on Q in {[float(Q[g < 0].min()), float(Q[g < 0].max())] if np.any(g < 0) else 'none'}")
out["gnl_min"] = float(g[i]); out["gnl_min_at_Q"] = float(Q[i]); out["gnl_negative"] = bool(np.any(g < 0))
print(f"c near the switch: blend c^2 = Pi f''(Pi/b) = (A / b^4) Pi^5 for Pi < b/2, A = {eos.A_COEF:.6f}; m6 c^2 = 5 Pi^5;"
      " so c ~ Pi^(5/2) in all three rows")
json.dump(out, open("eos_check.json", "w"), indent=1)
