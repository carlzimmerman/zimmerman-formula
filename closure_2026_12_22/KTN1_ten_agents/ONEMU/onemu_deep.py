"""ONEMU deep: the join in the limit where the edge lies deep in the law (V H_L << a0). Lengths in r_0 = (G M/H_L^2)^(1/3), clock potential in V^2, V^4 = G M a0.
At rest: N' = -r^2 (m^2 X + 3), X' = sqrt(N)/r, N(0) = 1, m = mu_K V/H_L. Outside (1/mu >> r_0): r^2 pull constant, X = -sqrt(N_j)/... = -r_j X'(r_j).
kappa has dropped out altogether: one number m decides. (i) join where the charge at rest is zero; (ii) join anywhere the clock can let go, charge of either sign.
MUTATE=1 leaves out Lambda (3 -> 0): no join may exist at any m, so the claim 'a join exists' must fail, exit 1."""
import os, sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"; L = 0. if MUT else 3.
def shot(C, m):
    """integrate outward, stop where (r^2 pull)' = 0, i.e. dlnN/dlnr = -2; return r, N, X, mismatch"""
    f = lambda z, u: [-np.exp(3*z)*(m*m*u[1]+L), np.sqrt(max(u[0], 0))]
    ev = lambda z, u: f(z, u)[0]+2*u[0]; ev.terminal = True; ev.direction = -1
    so = solve_ivp(f, (-9, 6), [1, C-9], events=ev, rtol=1e-10, atol=1e-12)      # X = C + ln r near the centre
    if not len(so.t_events[0]): return None
    N, X = so.y_events[0][0]; return np.exp(so.t_events[0][0]), N, X, X+np.sqrt(N)
def joins(m):
    out = []; last = None
    for C in np.linspace(12, -25, 150):
        s = shot(C, m)
        if s is None: last = None; continue
        if last and last[1]*s[3] < 0: C0 = brentq(lambda q: shot(q, m)[3], C, last[0], xtol=1e-12); out.append((C0,)+shot(C0, m)[:3])
        last = (C, s[3])
    return out
print("(i) charge zero at the join"); any_ = False
for m in (1e-3, .1, .3, .6, .9, 1.2, 1.5, 2, 3, 5, 10):
    J = joins(m); any_ |= bool(J); print(f"  m = {m:g}: "+("none" if not J else "; ".join(f"r_j {j[1]:.3f} r_0, level {j[0]:.3f} V^2, bare mass left {j[2]:.3f}" for j in J)), flush=True)
if any_:
    lo, hi = .3, 5
    for _ in range(26):
        md = (lo+hi)/2
        if joins(md): lo = md
        else: hi = md
    print(f"  largest m = {lo:.4f}: V_max = {lo*67.4*np.sqrt(.685):.1f} km/s / (mu_K Mpc), for every kappa, on both footings")
# (ii) backward from any letting-go point: N_j = q^2, X_j = -q, r_j = 1; allowed if S'' >= 0: 2 q^2 + m^2 q <= 3 (r_j = 1 units, L = 3) ; need N(0) > 0
def N0(q, m):
    f = lambda z, u: [-np.exp(3*z)*(m*m*u[1]+3), np.sqrt(max(u[0], 0))]
    ev = lambda z, u: u[0]+1e-9; ev.terminal = True
    so = solve_ivp(f, (0, -14), [q*q+1e-12, -q], events=ev, rtol=1e-10, atol=1e-13); return so.y[0, -1] if so.status == 0 else -1
if not MUT:
    print("(ii) join anywhere, charge of either sign (units r_j = 1): r_j/r_0 = N(0)^(-1/3), m = mu V/H_L with V rescaled")
    # in units r_j = 1 the pull unit is free: N -> N0 N, X -> sqrt(N0) X, so m_true^2 = m^2 N0^(1/2) ... with N0 = N(0)
    best = (0,)
    for m in np.geomspace(.05, 60, 60):
        for q in np.r_[1e-4, np.linspace(.01, 1.23, 40)]:
            if 2*q*q+m*m*q > 3+1e-9: break
            n0 = N0(q, m)
            if n0 > 0 and m*n0**.25 > best[0]: best = (m*n0**.25, m, q, n0**(-1/3.))
    print(f"  largest m found = {best[0]:.3f} (at pull parameter q = {best[2]:.3g}, r_j = {best[3]:.3f} r_0)")
print("ALL PASS" if any_ else "SOME FAIL (as it must with Lambda left out)"); sys.exit(0 if any_ else 1)
