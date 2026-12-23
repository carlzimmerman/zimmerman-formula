"""ONEMU join: one mu_K everywhere, weak field. Clock at rest inside r_j, flowing without charge outside, its potential dying away far out.
Units: length r_M = sqrt(GM/a0), pull a0. x = pull/a0, X = clock's potential, e = mu^2 r_M^2, l = Lambda c^2 r_M/a0. Body: Plummer ball.
At rest:  (s^2 x^2/(1+x))' = m_b' - s^2 (e X + l).   Flowing: (s^2 x/(1+x))' = e s^2 X.   Join where the charge at rest reaches zero.
MUTATE=1 leaves out the mu term inside the galaxy (the hand switch of IND and GAP) but tests with it: must fail, exit 1."""
import os, sys, json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
MUT = os.environ.get("MUTATE") == "1"
G, c, Mpc, Ms = 6.6743e-11, 2.99792458e8, 3.0857e22, 1.98847e30
rcr = 3*(67.4e3/Mpc)**2/(8*np.pi*G); rDE = .685*rcr; Lc2 = 8*np.pi*G*rDE; HL = np.sqrt(Lc2/3)
FOOT = dict(canonical=rDE, alt=rcr)
def xh(h): h = np.maximum(h, 0); return (h+np.sqrt(h*h+4*h))/2
def rest(C, e, l, b, smax=1e5, ein=None):
    ein = e if ein is None else ein
    mb1 = lambda s: 3*s*s/b**3*(1+(s/b)**2)**-2.5
    def f(z, u):
        s = np.exp(z); return [s*(mb1(s)-s*s*(ein*u[1]+l)), s*xh(u[0]/s**2)]
    def charge(z, u):   # K rho_Q = div p - e X
        s = np.exp(z); h = max(u[0]/s**2, 1e-300); x = xh(h); N1 = f(z, u)[0]/s
        return (N1/s**2-2*h/s)/(x*(x+2))+2*x/(1+x)/s-e*u[1]
    charge.terminal = True; charge.direction = -1
    s0 = 1e-4*b; so = solve_ivp(f, (np.log(s0), np.log(smax)), [(s0/b)**3, C], events=charge, rtol=1e-10, atol=1e-14, method="LSODA", dense_output=True)
    if not len(so.t_events[0]): return None
    s = np.exp(so.t_events[0][0]); N, X = so.y_events[0][0]; return s, X, xh(N/s**2), so
def flow(sj, xj, e):
    """dying solution outside with given pull at sj: shoot inward on the size A."""
    k = np.sqrt(e); S = sj+14/k; ps = xj/(1+xj)*sj**2
    f = lambda s, u: [e*s*s*u[1], (u[0]/s**2)/max(1-u[0]/s**2, 1e-12)]
    def run(la, dense=False):
        A = np.exp(la); X = -A/S; w = A*(1+k*S)        # X = -A exp(-k(s-S))/s
        ev = lambda s, u: u[0]/s**2-.999999; ev.terminal = True
        return solve_ivp(f, (S, sj), [w, X], rtol=1e-10, atol=1e-300, method="LSODA", dense_output=dense, events=ev)
    def g(la):
        so = run(la); return 1. if so.status == 1 else np.log(so.y[0, -1]/ps)
    x0 = np.log(ps)-k*(S-sj)-np.log(1+k*sj); g0 = g(x0); x1 = x0-g0; root = None        # secant from the linear answer, slope about 1
    for _ in range(8):
        g1 = g(x1)
        if abs(g1) < 1e-10: root = x1; break
        if g1 == g0: break
        x0, g0, x1 = x1, g1, x1-g1*(x1-x0)/(g1-g0)
    if root is None:
        lo = np.log(ps)-k*(S-sj)-np.log(1+k*sj)-8; hi = lo+20
        while g(hi) < 0: hi += 5
        while g(lo) > 0: lo -= 10
        root = brentq(g, lo, hi, xtol=1e-11)
    so = run(root, True); return so.y[1, -1], so
def mismatch(C, e, l, b, ein=None):
    R = rest(C, e, l, b, ein=ein)
    if R is None: return None
    return R[1]-flow(R[0], R[2], e)[0], R
def join(e, l, b, ein=None, n=26, first=False):
    """all levels C of the clock for which both conditions hold; from the outermost bracket inward."""
    big = 3+6*np.log1p(1/np.sqrt(l)); Cs = -np.r_[1e-3, np.geomspace(1e-2, big, n)]; last = None; out = []; seen = []
    for C in Cs:
        m = mismatch(C, e, l, b, ein)
        if m is None: last = None; continue
        if last and last[1]*m[0] < 0:
            C0 = brentq(lambda q: mismatch(q, e, l, b, ein)[0], C, last[0], xtol=1e-9); d, R = mismatch(C0, e, l, b, ein)
            if abs(d) < 1e-6*max(1, abs(R[1])): out.append((C0,)+R)
            if first and out: return out
        last = (C, m[0]); seen.append(last)
    if not out and len(seen) > 2:                          # near the merger both roots can hide between two grid points: look at the lowest point
        i = min(max(int(np.argmin([q[1] for q in seen])), 1), len(seen)-2); D = lambda q: mismatch(q, e, l, b, ein)[0]
        lo = minimize_scalar(D, bounds=(seen[i+1][0], seen[i-1][0]), method="bounded", options=dict(xatol=1e-4*abs(seen[i][0])))
        if lo.fun < 0 and seen[i-1][1] > 0: C0 = brentq(D, lo.x, seen[i-1][0], xtol=1e-9); out.append((C0,)+mismatch(C0, e, l, b, ein)[1])
    return out
def speed2(R, e, l, b, C0):
    """smallest (v^2/2)/(x_j s_j) outside, should not be negative; and v against sqrt(l/3) s far out"""
    sj, Xj, xj, _ = R; _, so = flow(sj, xj, e); mb = lambda s: (s/np.sqrt(s*s+b*b))**3
    sc = np.sqrt(3/l); s = np.unique(np.r_[sj*(1+np.geomspace(1e-3, 1, 60)), np.geomspace(2*sj, max(4*sj, 5*sc**.0*sj), 60)])
    s = s[s < sj+13/np.sqrt(e)]; M0 = sj**2*xj+l*sj**3/3; dm = lambda q: mb(q)-mb(sj)
    phi = M0*(1/sj-1/s)-l*(s*s-sj*sj)/6+0*s
    ex = np.array([solve_ivp(lambda q, u: [dm(q)/q**2], (sj, q1), [0], rtol=1e-8).y[0, -1] for q1 in s[::12]]).max()
    v2 = so.sol(s)[1]-Xj-phi; return v2.min()/(xj*sj), ex/(xj*sj), v2[-1]/(l*s[-1]**2/6)
if __name__ == "__main__":
    ok = True; out = []
    print("A. dimensionless: does a join exist, as a function of m = mu V/H_L (V^4 = G M a0, H_L^2 = Lambda c^2/3)?")
    for w in (1e-3, 1e-2, 1e-1):                         # w = V H_L / a0 = sqrt(l/3): how deep in the law the edge lies
        l = 3*w*w; row = []
        for m in (.01, .3, 1, 1.4, 1.7, 5):
            e = (m*w)**2; J = join(e, l, 1.0, ein=0. if MUT else None, first=True)
            if MUT:                                        # test the hand-switched galaxy with the real equation
                C, sj, Xj, xj, so = J[0]; t = np.log(sj*.5); d = 1e-4
                N1 = (so.sol(t+d)[0]-so.sol(t-d)[0])/(2*d); s = sj*.5
                r = abs(N1-s*(3*s*s*(1+s*s)**-2.5-s*s*(e*so.sol(t)[1]+l)))/abs(N1); row.append(f"{m}: misfit {r:.1e}"); ok &= r < 1e-3; continue
            row.append(f"{m}: "+("none" if not J else " / ".join(f"r_j {j[1]*(l/3)**(1/3.):.3f} r_0 = {j[1]:.0f} r_M, C {j[0]:.2f}" for j in J)))
        print(f" w = {w:g}:", "; ".join(row), flush=True)
    if MUT: print("ALL PASS" if ok else "SOME FAIL (as it must)"); sys.exit(0 if ok else 1)
