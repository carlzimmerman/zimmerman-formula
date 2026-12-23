"""ONEMU full: the same join with the FULL metric (onemu_derive.py), from the centre to and through the cosmological horizon. One mu_K. c = 1.
At rest: y^2 = 1-2m/r, s = pull/a0 in the clock's frame, X = n-1 (lapse).
  0 = a s y - m/r^2 + L r/2 + r a^2 w(s) - r mu^2 (Q-1)^2/2,   w = ln(1+s)-s/(1+s),  Q = 1/n
  2m' = L r^2 + 2 r^2 a^2 w + 2 y a (r^2 p)' - r^2 mu^2 (1-Q^2) + 2 r^2 K rho_b,   n' = n a s / y
Body: stars on circular orbits (no radial pressure), so the first line has no matter term.
Flowing (n g = k): a (r^2 p)' = k r^2 mu^2 (n-1)/n^3, n' = k a s, (rF)' = 1 - L r^2 - 2 r^2 a^2 w + r^2 mu^2 (Q-1)^2, clock speed^2 = n^2 (n^2/k^2 - F).
Lengths in units of 1/sqrt(L). MUTATE=1 leaves the mu term out of the second line at rest (the hand switch) but tests with it: must fail, exit 1. (A first control flipped the mu term of the first line; that term is second order and the control did not bite, see onemu_full_MUTATE_weak_control.out.)"""
import os, sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
G, c, Mpc, Ms = 6.6743e-11, 2.99792458e8, 3.0857e22, 1.98847e30
rcr = 3*(67.4e3/Mpc)**2/(8*np.pi*G); FOOT = dict(canonical=.685*rcr, alt=rcr); LSI = 8*np.pi*G*.685*rcr/c**2; Lu = 1/np.sqrt(LSI)
wf = lambda s: np.where(s > 1e-4, np.log1p(s)-s/(1+s), s*s/2-2*s**3/3)
def rest(X0, M, b, a, mu, rmax=3.):
    rho = lambda r: 3*M*r*r/b**3*(1+(r/b)**2)**-2.5            # K r^2 rho_b = dM/dr (G = 1)
    qm = lambda X: X/(1+X)                                     # 1-Q
    def con(s, m, r, X): return a*s*np.sqrt(1-2*m/r)-m/r**2+r/2+r*a*a*wf(s)-r*mu*mu*qm(X)**2/2
    def solve_s(m, r, X):
        y = np.sqrt(1-2*m/r); s = max((m/r**2-r/2+r*mu*mu*qm(X)**2/2)/(a*y), 0)
        for _ in range(30):
            d = con(s, m, r, X)/(a*y+r*a*a*s/(1+s)**2); s = max(s-d, 0)
            if abs(d) < 1e-15*max(s, 1e-30): break
        return s
    def f(z, u):
        r = np.exp(z); m, X = u; y = np.sqrt(1-2*m/r); s = solve_s(m, r, X); X1 = (1+X)*a*s/y; q = qm(X); Q = 1-q
        Gs = a*y+r*a*a*s/(1+s)**2; Gm = -a*s/(r*y)-1/r**2; Gr = a*s*m/(r*r*y)+2*m/r**3+.5+a*a*wf(s)-mu*mu*q*q/2; GX = -r*mu*mu*q*Q*Q
        A = r*r/2+r*r*a*a*wf(s)-(0 if MUT else 1)*r*r*mu*mu*q*(2-q)/2+rho(r)+y*a*2*r*s/(1+s); B = y*a*r*r/(1+s)**2
        m1 = (A-B*(Gr+GX*X1)/Gs)/(1+B*Gm/Gs); return [r*m1, r*X1]
    def parts(z, u):
        r = np.exp(z); m, X = u; s = solve_s(m, r, X); d = f(z, u); m1, X1 = d[0]/r, d[1]/r; q = qm(X); y = np.sqrt(1-2*m/r)
        dens = m1-rho(r)-r*r/2-r*r*a*a*wf(s)+r*r*mu*mu*q*(2-q)/2        # = y a (r^2 p)'
        return s, dens/r**2+a*a*s*s/(1+s)-mu*mu*q*(1-q)          # Q K rho_Q
    ev = lambda z, u: parts(z, u)[1]; ev.terminal = True; ev.direction = -1
    r0 = 1e-3*b; m0 = M*(r0/b)**3+a*r0*r0*np.sqrt(M*r0/b**3/a) if M*r0/b**3 < a else M*(r0/b)**3+a*r0*r0
    so = solve_ivp(f, (np.log(r0), np.log(rmax)), [m0, X0], events=ev, rtol=1e-10, atol=1e-18, method="LSODA", dense_output=True)
    if not len(so.t_events[0]): return None
    r = np.exp(so.t_events[0][0]); m, X = so.y_events[0][0]; return r, m, X, solve_s(m, r, X), so
def flow(rj, sj, Xj_, mj, a, mu, rend=None):
    """outside: shoot inward for the dying lapse; k depends on the lapse at the join, iterate"""
    k = 1.; R = rj+14/mu
    for _ in range(2):
        f = lambda r, u: [k*r*r*mu*mu*u[1]/(1+u[1])**3/a, k*a*(u[0]/r**2)/max(1-u[0]/r**2, 1e-12)]
        ev = lambda r, u: u[0]/r**2-.999999; ev.terminal = True
        def run(la, dense=False):
            A = np.exp(la); return solve_ivp(f, (R, rj), [A*(1+mu*R)/a, -A/R], rtol=1e-11, atol=1e-300, method="LSODA", dense_output=dense, events=ev)
        tgt = sj/(1+sj)*rj**2
        def g(la):
            so = run(la); return 1. if so.status == 1 else np.log(so.y[0, -1]/tgt)
        x0 = np.log(tgt*a)-mu*(R-rj)-np.log(1+mu*rj); g0 = g(x0); x1 = x0-g0; root = None        # secant from the linear answer, slope about 1
        for _ in range(8):
            g1 = g(x1)
            if abs(g1) < 1e-10: root = x1; break
            if g1 == g0: break
            x0, g0, x1 = x1, g1, x1-g1*(x1-x0)/(g1-g0)
        if root is None:
            lo = np.log(tgt*a)-mu*(R-rj)-np.log(1+mu*rj)-8; hi = lo+20
            while g(hi) < 0: hi += 5
            while g(lo) > 0: lo -= 10
            root = brentq(g, lo, hi, xtol=1e-12)
        so = run(root, True); Xj = so.y[1, -1]; k = (1+Xj)/np.sqrt(1-2*mj/rj)
    return Xj, k, so
def solve(M, b, a, mu, guess=None, n=22):
    V2 = np.sqrt(M*a); big = V2*(3+6*np.log1p(np.sqrt(a/M)*1.)); last = None
    def D(X0):
        R = rest(X0, M, b, a, mu)
        if R is None: return None
        r, m, X, s, _ = R; return X-flow(r, s, X, m, a, mu)[0], R
    for X0 in -V2*np.geomspace(1e-2, big/V2, n):
        d = D(X0)
        if d is None: last = None; continue
        if last and last[1]*d[0] < 0:
            X = brentq(lambda q: D(q)[0], X0, last[0], xtol=1e-13*V2, rtol=1e-13); return (X,)+D(X)[1]
        last = (X0, d[0])
if __name__ == "__main__":
    ok = True
    print("full metric; lengths in Mpc; V = (G M a0)^(1/4)")
    rows = [("canonical", k, mu, 200e3) for k in (.05, .5, 5) for mu in (.05, .2)]+[("alt", k, mu, 200e3) for k in (.05, .5, 5) for mu in (.05, .2)]
    rows += [("canonical", .5, .02, 3e6), ("canonical", 5, .02, 3e6), ("alt", .5, .02, 3e6), ("canonical", .5, .5, 6e4), ("alt", .5, .5, 6e4)]
    for foot, kap, muM, V in (rows[1:2] if MUT else rows):
        a = kap*c*np.sqrt(G*FOOT[foot])*Lu/c**2; mu = muM*Lu/Mpc; M = (V/c)**4/a; b = .1*np.sqrt(M/a)
        S = solve(M, b, a, mu)
        if S is None: print(foot, kap, muM, V, "NO JOIN"); ok = False; continue
        X0, rj, mj, Xj, sj, so = S; Xe, k, fl = flow(rj, sj, Xj, mj, a, mu)
        # out through the horizon: beyond the shooting radius the lapse is 1 to 1e-13
        rs = np.unique(np.r_[np.geomspace(rj, min(rj+14/mu, 4), 4000), np.linspace(min(rj+14/mu, 3.99), 4, 2000)]); X = np.where(rs < rj+14/mu, fl.sol(np.minimum(rs, rj+14/mu))[1], 0); u0 = np.where(rs < rj+14/mu, fl.sol(np.minimum(rs, rj+14/mu))[0], 0)/rs**2
        s = u0/(1-u0); src = rs**2/2+rs**2*a*a*wf(s)-rs**2*mu*mu*(X/(1+X))**2/2
        m = mj+np.r_[0, np.cumsum(np.diff(rs)*(src[1:]+src[:-1])/2)]; F = 1-2*m/rs; v2 = (1+X)**2*(((1+X)/k)**2-F)
        rel = v2[1:]/np.maximum(2*mj/rs[1:], rs[1:]**2/3); hor = rs[np.argmax((F < 0) & (rs > .5))]
        # independent residual of the second equation at rest, by differences
        z = np.log(rj)-np.linspace(.3, 5, 15); h = 1e-3; res = []
        for zz in z:
            r = np.exp(zz); q = lambda zz: so.sol(zz); n1 = (np.log1p(q(zz+h)[1])-np.log1p(q(zz-h)[1]))/(2*h*r)
            pr = lambda zz: (lambda r, u, n1: np.sqrt(1-2*u[0]/r)*n1/a)(np.exp(zz), q(zz), (np.log1p(q(zz+h)[1])-np.log1p(q(zz-h)[1]))/(2*h*np.exp(zz)))
            fl_ = lambda zz: np.exp(2*zz)*pr(zz)/(1+pr(zz)); m1 = (q(zz+h)[0]-q(zz-h)[0])/(2*h*r); y = np.sqrt(1-2*q(zz)[0]/r); Qm = -q(zz)[1]/(1+q(zz)[1])
            s_ = pr(zz); e1 = y*y+2*r*a*s_*y-(1-r*r-2*r*r*a*a*wf(s_)+r*r*mu*mu*Qm**2)
            e2 = 2*m1-(r*r+2*r*r*a*a*wf(s_)+2*y*a*(fl_(zz+h)-fl_(zz-h))/(2*h*r)-r*r*mu*mu*(1-(1+Qm)**2)+6*M*r*r/b**3*(1+(r/b)**2)**-2.5)
            res.append(max(abs(e1)/(2*r*a*s_*y), abs(e2)/abs(2*m1)))
        good = max(res) < 1e-4 and rel.min() > -1e-3 and np.all(np.isfinite(X)); ok &= good
        print(f"{'PASS' if good else 'FAIL'} {foot:9s} kappa {kap:5g} mu {muM:5g}/Mpc V {V/1e3:6g} km/s (muV/H {mu*V/c*np.sqrt(3):.2f}) M {M*Lu*c*c/G/Ms:.2e} Msun: join {rj*Lu/Mpc:.3f}, clock level {X0:.3e}, energy const k-1 {k-1:.2e}, horizon at {hor*Lu/Mpc:.0f}, lapse there 1{X[np.argmax(rs >= hor)]:+.1e}, least v^2/scale {rel.min():.1e}, residual {max(res):.1e}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
