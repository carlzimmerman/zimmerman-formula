"""Which continuation do neighbouring clouds choose?  (i) n=3, b just under the threshold 31.3264: the centre never reaches ts(0), its slices are regular for ever.
(ii) n=2 b=100 with the last bit of the clock's centre removed is not available (p always reached), so (i) is the clean test.
Compare C(T) of those regular slices with family B of clouds just above the threshold."""
import numpy as np
from scipy.optimize import brentq
from famB import *
def regC(b, T):
    """regular slice of cloud b at T (absolute time from t=0)"""
    cl = Cloud(3, b)
    f = lambda L: (lambda q: q['T']+cl.ts0-T if np.isfinite(q['T']) else 1e3)(regular(cl, 10**L*cl.ts0, rtol=1e-12, hmax=0.1))
    hi = -1.0; lo = hi
    while f(lo) < 0: lo -= 1.0
    L = brentq(f, lo, lo+1.0, xtol=1e-13); q = regular(cl, 10**L*cl.ts0, rtol=1e-12, hmax=0.1); return L, q['C'], q['T']+cl.ts0
def BC(b, T):
    """family B of a cloud just above the threshold: slices leaving the cylinder; the cylinder state at shell r0 is found by bisection
    between slices that fall in and slices that reach infinity (judged at the surface)"""
    from local_n3 import roots, fn
    cl = Cloud(3, b); beta = np.sqrt(b)/32**(1/3); w = roots(beta)['P2']; v, q, FR = fn(beta)
    chi = np.arctanh((FR(w)+3*v(w)**2)/(4*v(w))); x2 = 2/v(w)**2
    def go(r0, x):
        y = cyl_state(cl, r0, x, chi); code, y, r, out, se, ns = integ(cl, y, r0, 1, rtol=1e-12)
        if code != 1: return -1.0, None
        R = np.exp(y[1]); E = np.cosh(y[2])-np.sqrt(2/R)*np.sinh(y[2]); return E-(1.5-R)*np.sqrt(R*R+R+.75)/R**2, y
    def xs(r0):
        lo, hi = 1.3, 3.2
        if not (go(r0, lo)[0] < 0 < go(r0, hi)[0]): return None
        for _ in range(60):
            mid = 0.5*(lo+hi)
            if go(r0, mid)[0] > 0: hi = mid
            else: lo = mid
        return hi
    # first shell r0 where the cylinder must still be followed: run through r0, amplitude fixed, until T is bracketed
    best = None
    for r0 in np.geomspace(1e-3*b, 0.8*b, 24):
        x = xs(r0)
        if x is None: continue
        f = lambda le: finish(cl, go(r0, x*(1+np.exp(le)))[1], want_N=False)['T']+cl.ts0-T
        a, c = f(np.log(1e-9)), f(np.log(1e-2))
        if a > 0 > c:
            le = brentq(f, np.log(1e-9), np.log(1e-2), xtol=1e-11); q = finish(cl, go(r0, x*(1+np.exp(le)))[1], want_N=False); return r0, q['C'], q['T']+cl.ts0
    return np.nan, np.nan, np.nan
if __name__ == '__main__':
    for T in (62., 66., 75.):
        rows = []
        for b in (30.9, 31.0, 31.1, 31.2): L, C, t = regC(b, T); rows.append((b, C)); print('T=%g regular slices of b=%.2f: C=%.8f, centre stuck at 1-tc/ts=%.3e'%(T, b, C, 10**L))
        p = np.polyfit([x[0]-31.35 for x in rows], [x[1] for x in rows], 3); 
        for b in (31.4, 31.5, 31.6, 31.8):
            r0, C, t = BC(b, T); print('T=%g family B of b=%.2f: C=%.8f (leaves the cylinder after r=%.3e) ; regular slices extrapolated to this b: %.8f'%(T, b, C, r0, np.polyval(p, b-31.35)))
