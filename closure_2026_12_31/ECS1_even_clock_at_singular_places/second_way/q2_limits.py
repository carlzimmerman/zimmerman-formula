"""Q2: where p is NOT reached: limiting centre time. Arc-length way.
T -> infinity exactly when the slice meets the surface on the inner separatrix of the bare hole's R=3/2 cylinder:
E_b = S(R_b) = (3/2-R_b) sqrt(R_b^2+R_b+3/4)/R_b^2  (valid for R_b on either side of 3/2)."""
import numpy as np
from scipy.optimize import brentq
from arc import *
def surf(cl, tauc, rtol=1e-12, eps=1e-5, hmax=0.1):
    y, r = centre_start(cl, tauc, eps)
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rtol, hmax=hmax)
    if code != 1: return None
    R = np.exp(y[1]); sh, ch, v = np.sinh(y[2]), np.cosh(y[2]), np.sqrt(2/R)
    return R, -R*R*(sh-v*ch), ch-v*sh, y
S = lambda R: (1.5-R)*np.sqrt(R*R+R+0.75)/R**2
def hfun(s):
    return -1.0 if s is None else s[2]-S(s[0])
def limit(cl, rt=1e-12, step=0.05, Lmin=-15):
    lo = None; prev = 0.0
    for L in np.arange(-0.3, Lmin, -step):
        if hfun(surf(cl, 10**L*cl.ts0, rt)) < 0: lo = L; break
        prev = L
    if lo is None: return None
    return brentq(lambda L: hfun(surf(cl, 10**L*cl.ts0, rt)), lo, prev, xtol=1e-14, rtol=1e-14)
if __name__ == '__main__':
    for n, b in ((0, 10.), (1, 5.), (2, 10.), (2, 15.), (3, 10.), (3, 20.), (3, 30.), (3, 31.)):
        cl = Cloud(n, b)
        for rt in (1e-10, 1e-12, 1e-13):
            L0 = limit(cl, rt)
            if L0 is None: print('n=%d b=%g : p reached (no limit down to 1-tc/ts=1e-15)'%(n, b)); break
            s1 = surf(cl, 10**(L0+1e-9)*cl.ts0, rt)
            print('n=%d b=%g rtol %.0e : limiting 1-t_c/ts(0) = %.10e  t_c/ts(0)=%.13f  R_b=%.8f C-Cmax=%.1e E_b %.3e S %.3e'%(n, b, rt, 10**L0, 1-10**L0, s1[0], s1[1]-CMAX, s1[2], S(s1[0])))
    # the way T runs off for n=3 b=30
    cl = Cloud(3, 30.); L0 = limit(cl)
    print('n=3 b=30: T against the distance from the limit'); last = None
    for k in range(0, 30, 2):
        q = regular(cl, 10**(L0+2.0**-k)*cl.ts0, rtol=1e-12, hmax=0.1)
        s = '' if last is None else ' efold(Nc) %.6f'%(-(q['T']-last['T'])/np.log(q['Nc']/last['Nc']))
        print('  1-tc/ts %.6e T %.5f C-Cmax %.3e R_b %.6f Nc %.4e%s %s'%(10**(L0+2.0**-k), q['T']+cl.ts0, q['C']-CMAX, q['Rb'], q.get('Nc', np.nan), s, 'throat in vacuum' if q.get('throat') else '')); last = q if 'Nc' in q else last
