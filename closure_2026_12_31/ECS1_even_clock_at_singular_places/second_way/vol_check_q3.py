"""Volume way near the thresholds of Q3a and for the clouds that never reach p (Q2)."""
import numpy as np, sys
from scipy.interpolate import interp1d
import volmax as vm
from arc import *
from vol_check_regular import chain
def ex(a): return a[-1]+(a[-1]-a[-2])/3
def vol(n, b, k, Ns=(1000, 2000)):
    cl = Cloud(n, b); tau = 10.0**-k*cl.ts0; rc = (tau/(cl.ts0*cl.c))**(1.0/n); res = []
    for N in Ns:
        r, d, C, inf = chain(cl, k, N, 0.5*rc); res.append((C, inf['T'], inf['conv']))
    q = regular(cl, tau, rtol=1e-13, hmax=0.05)
    return ex([x[0] for x in res]), ex([x[1] for x in res]), q['C'], q['T'], all(x[2] for x in res), cl
bc = {1: 8.2155935345, 2: 14.3009059373}
for n in (1, 2):
    T = []
    for e in (3e-3, 1e-3, 3e-4):
        b = bc[n]*(1+e); C, t, Ca, Ta, ok, cl = vol(n, b, 5); T.append((b, t))
        print('n=%d b=%.7f 1-tc/ts=1e-5: volume way T-ts0=%.7f C=%.9f | arc way %.7f %.9f conv %s'%(n, b, t, C, Ta, Ca, ok)); sys.stdout.flush()
    (b1, t1), (b2, t2) = T[-2], T[-1]; q = np.exp(-(t2-t1)/(3*np.sqrt(6)/4)*1.0)
    # (b2-bc)/(b1-bc)=q (leading)
print('   (see vol_check_q3b.py for the threshold with the mesh taken out properly)')
for b, k in ((31.6, 6), (31.0, 6), (40., 6)):
    C, t, Ca, Ta, ok, cl = vol(3, b, k)
    print('n=3 b=%g 1-tc/ts=1e-%d: volume way T-ts0=%.7f C=%.8f | arc way %.7f %.8f conv %s'%(b, k, t, C, Ta, Ca, ok)); sys.stdout.flush()
# clouds that do not reach p: T given, large
from q2_limits import limit
from scipy.optimize import brentq
for n, b in ((2, 10.), (3, 10.), (0, 10.)):
    cl = Cloud(n, b); L = np.log10(0.1115605002942) if n == 0 else limit(cl)
    for Tv in (25.,):
        res = []
        for N in (800, 1600, 3200):
            r = vm.mesh(cl.b, 0.3*b, N)
            if not res:
                d = np.full(N+1, -cl.ts0); C = 2.0
                d, C, inf = vm.solve(cl, r, d, C, 'd0', -cl.ts0); Tn = inf['T']
                while Tn < Tv-1e-12:
                    Tn = min(Tn+0.5, Tv); d, C, inf = vm.solve(cl, r, d, C, 'T', Tn)
            else:
                d = interp1d(res[-1][3], res[-1][2], kind='cubic')(r); d, C, inf = vm.solve(cl, r, d, res[-1][1], 'T', Tv)
            res.append((-d[0]/cl.ts0, C, d, r, inf['conv'], inf['Rb']))
        l = brentq(lambda l: regular(cl, 10**(L+np.exp(l))*cl.ts0, rtol=1e-13, hmax=0.05)['T']-Tv, np.log(1e-9), np.log(0.05), xtol=1e-12)
        print('   arc way at the same T: 1-t_c/ts = %.10f'%10**(L+np.exp(l)))
        print('n=%d b=%g volume way at T-ts0=%g: 1-t_c/ts = %s -> %.10f ; limit by arc way %.10f ; C-Cmax=%.2e conv %s R_b=%.6f'%(n, b, Tv, ' '.join('%.9f'%x[0] for x in res), ex([x[0] for x in res]), 10**L, ex([x[1] for x in res])-CMAX, all(x[4] for x in res), ex([x[5] for x in res]))); sys.stdout.flush()
