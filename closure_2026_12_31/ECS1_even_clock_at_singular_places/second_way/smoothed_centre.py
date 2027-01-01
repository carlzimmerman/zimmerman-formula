"""Smooth the very centre: the shells r<eps are replaced by an even ball of the same mass (then nothing singular is visible and the slices with
a regular centre exist for ever). Which continuation do they follow after T_p of the unsmoothed cloud?"""
import numpy as np
from scipy.optimize import brentq
from famB import *
from q4_main import setup, solveA, solveB
def cored(cl, eps, tauc, rtol=1e-12):
    """regular-centre slice of the smoothed cloud, centre's time tauc before the core's own singular moment"""
    be = eps*(2.0/cl.F(eps))**(1/3); ce = Cloud(0, be); L = cl.lag(eps)
    y, r = centre_start(ce, tauc); code, y, r, _, _, _ = integ(ce, y, r, 1, rstop=eps, rtol=rtol, hmax=0.1)
    if code != 1: return None
    y = y.copy(); y[0] += L
    code, y, r, _, _, _ = integ(cl, y, eps, 1, rtol=rtol, hmax=0.1)
    if code != 1: return None
    R = np.exp(y[1]); E = np.cosh(y[2])-np.sqrt(2/R)*np.sinh(y[2])
    if E-(1.5-R)*np.sqrt(R*R+R+.75)/R**2 <= 0: return None
    return finish(cl, y)
for n, b in ((2, 100.), (3, 100.)):
    cl, Tp, Cp, _ = setup(n, b)
    for dT in (1., 10., 100.):
        T = Tp+dT; A = solveA(cl, T)[1]; r0, B = solveB(cl, T)
        print('n=%d b=100 T-T_p=%g: C_A=%.8f C_B=%.10f (B leaves its cylinder near r=%.3f)'%(n, dT, A['C'], B['C'], r0))
        efr = lambda r: 1.06*np.sqrt(3.0)*cl.m(r)/cl.dts(r)           # shells per e-fold on the cylinder
        for ne in (-6, -2, 2, 6, 10, 15, 20):
            eps = r0
            for _ in range(200): eps -= efr(eps)*ne/200
            f = lambda l: (lambda q: -1e3 if q is None else T-q['T'])(cored(cl, eps, np.exp(l)))
            ls = np.linspace(np.log(3*cl.ts0), np.log(1e-9*cl.ts0), 60); k = None; fp = f(ls[0])
            for i in range(1, len(ls)):
                fi = f(ls[i])
                if fp > 0 and fi < 0: k = i; break
                fp = fi
            if k is None: print('    eps=%.3f: not bracketed'%eps); continue
            lo, hi = ls[k-1], ls[k]
            for _ in range(60):
                mid = 0.5*(lo+hi)
                if f(mid) > 0: lo = mid
                else: hi = mid
            q = cored(cl, eps, np.exp(lo))
            print('    core eps=%8.4f (%+d e-folds inside that place): C=%.10f  C-C_B=%+.2e  T-T_p=%.8f  centre %.3e before its own end, centre lapse %.2e'%(eps, ne, q['C'], q['C']-B['C'], q['T']-Tp, np.exp(lo), q['Nc']), flush=True)
