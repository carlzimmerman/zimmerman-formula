"""Q3b: critical b for the first ray from p to leave the cloud with the surface outside R=2"""
import numpy as np
from scipy.optimize import brentq
from q3b_rays import *
for n, lo, hi in ((1, 10., 20.), (2, 20., 30.)):
    for mode, x in ((1, 1e-10), (1, 1e-13), (2, 1e-5), (2, 1e-7)):
        for rt in (1e-11, 1e-13):
            bc = brentq(lambda b: Rexit(n, b, mode, x, rt)[0]-2.0, lo, hi, xtol=1e-12, rtol=1e-14)
            print('n=%d %s %g rtol %.0e : b_vis = %.10f'%(n, 'from centre eps/ts0' if mode == 1 else 'from p r0/b', x, rt, bc))
    # third way: follow the ray backwards from (surface, R=2): does it end at the regular centre before ts(0) or after?
    def back(b, rt=1e-12):
        cl = Cloud(n, b)
        # surface at R=2: t_b: R^1.5=1.5 sqrt2 (lagb-d)
        d = cl.lagb-2.0**1.5/(1.5*np.sqrt(2.0))
        o = ray(cl, d, 2.0, cl.b, e=1, dirt=-1, Rstop=1e-9, rstop=1e-12, rtol=rt)
        return o
    lo2, hi2 = lo, hi
    for it in range(60):
        mid = 0.5*(lo2+hi2); o = back(mid)
        y = o[1]
        # before p: ends near R=0 with del<0
        if y[0]-np.exp(y[1]) < 0: lo2 = mid          # ray through (surface,R=2) left the centre before ts(0): p's first ray arrives later -> R<2
        else: hi2 = mid
        if hi2-lo2 < 1e-11: break
    print('n=%d backwards from (surface, R=2): b_vis in [%.10f, %.10f]'%(n, lo2, hi2), ' last end: del=%.3e R=%.3e r=%.3e'%(y[0], np.exp(y[1]), o[2]))
print('n=3: local threshold b = (16*(26+15 sqrt3)/2)^(2/3) =', (16*(26+15*np.sqrt(3))/2)**(2/3), ' xi_c = -(26+15 sqrt3)/2 =', -(26+15*np.sqrt(3))/2)
bt = (16*(26+15*np.sqrt(3))/2)**(2/3)
for b in (bt*(1+1e-3), bt*(1+1e-4), bt*(1+1e-6), bt*(1+1e-9)):
    print('   n=3 b=%.9f  R at exit, from p: %.8f'%(b, Rexit(3, b, 2, 1e-6)[0]))
for b in (bt*(1-1e-6), bt*(1-1e-4), bt*(1-1e-3), 55.0, 50.0, 45.0):
    cl = Cloud(3, b); print('   n=3 b=%.9f (below): R at exit of centre rays eps=1e-3..1e-24:'%b, ['%.4f'%Rexit(3, b, 1, 10.0**-k)[0] for k in (3, 6, 9, 12, 15, 20, 24)])
