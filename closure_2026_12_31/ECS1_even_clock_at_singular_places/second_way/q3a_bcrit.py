"""Q3a: value of b at which p is first reached by slices from infinity with a regular centre (arc-length way)"""
import numpy as np
from scipy.optimize import brentq
from arc import *
from q2_limits import surf, S, hfun
def hp(n, b, k=13.0, rt=1e-12, hmax=0.1):
    cl = Cloud(n, b); return hfun(surf(cl, 10.0**-k*cl.ts0, rt, hmax=hmax))
for n in (1, 2):
    print('n=%d : h=E_b-S(R_b) on the slice through p'%n, [(b, round(hp(n, b), 5)) for b in ((4, 5, 6, 7, 8, 10) if n == 1 else (10, 11, 12, 13, 14, 15, 20))])
    for k in (10., 12., 13., 14.):
        for rt in (1e-11, 1e-13):
            lo, hi = (4., 10.) if n == 1 else (10., 15.)
            bc = brentq(lambda b: hp(n, b, k, rt), lo, hi, xtol=1e-13, rtol=1e-14)
            s = surf(Cloud(n, bc*(1+1e-10)), 10**-k*Cloud(n, bc*(1+1e-10)).ts0, rt)
            print('   n=%d  1-tc/ts=1e-%g rtol %.0e  b_crit = %.10f   R_b there %.7f  C-Cmax %.1e'%(n, k, rt, bc, s[0], s[1]-CMAX))
    for db in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8):
        cl = Cloud(n, bc*(1+db)); q = regular(cl, 1e-13*cl.ts0, hmax=0.1)
        print('      b=b_crit(1+%g): T_p=%.6f (T_p-ts0 %.5f) C_p=%.9f N_c=%.4e R_b=%.6f'%(db, q['T']+cl.ts0, q['T'], q['C'], q.get('Nc', np.nan), q['Rb']))
# n=3
print('n=3: closed form of the fold: ')
u = (-3+np.sqrt(13))/2; b2 = 0.75*(1+u)/(u**(2/3)*(1-u)); print('   beta^2=%.9f xi=%.9f  b_fold=%.9f'%(b2, -2*b2**1.5, b2*32**(2/3)))
bf = b2*32**(2/3)
for b in (31.0, 31.2, 31.3, bf*(1-1e-4), bf*(1+1e-4), 31.34, 31.4, 31.6, 32., 33., 35., 40.):
    cl = Cloud(3, b); rows = []
    for k in (4, 8, 12, 15, 20, 30, 60, 100):
        q = regular(cl, 10.0**-k*cl.ts0, hmax=0.1)
        rows.append('%.5f'%(q['T']+cl.ts0) if 'C' in q else 'stuck')
    print('   b=%.5f  T at 1-tc/ts=1e-(4,8,12,15,20,30,60,100):'%b, rows)
