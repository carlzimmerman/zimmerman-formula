"""Each slice of the continuum hugs one definite later light ray from p: which one? (ray followed outwards from the slice's inner part)"""
import numpy as np, sys
import planeTC as pt
from planeTC import *
from q4_main import setup, solveA, solveB
from q3b_rays import Rexit
for n in (2, 3):
    cl, Tp, Cp, _ = setup(n, 100.)
    print('n=%d b=100: first ray from p leaves the cloud at R=%.6f'%(n, Rexit(n, 100., 2, 1e-7)[0]))
    for dT in (1., 10., 100.):
        T = Tp+dT; A = solveA(cl, T)[1]; B = solveB(cl, T)[1]; w = B['C']-A['C']; row = []
        for f in (1e-3, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.9999):
            y = to_surface(cl, T, A['C']+f*w); y = list(y); y[3:] = [0.0]*6
            o = integ(cl, y, cl.b, -1, rtol=1e-12, rstop=1e-3*cl.b, Rstop=1e-13, chimax=25.0)
            q = o[1]; r = o[2]
            ro = ray(cl, q[0], np.exp(q[1]), r, e=1, dirt=1, Rstop=1e-3*np.exp(q[1]), rtol=1e-12)
            # backwards: does this ray come from p (and not from the centre before p)?
            bk = ray(cl, q[0], np.exp(q[1]), r, e=1, dirt=-1, rstop=2e-2*cl.b, Rstop=1e-13, rtol=1e-12)
            row.append('%g: %s%s'%(f, '%.3f'%np.exp(ro[1][1]) if ro[0] == 1 else 'falls in', '' if bk[1][0] > 0 else ' (from before p!)'))
        print('   T-T_p=%g  f=(C-C_A)/(C_B-C_A): R where its ray leaves the cloud:  '%dT, '; '.join(row)); sys.stdout.flush()
