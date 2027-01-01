"""How far do the two readings of 'rest mass on the slice' move for family B with the start, tolerance and grid of the cylinder part?"""
import numpy as np
from q4_main import setup, solveB
from slowman import manifold, rest_inner
for n in (2, 3):
    cl, Tp, Cp, _ = setup(n, 100.)
    Ms = [manifold(cl, np.geomspace(lo*100., 100.*(1-1e-10), N), it) for lo, N, it in ((1e-4, 1201, 5), (1e-3, 501, 4))]
    for dT in (0.01, 0.1, 1., 10., 100.):
        v = []
        for eta, rt in ((1e-7, 1e-13), (1e-6, 1e-12)):
            r0, B = solveB(cl, Tp+dT, eta=eta, rtol=rt)
            for M in Ms: v.append((B['Mr']+rest_inner(cl, M, r0), B['Mn']+float(cl.m(r0))))
        v = np.array(v); print('n=%d B T-T_p=%-5g int rho dV = %.7f (spread %.1e), int rho cosh(chi) dV = %.9f (spread %.1e)'%(n, dT, v[0, 0], np.ptp(v[:, 0]), v[0, 1], np.ptp(v[:, 1])))
    print('n=%d B late limit int rho dV = %.7f and %.7f with the two grids'%(n, *[rest_inner(cl, M, M['r'][-1] if 'r' in M else 100.*(1-1e-10)) for M in Ms]))
