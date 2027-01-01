"""Volume way: the b for which the slice with centre at 1-tc/ts=1e-5 has T-ts0 = 11 and 14 (T runs to infinity at the threshold). b is extrapolated in the mesh, not T."""
import numpy as np, sys
from scipy.optimize import brentq
import volmax as vm
from arc import *
from vol_check_regular import chain
bc = {1: 8.2155935345, 2: 14.3009059373}; tauE = 3*np.sqrt(6)/4
def Tvol(n, b, N, k=5):
    cl = Cloud(n, b); tau = 10.0**-k*cl.ts0; rc = (tau/(cl.ts0*cl.c))**(1.0/n); r, d, C, inf = chain(cl, k, N, 0.5*rc); return inf['T']
for n in (1, 2):
    store = {}
    for Tt in (11.0, 14.0):
        g = lambda b: regular(Cloud(n, b), 1e-5*Cloud(n, b).ts0, rtol=1e-12, hmax=0.05)['T']-Tt
        ba = brentq(g, bc[n]*(1+2e-5), bc[n]*1.02, xtol=1e-12)
        bs = []
        for N in (1000, 2000, 4000):
            # secant in log(b-b0) with b0 moved by the mesh
            x0, x1 = ba*(1+3e-4), ba*(1+6e-4); f0, f1 = Tvol(n, x0, N)-Tt, Tvol(n, x1, N)-Tt
            for it in range(12):
                x2 = x1-f1*(x1-x0)/(f1-f0); x0, f0 = x1, f1; x1 = x2
                try: f1 = Tvol(n, x1, N)-Tt
                except Exception: x1 = 0.5*(x0+x1); f1 = Tvol(n, x1, N)-Tt
                if abs(f1) < 1e-9: break
            bs.append(x1)
        be = bs[-1]+(bs[-1]-bs[-2])/3; store[Tt] = (be, ba)
        print('n=%d T-ts0=%g: b(mesh) = %s -> %.7f ; arc way %.7f ; order %.2f'%(n, Tt, ' '.join('%.7f'%x for x in bs), be, ba, np.log2((bs[0]-bs[1])/(bs[1]-bs[2])))); sys.stdout.flush()
    q = np.exp(-3.0/tauE); v = [(store[14.0][j]-q*store[11.0][j])/(1-q) for j in (0, 1)]
    print('   threshold by the leading exponential law from these two: volume way %.6f, arc way %.6f, arc root at the same centre time %.6f; arc root in the limit 1-tc/ts->0 %.6f'%(v[0], v[1], {1: 8.21533755, 2: 14.29750552}[n], bc[n]))
