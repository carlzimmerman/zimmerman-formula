"""Volume way against arc-length way: regular-centre slices close to p (Q2), Newton on the discretised volume."""
import numpy as np, sys
from scipy.interpolate import interp1d
import volmax as vm
from arc import *
def chain(cl, kend, N, rs_end):
    """continuation in the centre time down to 1-tc/ts=10^-kend on one mesh, tangent predictor"""
    r = vm.mesh(cl.b, rs_end, N)
    f = 0.9 if cl.b >= 30 else 0.9
    d = np.full(N+1, -f*cl.ts0); C = 5.0 if cl.b >= 30 else 2.0
    d, C, inf = vm.solve(cl, r, d, C, 'd0', -f*cl.ts0)
    tau = f*cl.ts0; end = 10.0**-kend*cl.ts0; fac = 0.7
    while tau > end*(1+1e-12):
        h = 1e-4*tau
        d1 = d.copy(); 
        d1, C1, _ = vm.solve(cl, r, d+h*1.0, C, 'd0', -tau+h)
        tan = (d1-d)/h; tC = (C1-C)/h
        tn = max(tau*fac, end)
        for att in range(12):
            try:
                d2, C2, inf = vm.solve(cl, r, d+tan*(tau-tn), C+tC*(tau-tn), 'd0', -tn)
                if inf['conv']: break
            except Exception: pass
            tn = 0.5*(tn+tau)
        else: raise RuntimeError('continuation stuck at tau/ts0=%g'%(tau/cl.ts0))
        d, C, tau = d2, C2, tn
    return r, d, C, inf
if __name__ == '__main__':
    for n, b, k in ((1, 100., 4), (2, 100., 4), (3, 100., 4), (2, 30., 4), (1, 10., 4), (3, 1000., 3)):
        cl = Cloud(n, b); tau = 10.0**-k*cl.ts0
        rc = (tau/(cl.ts0*cl.c))**(1.0/n)
        q = regular(cl, tau, rtol=1e-13, hmax=0.1); res = []
        for N in (500, 1000, 2000):
            r, d, C, inf = chain(cl, k, N, 0.5*rc)
            h = 1e-3*tau
            dp, Cp, ip = vm.solve(cl, r, d+h, C, 'd0', -tau+h); dm, Cm, im = vm.solve(cl, r, d-h, C, 'd0', -tau-h)
            res.append((C, inf['T'], 2*h/(ip['T']-im['T']), inf['Rb'], inf['conv']))
        ex = lambda j: res[-1][j]+(res[-1][j]-res[-2][j])/3
        print('n=%d b=%g 1-tc/ts=1e-%d: volume way C: %s -> %.9f [arc %.9f]  T-ts0: %s -> %.8f [arc %.8f]  Nc -> %.8f [arc %.8f]  Rb -> %.7f [%.7f] order %.2f conv %s'%(
            n, b, k, ' '.join('%.7f'%x[0] for x in res), ex(0), q['C'], ' '.join('%.6f'%x[1] for x in res), ex(1), q['T'], ex(2), q['Nc'], ex(3), q['Rb'], np.log2((res[0][1]-res[1][1])/(res[1][1]-res[2][1])), all(x[4] for x in res)))
        sys.stdout.flush()
