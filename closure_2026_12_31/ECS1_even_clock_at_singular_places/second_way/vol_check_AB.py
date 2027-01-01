"""Volume way for the slices after the meeting:
 B: inner end free (natural condition of the volume functional, no flux put in) at a shell far down the cylinder, T given.
 A: inner end held at p (Dirichlet on the first light ray, with the slice's own tiny lag behind the ray), T given."""
import numpy as np, sys
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicSpline, PchipInterpolator, interp1d
import volmax as vm
from q4_main import *
from families import *
def make_mesh(w, rmin, b, N):
    """nodes with dr proportional to w(r)"""
    x = np.concatenate((np.linspace(rmin, b, 20001),))
    f = 1.0/w(x); c = np.concatenate(([0], np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(x))))
    sp = CubicSpline(x, c); xi = np.linspace(0, c[-1], N+1)
    r = np.interp(xi, c, x)
    for _ in range(4): r = r-(sp(r)-xi)/sp(r, 1)
    r[0] = rmin; r[-1] = b
    return r
def runB(n, b, dT, Ns=(1000, 2000, 4000), depth=28.0):
    cl, Tp, Cp, _ = setup(n, b)
    r0, B = solveB(cl, Tp+dT)
    efr = lambda r: 1.06*np.sqrt(3.0)*cl.m(r)/cl.dts(r)           # shells per e-fold on the cylinder
    rm = r0
    for k in range(int(depth*20)): rm -= efr(rm)/20
    s0 = 4*efr(r0)
    w = lambda r: np.minimum(efr(r), efr(r0)*1.0)+0.12*s0*np.logaddexp(0, (r-r0-3*s0)/s0)
    a = famB(cl, r0, maxout=400000); o = a['out']; ra, da = o[:, 4], o[:, 1]
    out = []
    for N in Ns:
        r = make_mesh(w, rm, cl.b, N)
        x = B['xs']; mm = cl.m(r); guess_c = cl.lag(r)-(x*mm)**1.5/(1.5*np.sqrt(2*mm))
        d = np.where(r < ra[0], guess_c, np.interp(r, ra, da))
        d, C, inf = vm.solve(cl, r, d, B['C'], 'T', Tp+dT, maxit=80)
        Rm, P, sh, v = vm.flux(cl, r, d, inf['q'])
        out.append((C, d, r, inf, P, Rm)); 
    c = [x[0] for x in out]
    k = len(out[-1][2])//3
    i = np.searchsorted(out[-1][2], rm+0.5*(r0-rm))
    print('B n=%d b=%g dT=%g: volume way, inner end FREE at r=%.4f (slice leaves near %.4f): C = %s -> %.8f  [arc %.8f]  order %.2f conv %s | on the cylinder r=%.3f: R/m=%.6f P/m^2=%.6f (-3sqrt3/4=-1.299038)'%(
        n, b, dT, rm, r0, ' '.join('%.7f'%x for x in c), c[-1]+(c[-1]-c[-2])/3, B['C'], np.log2(abs((c[0]-c[1])/(c[1]-c[2]))), all(x[3]['conv'] for x in out), out[-1][2][i], out[-1][5][i]/cl.m(out[-1][2][i]), out[-1][4][i]/cl.m(out[-1][2][i])**2))
    sys.stdout.flush()
def runA(n, b, dT, Ns=(2000, 4000, 8000), depth=0.25):
    cl, Tp, Cp, _ = setup(n, b)
    P0, A = solveA(cl, Tp+dT); a = famA(cl, P0, maxout=400000, hmax=0.02); o = a['out']
    R, r, d, chi, v = o[:, 2], o[:, 4], o[:, 1], o[:, 3], o[:, 5]
    # start where R = depth*sqrt(P)
    P = R*R*(np.sinh(np.minimum(chi, 300))-v*np.cosh(np.minimum(chi, 300)))
    i = np.argmin(np.abs(R/np.sqrt(np.abs(P))-depth)); rm = r[i]
    # the end value: first ray at shell rm, minus lag of the slice behind the ray (computed from the ray alone and P)
    R0, d0, r00 = ray_point(cl, 1e-6*b)
    ro = ray(cl, d0, R0, r00, rstop=rm, rtol=1e-13); dray = ro[1][0]; Rray = np.exp(ro[1][1])
    res = []
    sp = PchipInterpolator(r, d)
    for N in Ns:
        rr = rm*np.exp(np.linspace(0, np.log(cl.b/rm), N+1)); rr[-1] = cl.b
        Pend = P[i]; 
        # lag behind the ray: integrate (1-th)/(1-v) dR-ish for a hugging slice: 1-th ~ R^4 (1-v)^2/(2P^2)...
        lagb = d[i]-dray
        g = sp(rr); g[0] = dray+lagb
        dd, C, inf = vm.solve(cl, rr, g, A['C'], 'T', Tp+dT, inner='fixed', maxit=80)
        res.append((C, inf))
    c = [x[0] for x in res]
    print('A n=%d b=%g dT=%g: volume way, inner end HELD at r=%.4f R=%.5f (slice is %.2e behind the first ray there, R/sqrtP=%.2f): C = %s -> %.7f [arc %.7f] order %.2f conv %s'%(n, b, dT, rm, R[i], lagb, depth, ' '.join('%.6f'%x for x in c), c[-1]+(c[-1]-c[-2])/3, A['C'], np.log2(abs((c[0]-c[1])/(c[1]-c[2]))), all(x[1]['conv'] for x in res)))
    sys.stdout.flush()
if __name__ == '__main__':
    for n in (2, 3):
        for dT in (1., 10., 100.): runB(n, 100., dT)
    for n in (2, 3):
        for dT in (1., 10., 100.):
            try: runA(n, 100., dT)
            except Exception as e: print('A', n, dT, 'failed:', repr(e))
