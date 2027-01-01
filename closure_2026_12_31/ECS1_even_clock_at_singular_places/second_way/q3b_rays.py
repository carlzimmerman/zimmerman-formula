"""Q3b: first outgoing radial light ray from p. dR/dt = 1 - sqrt(2m/R) in the (t,R) plane.
Way 1: rays from the regular centre at t = ts(0) - eps, eps -> 0.   Way 2: start on the ray at p itself (R=del*(...)), r tiny.
Way 3: rays followed backwards from the surface at R=2."""
import numpy as np
from scipy.optimize import brentq
from arc import *
def start_r(cl, R, d):
    # shell label of a point near the centre
    from arc import _l
    if d < 0: g = R/((-d+0.0)/cl.ts0)**(2/3)
    else: g = 1e-3*cl.b
    # robust bracket
    f = lambda lr: 1.5*np.log(R)-np.log(1.5*np.sqrt(cl.F(np.exp(lr)))*(cl.lag(np.exp(lr))-d)) if cl.lag(np.exp(lr)) > d else 1e3
    lo, hi = -80.0, np.log(cl.b)
    return np.exp(brentq(lambda x: f(x), lo, hi, xtol=1e-14))
def first_ray(cl, eps, rtol=1e-12, **kw):
    """ray leaving the regular centre eps before ts(0) (eps in units of ts(0))"""
    e = eps*cl.ts0; R0 = 1e-3*e; d0 = -e+R0*(1+R0/(3*e))     # v ~ (2/3) R/e near the centre
    r0 = start_r(cl, R0, d0)
    kw.setdefault('Rstop', 0.01*R0); return ray(cl, d0, R0, r0, rtol=rtol, **kw)
def from_p(cl, r0, rtol=1e-12, **kw):
    """start on the first ray at shell r0 (leading form): n<3: R=c^(2/3) r^(1+2n/3), del=R ; n=3: self-similar root"""
    if cl.n < 3:
        R0 = cl.c**(2/3)*r0**(1+2*cl.n/3.0); d0 = R0
        # put the point on del=R exactly, label solved
    else:
        beta = cl.c**(1/3)/np.sqrt(cl.F0)
        g = lambda w: 2*beta*(1-w**3)*w-(w**3+2)
        wf = (3*np.sqrt(3)-5)**(1/3)
        if g(wf) < 0: return None
        w = brentq(g, wf, 1-1e-15); z = cl.c**(1/3)*w
        R0 = z*z*r0**3; d0 = cl.ts0*(cl.c-z**3)*r0**3
    r0 = start_r(cl, R0, d0)
    kw.setdefault('Rstop', 0.01*R0); return ray(cl, d0, R0, r0, rtol=rtol, **kw)
def Rexit(n, b, mode, x, rtol=1e-12):
    cl = Cloud(n, b)
    o = first_ray(cl, x, rtol) if mode == 1 else from_p(cl, x*b, rtol)
    if o is None or o[0] != 1: return 0.0, np.nan
    return np.exp(o[1][1]), o[1][0]
if __name__ == '__main__':
    for n, bs in ((1, (10., 20., 30., 50., 100., 1000.)), (2, (20., 30., 50., 100., 1000.)), (3, (40., 55., 56., 60., 100., 1000.))):
        for b in bs:
            print('n=%d b=%g'%(n, b), 'R at exit: from centre eps=1e-6,1e-9,1e-12,1e-15:', ['%.8f'%Rexit(n, b, 1, e)[0] for e in (1e-6, 1e-9, 1e-12, 1e-15)], ' from p r0/b=1e-4,1e-6,1e-8:', ['%.8f'%Rexit(n, b, 2, e)[0] for e in (1e-4, 1e-6, 1e-8)])
