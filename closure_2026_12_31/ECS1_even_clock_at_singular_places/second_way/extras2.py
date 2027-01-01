"""Extras: lapse along the two families after the meeting; the hidden case n=2 b=20."""
import numpy as np
from q4_main import setup, solveA, solveB
from families import *
from famB import *
from scipy.interpolate import CubicSpline
print('lapse N = cosh(chi) d(del)/dT at fixed shell, N=1 at infinity')
for n in (2, 3):
    cl, Tp, Cp, q = setup(n, 100.)
    print(' n=%d: centre lapse just before the meeting (1-tc/ts=1e-15): %.5f'%(n, q[1]['Nc']))
    for dT in (1., 10.):
        h = 1e-3*dT; prof = []
        for s in (-1, 0, 1):
            P, _ = solveA(cl, Tp+dT+s*h, r0=1e-5*cl.b); o = famA(cl, P, r0=1e-5*cl.b, maxout=200000, hmax=0.05)['out']; prof.append((o[:, 4], o[:, 1], o[:, 3], o[:, 2]))
        rr = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.999])*cl.b
        f = [CubicSpline(np.log(p[0]), p[1]) for p in prof]; ch = np.cosh(CubicSpline(np.log(prof[1][0]), prof[1][2])(np.log(rr)))
        N = ch*(f[2](np.log(rr))-f[0](np.log(rr)))/(2*h)
        print('   A T-T_p=%g: N at r/b=.02,.05,.1,.2,.3,.5,1:'%dT, ' '.join('%.4g'%x for x in N))
        pr = []
        r0 = solveB(cl, Tp+dT)[0]; base = None
        # same launching shell for the three members, amplitude changed
        xs = xstar(cl, r0)
        from scipy.optimize import brentq
        mem = []
        for s in (-1, 0, 1):
            le = brentq(lambda l: famB(cl, r0, eta=np.exp(l), xs=xs)['T']-(Tp+dT+s*h), np.log(1e-9), np.log(1e-3), xtol=1e-12)
            o = famB(cl, r0, eta=np.exp(le), xs=xs, maxout=400000, hmax=0.02)['out']; mem.append((o[:, 4], o[:, 1], o[:, 3]))
        rr = np.array([1.001*r0, 1.02*r0, 1.05*r0, 1.1*r0, 1.3*r0, 2*r0, 0.999*cl.b]); rr = rr[rr < cl.b]
        f = [CubicSpline(p[0], p[1]) for p in mem]; ch = np.cosh(CubicSpline(mem[1][0], mem[1][2])(rr)); N = ch*(f[2](rr)-f[0](rr))/(2*h)
        print('   B T-T_p=%g (leaves near r=%.3f): N at r/r_leave=1.001,1.02,1.05,1.1,1.3,2,(surface):'%(dT, r0), ' '.join('%.4g'%x for x in N))
cl = Cloud(2, 20.); q = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1); Tp = q['T']
print('hidden p: n=2 b=20, T_p=%.8f C_p=%.8f centre lapse %.5f'%(Tp+cl.ts0, q['C'], q['Nc']))
for dT in (1., 5., 10., 20.):
    l = brentq(lambda l: (lambda a: (a['T'] if np.isfinite(a['T']) else 1e3)-Tp-dT)(famA(cl, np.exp(l))), np.log(1e-5), np.log(0.32754817), xtol=1e-14); A = famA(cl, np.exp(l))
    r0 = brentq(lambda r0: famB(cl, r0)['T']-Tp-dT, 0.05, 19.0, xtol=1e-9); B = famB(cl, r0)
    print('   T-T_p=%g: C_A=%.8f (R^2n at p %.6f)  C_B=%.8f'%(dT, A['C'], np.exp(l), B['C']))
