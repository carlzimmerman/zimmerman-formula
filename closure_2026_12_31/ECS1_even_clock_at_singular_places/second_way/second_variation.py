"""Is each stationary slice a true local maximum of the volume (T fixed)? Signs of the pivots of the discrete second variation."""
import numpy as np
import volmax as vm
from vol_check_AB import *
def signature(cl, r, d, C, fixed0=False):
    q = vm.cells(cl, r, d, cl.F(r), cl.lag(r)); N = len(r)-1
    H0 = np.zeros(N+1); H0[:-1] += .25*q['Lmm']-q['LmD']+q['LDD']; H0[1:] += .25*q['Lmm']+q['LmD']+q['LDD']; H1 = .25*q['Lmm']-q['LDD']
    Rb = (1.5*np.sqrt(2.0)*(cl.lag(r)[-1]-d[-1]))**(2/3); sh, E = ext_boost(Rb, C); _, PhiC = vac_Phi(Rb, C); vb = np.sqrt(2/Rb)
    f = lambda R, c: R*R*ext_boost(R, c)[0]
    dfR = (f(Rb*(1+1e-6), C)-f(Rb*(1-1e-6), C))/(2e-6*Rb); hC = 1e-6*max(1, abs(C)); dfC = (f(Rb, C+hC)-f(Rb, C-hC))/(2*hC)
    H0[-1] += dfR*(-vb)+dfC*(-(np.sqrt(1+sh*sh)/E)/PhiC)
    if fixed0: H0, H1 = H0[1:], H1[1:]
    p = H0[0]; pos = int(p > 0)
    for k in range(1, len(H0)):
        p = H0[k]-H1[k-1]**2/p; pos += int(p > 0)
    return pos, len(H0)
for n in (2, 3):
    for dT in (1., 10., 100.):
        cl, Tp, Cp, _ = setup(n, 100.); r0, B = solveB(cl, Tp+dT)
        efr = lambda r: 1.06*np.sqrt(3.0)*cl.m(r)/cl.dts(r); rm = r0
        for k in range(300): rm -= efr(rm)/20
        s0 = 4*efr(r0); w = lambda r: np.minimum(efr(r), efr(r0))+0.12*s0*np.logaddexp(0, (r-r0-3*s0)/s0)
        o = famB(cl, r0, maxout=400000)['out']; r = make_mesh(w, rm, cl.b, 3000); mm = cl.m(r)
        d = np.where(r < o[0, 4], cl.lag(r)-(B['xs']*mm)**1.5/(1.5*np.sqrt(2*mm)), np.interp(r, o[:, 4], o[:, 1]))
        d, C, inf = vm.solve(cl, r, d, B['C'], 'T', Tp+dT, maxit=80)
        print('B n=%d T-T_p=%g: positive directions of the second variation: %d of %d (free inner end)'%((n, dT)+signature(cl, r, d, C)))
# regular slice before the meeting
cl = Cloud(2, 100.)
from vol_check_regular import chain
r, d, C, inf = chain(cl, 3, 1000, 0.5*(1e-3/cl.c)**0.5); print('regular slice n=2 1-tc/ts=1e-3: positive directions %d of %d'%signature(cl, r, d, C))
