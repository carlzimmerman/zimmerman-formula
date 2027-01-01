"""Extras: (a) before the meeting, (b) n=3 b=40 where slices reach p but no light ray leaves it, (c) n=2 b=20: p reached but hidden"""
import numpy as np, sys
from scipy.optimize import brentq
import planeTC as pt
from planeTC import *
from q4_main import setup, solveA, solveB
which = sys.argv[1]
if which == 'a':
    for n in (2, 3):
        cl, Tp, Cp, _ = setup(n, 100.)
        print('n=%d b=100: hung slices with the OPPOSITE flux sign (P<0 at p, along the past light cone of p):'%n)
        for P0 in (-1e-6, -1e-3, -1e-1, -1., -10., -100., -1e4):
            a = famAm(cl, P0); print('    P(r=1e-6b)=%g: T-T_p=%.8f C=%.8f R_b=%.5f Mn=%.6f'%(P0, a['T']-Tp, a.get('C', np.nan), a.get('Rb', np.nan), a.get('Mn', np.nan)))
        for dT in (-10.,):
            T = Tp+dT
            P = -np.exp(brentq(lambda l: famAm(cl, -np.exp(l))['T']-T, -20, 12, xtol=1e-12)); H = famAm(cl, P)
            f = brentq(lambda L: regular(cl, 10**L*cl.ts0, rtol=1e-12, hmax=0.1)['T']-T, -12, -0.2, xtol=1e-13); q = regular(cl, 10**f*cl.ts0, rtol=1e-12, hmax=0.1)
            print('  T-T_p=%g: regular slice C=%.8f (1-tc/ts=%.6g);  slice hung at p from below C=%.8f, P=%.6g'%(dT, q['C'], 10**f, H['C'], P))
            w = H['C']-q['C']
            for lab, C in (('reg-30%', q['C']-0.3*w), ('reg-1%', q['C']-0.01*w), ('reg+1%', q['C']+0.01*w), ('mid', q['C']+0.5*w), ('hung-1%', H['C']-0.01*w), ('hung+1%', H['C']+0.01*w), ('hung+30%', H['C']+0.3*w)): show(cl, T, lab, C)
if which == 'b':
    cl = Cloud(3, 40.); q = regular(cl, 1e-14*cl.ts0, rtol=1e-13, hmax=0.1); q2 = regular(cl, 1e-25*cl.ts0, rtol=1e-13, hmax=0.1)
    Tp = q2['T']; print('n=3 b=40: T_p=%.8f (T_p-ts0=%.8f; at 1e-14: %.8f) C_p=%.8f'%(Tp+cl.ts0, Tp, q['T'], q2['C']))
    for dT in (1., 10.):
        T = Tp+dT; r0 = brentq(lambda r0: famB(cl, r0)['T']-T, 0.05, 30.0, xtol=1e-9); B = famB(cl, r0); CB = B['C']
        print(' T-T_p=%g  B: C_B=%.8f leaves near r=%.5f'%(dT, CB, r0))
        for lab, C in (('B-10', CB-10), ('B-1', CB-1.), ('B-0.1', CB-.1), ('B-1e-3', CB-1e-3), ('B-1e-5', CB-1e-5), ('B-1e-7', CB-1e-7), ('B+1e-7', CB+1e-7), ('B+1e-3', CB+1e-3), ('B+1', CB+1)): show(cl, T, lab, C)
if which == 'c':
    cl = Cloud(2, 20.); q2 = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1); Tp = q2['T']
    print('n=2 b=20 : T_p=%.8f C_p=%.8f N_c=%.5f'%(Tp+cl.ts0, q2['C'], q2['Nc']))
    def okA(P0):
        a = famA(cl, P0); return np.isfinite(a['T']) and a.get('E', -1)-(1.5-a['Rb'])*np.sqrt(a['Rb']**2+a['Rb']+0.75)/a['Rb']**2 > 0
    lo, hi = 0.3, 0.5
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if okA(mid): lo = mid
        else: hi = mid
    print('   largest P(p) of a hung slice that still gets to infinity: %.10f'%lo)
    for P0 in (1e-4, 1e-2, 0.1, 0.3, 0.9*lo, 0.99*lo, lo*(1-1e-4), lo*(1-1e-6), lo*(1-1e-9)):
        a = famA(cl, P0); print('   A: P(p)=%g  T-T_p=%.6f C=%.8f R_b=%.5f code %s'%(P0, a['T']-Tp, a.get('C', np.nan), a.get('Rb', np.nan), a['code']))
