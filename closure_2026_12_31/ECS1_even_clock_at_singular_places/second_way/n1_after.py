"""n=1 b=100 after the meeting (not asked): same two edges and a continuum between them?"""
import numpy as np
from scipy.optimize import brentq
import planeTC as pt
from planeTC import *
pt.RLOW = 3e-3   # n=1: the slices turn light-like so fast that following them further in only costs steps
from q4_main import setup
cl = Cloud(1, 100.); q = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1); Tp, Cp = q['T'], q['C']; print('n=1 b=100 T_p=%.9f C_p=%.9f'%(Tp+cl.ts0, Cp))
short = {'centre line before p (cone point)': 'c', 'to p, hugging later rays': 'P', 'singular line R=0, shell r>0': 's'}
def fate(T, C):
    s = line(cl, T, C, rtol=1e-10)
    return 'v' if s is None else short.get(s['kind'], '?')
import sys
for dT in [float(x) for x in sys.argv[1:]]:
    T = Tp+dT; v = []
    for r0 in (1e-5*cl.b, 1e-7*cl.b):
        l = brentq(lambda l: famA(cl, np.exp(l), r0=r0)['T']-T, -15, 14, xtol=1e-13); A = famA(cl, np.exp(l), r0=r0); v.append((np.exp(l), A['C']))
    r0 = brentq(lambda r0: famB(cl, r0)['T']-T, 0.2, 99.0, xtol=1e-9); B = famB(cl, r0); CA, CB = v[1][1], B['C']; w = CB-CA
    print('T-T_p=%-4g C_A=%.8f  R^2n(R) of A at r/b=1e-5, 1e-7: %.6g %.6g  C_B=%.8f (leaves near r=%.3f) ; below A %s inside %s above B %s'%(dT, CA, v[0][0], v[1][0], CB, r0, ''.join(fate(T, CA-w*10.0**k) for k in (3, 1, 0, -1, -2)), ''.join(fate(T, CA+w*g) for g in np.linspace(.02, .98, 9)), ''.join(fate(T, CB+w*10.0**k) for k in (-2, -1, 0, 1, 3))), flush=True)
