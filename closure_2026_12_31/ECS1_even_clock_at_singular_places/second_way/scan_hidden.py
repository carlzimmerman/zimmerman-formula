"""n=2 b=20: p is met at finite T but its first ray does not get out of the hole.  Is there still a continuum of slices ending at p?"""
import numpy as np
from scipy.optimize import brentq
from planeTC import *
cl = Cloud(2, 20.); Tp = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1)['T']
short = {'centre line before p (cone point)': 'c', 'to p, hugging later rays': 'P', 'singular line R=0, shell r>0': 's'}
def fate(T, C):
    s = line(cl, T, C, rtol=1e-11); return 'v' if s is None else short.get(s['kind'], '?')
for dT in (1., 5., 10., 20.):
    T = Tp+dT
    l = brentq(lambda l: (lambda a: (a['T'] if np.isfinite(a['T']) else 1e3)-T)(famA(cl, np.exp(l))), np.log(1e-5), np.log(0.32754817), xtol=1e-14); CA = famA(cl, np.exp(l))['C']
    r0 = brentq(lambda r0: famB(cl, r0)['T']-T, 0.05, 19.0, xtol=1e-9); CB = famB(cl, r0)['C']; w = CB-CA
    print('n=2 b=20 T-T_p=%-3g C_A=%.8f C_B=%.8f  below A: %s  inside: %s  above B: %s'%(dT, CA, CB, ''.join(fate(T, CA-w*10.0**k) for k in (4, 3, 2, 1, 0, -1, -2)), ''.join(fate(T, CA+w*f) for f in (.01, .1, .2, .3, .4, .5, .6, .7, .8, .9, .99)), ''.join(fate(T, CB+w*10.0**k) for k in (-2, -1, 0, 1, 2, 3, 4))), flush=True)
