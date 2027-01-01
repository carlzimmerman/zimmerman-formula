"""Before the meeting: fate of every slice (T,C), T < T_p.  c = cone point on the centre line before p, P = ends at p along a later ray, s = singular line r>0, v = R=0 in vacuum."""
import numpy as np, sys
from scipy.optimize import brentq
from planeTC import *
from q4_main import setup
short = {'centre line before p (cone point)': 'c', 'to p, hugging later rays': 'P', 'singular line R=0, shell r>0': 's'}
def fate(cl, T, C):
    s = line(cl, T, C, rtol=1e-10); return 'v' if s is None else short.get(s['kind'], '?')
for n in (2, 3):
    cl, Tp, Cp, _ = setup(n, 100.)
    for dT in (-1., -10., -100.):
        T = Tp+dT
        P = -np.exp(brentq(lambda l: famAm(cl, -np.exp(l))['T']-T, -20, 16, xtol=1e-12)); H = famAm(cl, P)
        f = brentq(lambda L: regular(cl, 10**L*cl.ts0, rtol=1e-12, hmax=0.1)['T']-T, -12, -0.01, xtol=1e-13); q = regular(cl, 10**f*cl.ts0, rtol=1e-12, hmax=0.1); w = H['C']-q['C']
        print('n=%d T-T_p=%-5g regular slice C=%.8f ; slice hung on p from below C=%.8f (P=%.6g at r=1e-6 b) ; below reg: %s  between: %s  above hung: %s'%(n, dT, q['C'], H['C'], P,
              ''.join(fate(cl, T, q['C']-w*10.0**k) for k in (4, 2, 1, 0, -1, -2, -3)), ''.join(fate(cl, T, q['C']+w*g) for g in np.linspace(.01, .99, 15)), ''.join(fate(cl, T, H['C']+w*10.0**k) for k in (-3, -2, -1, 0, 1, 2, 4)))); sys.stdout.flush()
