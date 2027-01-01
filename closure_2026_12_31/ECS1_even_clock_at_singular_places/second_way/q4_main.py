"""Q4/Q5: every slice from infinity after the meeting time, n=2 b=100 and n=3 b=100 (arc-length way)"""
import numpy as np, sys
from scipy.optimize import brentq
from families import *
from famB import famB, xstar
def setup(n, b):
    cl = Cloud(n, b)
    q = [regular(cl, 10.0**-k*cl.ts0, rtol=1e-13, hmax=0.1) for k in (13, 15)]
    return cl, q[1]['T'], q[1]['C'], q
def logP(R, chi, v):
    # log of R^2 (sinh - v cosh) for large chi
    if chi < 30: 
        p = R*R*(np.sinh(chi)-v*np.cosh(chi)); return np.log(abs(p)), np.sign(p)
    return 2*np.log(R)+chi-np.log(2.0)+np.log(abs(1-v)), np.sign(1-v)
def solveA(cl, T, r0=None, rtol=1e-12):
    l = brentq(lambda l: famA(cl, np.exp(l), r0=r0, rtol=rtol)['T']-T, -25, 30, xtol=1e-13, rtol=1e-14)
    return np.exp(l), famA(cl, np.exp(l), r0=r0, rtol=rtol)
def solveB(cl, T, eta=1e-6, rtol=1e-12):
    lo = 2e-3*cl.b if cl.n == 2 else 5e-3*cl.b; hi = 0.985*cl.b
    f = lambda r0: famB(cl, r0, eta=eta, rtol=rtol)['T']-T
    if f(hi) < 0: return None
    r0 = brentq(f, lo, hi, xtol=1e-9)
    return r0, famB(cl, r0, eta=eta, rtol=rtol)
if __name__ == '__main__':
    for n, b in ((2, 100.), (3, 100.)):
        cl, Tp, Cp, q = setup(n, b)
        print('==== n=%d b=%g : T_p = %.9f  (from ts(0): %+.9f)  C_p = %.10f   [change between 1-tc/ts=1e-13 and 1e-15: %.1e, %.1e]'%(n, b, Tp+cl.ts0, Tp, Cp, q[1]['T']-q[0]['T'], q[1]['C']-q[0]['C']))
        for dT in (0.01, 0.1, 1., 10., 100., 1000.):
            T = Tp+dT
            P, A = solveA(cl, T); P2, A2 = solveA(cl, T, r0=1e-5*b, rtol=1e-11)
            line = ' dT=%-6g A: C=%.8f (other start/tol: %+.1e) P(r=1e-6b)=%.8g P(r=1e-5b)=%.8g R_b=%.6f Mn=%.9f Mr=%.6f'%(dT, A['C'], A2['C']-A['C'], P, P2, A['Rb'], A['Mn'], A['Mr'])
            print(line)
            Bq = solveB(cl, T)
            if Bq is None: print('          B: leaves in the vacuum part (see late-time lines)'); continue
            r0, B = Bq; r02, B2 = solveB(cl, T, eta=1e-4, rtol=1e-11)
            print('          B: C=%.10f (other eta/tol: %+.1e) leaves near r=%.5f m=%.6g R_b=%.6f  C_B-C_A=%.6g'%(B['C'], B2['C']-B['C'], r0, cl.m(r0), B['Rb'], B['C']-A['C']))
        sys.stdout.flush()
