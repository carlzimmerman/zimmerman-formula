"""Q4/Q5 final numbers for the two isolated families, with how far each moves under other starts/tolerances, and both meanings of 'rest mass'."""
import numpy as np, sys
from q4_main import setup, solveA, solveB, famA, famB
from slowman import manifold, rest_inner
from arc import *
from families import *
from local_n3 import roots
def expo(cl, P0, r0=1e-9):
    """d ln(R^2 n(R))/d ln R along A very near p"""
    R0, d0, r = ray_point(cl, r0*cl.b); v = np.sqrt(cl.F(r)/R0); chi = chi_from_P(P0/R0**2, v)
    o = integ(cl, [d0, np.log(R0), chi, 0, 0, 0, 0, 0, 0], r, 1, rstop=1e-6*cl.b, rtol=1e-12, maxout=100000)[3]
    l = np.log(o[:, 2]); lp = 2*l+o[:, 3]-np.log(2)+np.log(1-o[:, 5]); i = len(l)//2
    return (lp[i]-lp[1])/(l[i]-l[1]), (lp[-1]-lp[i])/(l[-1]-l[i])
for n, b in ((2, 100.), (3, 100.)):
    cl, Tp, Cp, q = setup(n, b)
    print('=== n=%d b=%g  T_p=%.9f C_p=%.9f'%(n, b, Tp+cl.ts0, Cp))
    rg = np.geomspace(1e-4*b, b*(1-1e-10), 1201); M = manifold(cl, rg, 5)
    for dT in (1., 10., 100., 1000.):
        T = Tp+dT
        P, A = solveA(cl, T, r0=1e-7*b, rtol=1e-13); P2, A2 = solveA(cl, T, r0=1e-5*b, rtol=1e-11)
        # largest boost seen in the matter and the slice's lag behind the first ray at the surface
        R0, d0, r00 = ray_point(cl, 1e-7*b); ro = ray(cl, d0, R0, r00, rtol=1e-12)
        print(' T-T_p=%-5g A: C=%.8f (moves %.0e)  R^2n at r/b=1e-7: %.8g, 1e-5: %.8g  exponents near p %s  shells crossed: %.9f of M, int rho dV=%.6f;  surface met %.4g before the first ray reaches it'%(dT, A['C'], abs(A2['C']-A['C']), P, P2, '%.5f %.5f'%expo(cl, P), A['Mn'], A['Mr'], ro[1][0]-A['tb']))
        if dT < 150:
            r0, B = solveB(cl, T, eta=1e-7, rtol=1e-13); r02, B2 = solveB(cl, T, eta=1e-5, rtol=1e-11)
            Mr = B['Mr']+rest_inner(cl, M, r0); Mn = B['Mn']+float(cl.m(r0))
            i = np.searchsorted(rg, 1e-3*b)
            print('             B: C=%.9f (moves %.0e)  leaves R=1.5m near r=%.4f where m=%.6g; near p (r/b=1e-3) R/m=%.6f R^2n/m^2=%.6f;  shells crossed: %.9f, int rho dV=%.6f'%(B['C'], abs(B2['C']-B['C']), r0, cl.m(r0), M['x'][i], M['P'][i]/cl.m(rg[i])**2, Mn, Mr))
        else:
            print('             B: C=C_max+%s ; whole cloud on the cylinder, int rho dV=%.6f, shells crossed: all'%('exp. small', rest_inner(cl, M, rg[-1])))
        sys.stdout.flush()
    for t in (1e-4, 1e-3, 1e-2, 0.1):
        P, A = solveA(cl, Tp+t)
        print('   start of A: T-T_p=%g  C_p-C=%.6e  (C_p-C)/(T-T_p)=%.6f [regular family before p: -dC/dT=%.6f]'%(t, Cp-A['C'], (Cp-A['C'])/t, -q[1]['dCdT']))
    for r0 in (0.05, 0.1, 0.2, 0.4):
        B = famB(cl, r0); print('   start of B: leaves at r=%g  T-T_p=%.6e  (C_p-C)/(T-T_p)=%.6f'%(r0, B['T']-Tp, (Cp-B['C'])/(B['T']-Tp)))
