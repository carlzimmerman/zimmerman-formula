"""Volume of every slice that ends at p, same T: which is largest?  V/4pi measured from a common reference in the vacuum."""
import numpy as np, sys
from scipy.integrate import quad
from scipy.optimize import brentq
import planeTC as pt
from planeTC import *
from q4_main import setup, solveA, solveB
from slowman import manifold
def Gref(R):
    # antiderivative of R^2/sqrt(1-2/R)
    s = np.sqrt(R*(R-2.0))
    return s*(2*R*R+5*R+15)/6.0+2.5*np.log(R-1+s)
def Vvac(Rb, C):
    """int_{Rb}^{inf} R^2 (1/E - 1/sqrt f) dR - Gref(Rb)"""
    f = lambda u: (1/np.sqrt(1-2*u+C*C*u**4)-1/np.sqrt(1-2*u))/u**4
    g = lambda u: -C*C/(np.sqrt(1-2*u+C*C*u**4)*np.sqrt(1-2*u)*(np.sqrt(1-2*u+C*C*u**4)+np.sqrt(1-2*u)))
    pts = [1/np.sqrt(abs(C))] if 1/np.sqrt(abs(C)+1e-30) < 1/Rb else None
    a = quad(g, 0, 1/Rb, epsabs=1e-12, epsrel=1e-12, limit=400, points=pts)[0]
    return a-Gref(Rb)
if __name__ == '__main__':
    print('reference check d/dR:', (Gref(50.001)-Gref(49.999))/0.002, 50**2/np.sqrt(1-2/50.))
    for n, dT in [(int(a.split(',')[0]), float(a.split(',')[1])) for a in sys.argv[1:]]:
        cl, Tp, Cp, q = setup(n, 100.); T = Tp+dT
        PA, A = solveA(cl, T); r0, B = solveB(cl, T)
        # B: inner cylinder piece
        r = np.geomspace(1e-3*cl.b, cl.b*(1-1e-10), 1201); M = manifold(cl, r, 5)
        g = cl.dF(r)/(3*cl.F(r))+(2/3)*cl.dts(r)/(M['R']**1.5/(1.5*np.sqrt(cl.F(r))))
        s = CubicSpline(r, M['R']**3*g/M['ch']) if False else None
        from scipy.interpolate import CubicSpline
        inner = float(CubicSpline(r, M['R']**3*g/M['ch']).integrate(r[0], r0))
        VB = B['V']+inner+Vvac(B['Rb'], B['C']); VA = A['V']+Vvac(A['Rb'], A['C'])
        print('n=%d T-T_p=%g: (V_B-V_A)/4pi=%.8f (inner cylinder part of V_B %.3e)'%(n, dT, VB-VA, inner))
        # integral of C_B-C_A over T
        xs, ws = np.polynomial.legendre.leggauss(8); t0 = 0.05*dT
        gap = lambda t: solveB(cl, Tp+t)[1]['C']-solveA(cl, Tp+t)[1]['C']
        I = 0.0
        for a_, b_ in zip(np.geomspace(t0, dT, 3)[:-1], np.geomspace(t0, dT, 3)[1:]):
            for x, w in zip(xs, ws): I += 0.5*(b_-a_)*w*gap(0.5*(a_+b_)+0.5*(b_-a_)*x)
        p = np.log(gap(2*t0)/gap(t0))/np.log(2)
        ts = t0*np.array([0.1, 0.25, 0.5, 0.75, 1.0]); gs = np.array([gap(t) for t in ts]); I += np.sum(0.5*(gs[1:]+gs[:-1])*np.diff(ts))*0+float(np.polyval(np.polyint(np.polyfit(ts, gs/ts**2, 3)*1.0), 0)*0)
        co = np.polyfit(ts, gs/ts**2, 3)[::-1]; I += sum(co[k]*t0**(k+3)/(k+3) for k in range(4))
        print('     int (C_B-C_A) dT from T_p = %.8f  (gap grows as (T-T_p)^%.3f at first)'%(I, p))
        w = B['C']-A['C']; out = []
        for f in (-0.02, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 0.999, 0.99999):
            C = A['C']+f*w; y = to_surface(cl, T, C); Rb = np.exp(y[1]); o = inward_y(cl, y, rlow=3e-2); V = -o[1][8]+Vvac(Rb, C)
            out.append('%.5f:%.6f'%(f, V-VA))
        print('     volume above A for C=C_A+f(C_B-C_A), f:V  ', '  '.join(out), '   [B: %.6f]'%(VB-VA))
        sys.stdout.flush()
