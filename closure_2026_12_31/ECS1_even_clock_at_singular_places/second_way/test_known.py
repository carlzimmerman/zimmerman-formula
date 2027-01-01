"""Tests on things known beforehand: bare (Schwarzschild) hole, flat space."""
import numpy as np, mpmath as mp
import scipy.sparse as sp, scipy.sparse.linalg as spl
from arc import *
from volmax import cells
from families import famA
# 1. bare hole, volume way in falling-shell coordinates, both ends held on an exact K=0 slice R^2 n(R)=-C
class Hole:
    ts = staticmethod(lambda r: (2/3)*r**1.5/np.sqrt(2.0))
    F = staticmethod(lambda r: np.full_like(r, 2.0)); lag = ts
def exact(C, R1, R2, N):
    """t_PG(R) on the slice, by fine quadrature; then resampled at equal steps of the falling-shell label"""
    R = np.linspace(R1, R2, 200001); v2 = 2/R; n = -C/R**2; E = np.sqrt(1-v2+n*n); f = (v2-n*n)/((np.sqrt(v2)*E-n)*E)
    from scipy.interpolate import CubicSpline
    t = CubicSpline(R, f).antiderivative()(R); tau = R**1.5/(1.5*np.sqrt(2)); lab = ((t+tau)*1.5*np.sqrt(2))**(2/3)
    r = np.linspace(lab[0], lab[-1], N+1); d = np.interp(r, lab, t); s = CubicSpline(lab, t); return r, s(r)
for C, R1, R2 in ((1.0, 2.5, 20.0), (1.3005, 1.2, 10.0), (-2.0, 2.2, 15.0)):
    er = []
    for N in (200, 400, 800):
        r, te = exact(C, R1, R2, N); d = te+0.0; d[1:-1] += 1e-3*np.sin(np.linspace(0, 3*np.pi, N+1))[1:-1]*(r[1]-r[0])
        F = Hole.F(r); lag = Hole.lag(r)
        for it in range(30):
            q = cells(None, r, d, F, lag); G = np.zeros(N+1); G[:-1] += .5*q['Lm']-q['LD']; G[1:] += .5*q['Lm']+q['LD']
            H0 = np.zeros(N+1); H0[:-1] += .25*q['Lmm']-q['LmD']+q['LDD']; H0[1:] += .25*q['Lmm']+q['LmD']+q['LDD']; H1 = .25*q['Lmm']-q['LDD']
            M = sp.diags([H1[1:-1], H0[1:-1], H1[1:-1]], [-1, 0, 1], format='csc'); dz = spl.spsolve(M, -G[1:-1]); d[1:-1] += dz
            if np.max(np.abs(dz)) < 1e-13: break
        q = cells(None, r, d, F, lag); th = q['dt']/q['D']; ch = 1/np.sqrt(1-th**2); Rm = np.sqrt((q['Ra']**2+q['Ra']*q['Rb']+q['Rb']**2)/3)
        P = Rm**2*(th*ch-np.sqrt(2/Rm)*ch); er.append((np.max(np.abs(d-te)), np.max(np.abs(P+C))))
    print('bare hole, volume way, C=%g from R=%g to %g: max |t-exact| %s (order %.2f), max |R^2n+C| %s'%(C, R1, R2, ' '.join('%.2e'%e[0] for e in er), np.log2(er[1][0]/er[2][0]), ' '.join('%.2e'%e[1] for e in er)))
# 2. bare hole, arc-length way against high-precision quadrature
mp.mp.dps = 30
def Phi_mp(Rb, C):
    f = lambda R: (2/R-C**2/R**4)/((mp.sqrt(2/R)*mp.sqrt(1-2/R+C**2/R**4)+C/R**2)*mp.sqrt(1-2/R+C**2/R**4))
    g = lambda u: -C/((1-2*u)*mp.sqrt(1-2*u+C**2*u**4))
    R1 = mp.mpf(12); G = 2*mp.sqrt(2*R1)+2*mp.log((mp.sqrt(R1)-mp.sqrt(2))/(mp.sqrt(R1)+mp.sqrt(2)))
    return mp.quad(f, [Rb, mp.mpf('1.45'), mp.mpf('1.5'), mp.mpf('1.55'), 2, 4, R1])+mp.quad(g, [0, mp.mpf(1)/50, 1/R1])-G if Rb < 1.4 else mp.quad(f, [Rb, (Rb+R1)/2, R1])+mp.quad(g, [0, mp.mpf(1)/50, 1/R1])-G
for Rb, C in ((1.2, 1.31), (1.2, 1.2991), (4.0, 0.9), (30.0, 5.0)):
    a = vac_Phi(Rb, C)[0]; b = Phi_mp(mp.mpf(Rb), mp.mpf(C)); 
    sh, E = ext_boost(Rb, C); y = [0.0, np.log(Rb), np.arcsinh(sh), 0, 0, 1, 0, 0, 0]
    o = integ(Cloud(0, 10.), y, 1.0, 1, vac=1, rstop=60.0, rtol=1e-13); R2 = np.exp(o[1][1]); c = o[1][0]+vac_Phi(R2, C)[0]
    print('bare hole, T of the slice (R_b=%g,C=%g): 30-digit quadrature %.13f, fast quadrature %+.1e, followed by arc length %+.1e'%(Rb, C, float(b), a-float(b), c-float(b)))
for C in (0.5, 1.0, 1.29, 1.299):
    sh, E = ext_boost(5.0, C); y = [0.0, np.log(5.0), np.arcsinh(sh), 0, 0, 1, 0, 0, 0]
    o = integ(Cloud(0, 10.), y, 1.0, -1, vac=1, rstop=1e99, throat=1, rtol=1e-13, sigmax=200.)
    rt = np.roots([1, -2, 0, 0, C*C]); rt = rt[np.abs(rt.imag) < 1e-12].real.max()
    print('bare hole, throat for C=%g: followed %.12f, root of R^4-2R^3+C^2 %.12f'%(C, np.exp(o[1][1]), rt))
# limiting e-fold of T(C)
e = [1e-6, 1e-8, 1e-10]; t = [vac_Phi(1.2, CMAX+x)[0] for x in e]
print('bare hole, dT/dln(C-C_max) = %.7f %.7f, known -3sqrt6/4 = %.7f'%((t[1]-t[0])/np.log(e[1]/e[0]), (t[2]-t[1])/np.log(e[2]/e[1]), -3*np.sqrt(6)/4))
# 3. nearly flat: huge cloud, slices hung at p with flux P on scales where v<1e-3
from scipy.special import gamma
K = gamma(0.25)**2/(4*np.sqrt(np.pi)); print('flat space: T-T_p = K sqrt(P), K = Gamma(1/4)^2/(4 sqrt(pi)) = %.9f'%K)
for n, b in ((1, 1e6), (2, 1e6), (2, 1e8), (3, 1e8)):
    cl = Cloud(n, b); q = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1)
    print('   n=%d b=%g:'%(n, b), ' '.join('P=%g: %.6f'%(P, (famA(cl, P, r0=1e-9*b, rtol=1e-13)['T']-q['T'])/np.sqrt(P)) for P in (1e2, 1e4, 1e6)), ' centre lapse %.6f'%q['Nc'])
