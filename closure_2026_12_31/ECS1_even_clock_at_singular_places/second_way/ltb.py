"""
ltb.py : marginally bound dust cloud, density at t=0 ~ 1-(r/b)^n inside b, total mass 1, R=r at t=0.
All times are measured from the first singular moment: del = t - ts(0).  G=c=M=1.
n=0 means the even (homogeneous) ball.
"""
import numpy as np

class Cloud:
    def __init__(s, n, b):
        s.n, s.b = n, float(b)
        s.a = 0.0 if n == 0 else 3.0/(3.0+n)
        s.ts0 = (2.0/3.0)*s.b**1.5*np.sqrt((1.0-s.a)/2.0)
        s.F0 = 2.0/(s.b**3*(1.0-s.a))
        # ts(r) = ts0 (1 + c r^n + ...)
        s.c = 0.0 if n == 0 else 0.5*s.a/s.b**n
        s.tsb = (2.0/3.0)*s.b**1.5/np.sqrt(2.0)
        s.lagb = s.tsb - s.ts0
    def x(s, r):
        return (r/s.b)**s.n if s.n else 0.0*r
    def m(s, r):
        return (r/s.b)**3*(1.0-s.a*s.x(r))/(1.0-s.a)
    def F(s, r):  return 2.0*s.m(r)
    def dF(s, r):
        if s.n == 0: return 6.0*r*r/s.b**3
        return 6.0*r*r*(1.0-s.x(r))/(s.b**3*(1.0-s.a))
    def lag(s, r):
        """ts(r)-ts(0), no cancellation"""
        if s.n == 0: return 0.0*r
        return s.ts0*np.expm1(-0.5*np.log1p(-s.a*s.x(r)))
    def dts(s, r):
        if s.n == 0: return 0.0*r
        ax = s.a*s.x(r)
        return s.ts0*(1.0-ax)**-0.5*s.n*ax/(2.0*r*(1.0-ax))
    def R(s, r, d):
        tau = s.lag(r)-d
        return (1.5*np.sqrt(s.F(r))*tau)**(2.0/3.0)
    def dR(s, r, d):
        """dR/dr at fixed t"""
        tau = s.lag(r)-d
        R = (1.5*np.sqrt(s.F(r))*tau)**(2.0/3.0)
        return R*(s.dF(r)/(3.0*s.F(r)) + (2.0/3.0)*s.dts(r)/tau)

def gPG(R):
    """t_PG - t_S (Carl's fixing of the zero of T), R>2"""
    return 2.0*np.sqrt(2.0*R) + 2.0*np.log((np.sqrt(R)-np.sqrt(2.0))/(np.sqrt(R)+np.sqrt(2.0)))

CMAX = 3.0*np.sqrt(3.0)/4.0

_gx, _gw = np.polynomial.legendre.leggauss(24)
def _gl(f, a, b):
    """integral over many panels [a_i,b_i], vectorised"""
    a = np.atleast_1d(a); b = np.atleast_1d(b)
    h = 0.5*(b-a)[:, None]; c = 0.5*(a+b)[:, None]
    y = c + h*_gx[None, :]
    return np.sum(f(y)*_gw[None, :]*h)

def vac_Phi(Rb, C, R1=None):
    """Vacuum piece from the surface (Rb, t_b) outwards to infinity along the E=dR/ds>0 branch.
    returns Phi with T = t_b + Phi, and dPhi/dC.  n(R) = -C/R^2.
    PG time inside R1, Schwarzschild time outside R1."""
    if R1 is None: R1 = max(8.0, 2.0*Rb)
    def parts(R):
        v = np.sqrt(2.0/R); nR = -C/R**2
        E2 = 1.0-2.0/R+nR*nR
        return v, nR, E2
    def sinh_over_E(R):
        v, nR, E2 = parts(R); E = np.sqrt(E2)
        if C >= 0: return (v*v-nR*nR)/((v*E-nR)*E)
        return (nR+v*E)/((1.0-v*v)*E)
    def dC(R):
        v, nR, E2 = parts(R)
        return -1.0/(R*R*E2**1.5)
    # panels between Rb and R1, graded about the near-minimum of E2
    tot = 0.0; totC = 0.0
    if C > 0 and Rb < 3.0:
        if C < CMAX:
            # outer root R_+ of R^4-2R^3+C^2
            rts = np.roots([1.0, -2.0, 0.0, 0.0, C*C])
            rts = np.sort(rts[np.abs(rts.imag) < 1e-9].real)
            Rp = rts[-1]
            if Rb < Rp: raise ValueError('surface inside the forbidden band')
            # R = Rp + z^2,   E2 = (R-Rp) q(R)
            z0 = np.sqrt(max(Rb-Rp, 0.0)); z1 = np.sqrt(R1-Rp)
            ed = np.concatenate(([0.0], z1*2.0**np.arange(-40, 1)))
            ed = ed[(ed > z0) & (ed < z1)]
            ed = np.concatenate(([z0], ed, [z1]))
            f = lambda z: 2*z*sinh_over_E(Rp+z*z)
            g = lambda z: 2*z*dC(Rp+z*z)
            tot = _gl(f, ed[:-1], ed[1:]); totC = _gl(g, ed[:-1], ed[1:])
        else:
            w = np.sqrt(max((16.0/81.0)*(C*C-27.0/16.0), 1e-32)*9.0/8.0)
            # R = 3/2 + w sinh y
            y0 = np.arcsinh((Rb-1.5)/w); y1 = np.arcsinh((R1-1.5)/w)
            k = int(np.ceil((y1-y0)/0.5))+1
            ed = np.linspace(y0, y1, k)
            # E2 near 3/2 without cancellation: E2 = e0 + (8/9)x^2 + cubic.. ; exact rewrite below
            def E2x(x):
                R = 1.5+x
                # (R^4-2R^3+C^2)/R^4 with R^4-2R^3 = -27/16 + 9/2 x^2 + 4 x^3 + x^4
                return ((C*C-27.0/16.0) + x*x*(4.5+4.0*x+x*x))/R**4
            def f(y):
                x = w*np.sinh(y); R = 1.5+x; v = np.sqrt(2.0/R); nR = -C/R**2; E = np.sqrt(E2x(x))
                return (v*v-nR*nR)/((v*E-nR)*E)*w*np.cosh(y)
            def g(y):
                x = w*np.sinh(y); R = 1.5+x
                return -1.0/(R*R*E2x(x)**1.5)*w*np.cosh(y)
            tot = _gl(f, ed[:-1], ed[1:]); totC = _gl(g, ed[:-1], ed[1:])
    else:
        ed = np.geomspace(Rb, R1, 9)
        tot = _gl(sinh_over_E, ed[:-1], ed[1:]); totC = _gl(dC, ed[:-1], ed[1:])
    # tail in u=1/R with Schwarzschild time
    def tail(u):
        R = 1.0/u
        v, nR, E2 = parts(R)
        return -C/((1.0-2.0*u)*np.sqrt(E2))
    def tailC(u):
        R = 1.0/u; v, nR, E2 = parts(R)
        return -1.0/E2**1.5
    # break points so that large |C| (flux) is resolved: scale R ~ sqrt|C|
    us = 1.0/R1
    ed = us*np.concatenate(([0.0], 2.0**np.arange(-30.0, 1.0)))
    tot += _gl(tail, ed[:-1], ed[1:]) - gPG(R1)
    totC += _gl(tailC, ed[:-1], ed[1:])
    return tot, totC

def ext_boost(Rb, C, signE=1.0):
    """boost angle (relative to the dust) of the vacuum slice at the surface"""
    v = np.sqrt(2.0/Rb); nR = -C/Rb**2
    E2 = 1.0-2.0/Rb+nR*nR
    E = signE*np.sqrt(E2)
    if C >= 0 and E > 0: sh = (v*v-nR*nR)/(v*E-nR)
    else: sh = (nR+v*E)/(1.0-v*v)
    return sh, E
