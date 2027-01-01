"""
ECS3: round clouds of cold matter (ECS1's clouds), my own program.  Used for the known answers K3 and K4 only.
ds^2 = -dt^2 + (R')^2 dr^2 + R^2 dOmega^2, R^{3/2} = 1.5 sqrt(2m) (ts(r) - t); total mass 1; density at t = 0 ~ 1 - (r/b)^n.
Times are counted from the first singular moment, tau = t - ts(0).
Slice: state R and p = R^2 n along the shell label.  n = sh - v ch, E = ch - v sh, v = sqrt(2m/R) (sh, ch: lean against the matter).
   dR/dr = R' E/ch,   dp/dr = -R m' sh.
"""
import numpy as np
from ecs3_lib import ode, vac_T


class Cold:
    def __init__(s, n, b):
        s.n, s.b = n, float(b)
        s.a = 3.0/(3.0+n)
        s.ts0 = (2.0/3.0)*s.b**1.5*np.sqrt((1-s.a)/2)

    def m(s, r):  return (r/s.b)**3*(1-s.a*(r/s.b)**s.n)/(1-s.a)
    def dm(s, r): return 3*r*r*(1-(r/s.b)**s.n)/(s.b**3*(1-s.a))
    def lag(s, r):  return s.ts0*np.expm1(-0.5*np.log1p(-s.a*(r/s.b)**s.n))
    def dlag(s, r):
        ax = s.a*(r/s.b)**s.n
        return s.ts0*(1-ax)**-1.5*s.n*ax/(2*r)

    def slice_(s, delta, half=1.0, rtol=1e-12, r0=None):
        """even slice with a smooth centre at tau = -delta*ts0 (delta may be complex for derivatives).
        returns R, n, tau at the surface r = b"""
        tc = -delta*s.ts0
        if r0 is None:
            r0 = 1e-4*s.b*min(1.0, abs(delta))**(1.0/s.n)
        m0 = s.m(r0); t0 = tc
        R0 = (1.5*np.sqrt(2*m0)*(s.lag(r0)-t0))**(2.0/3.0)

        def rhs(lr, Y):
            r = np.exp(lr); R, p = Y
            m = s.m(r); v = np.sqrt(2*m/R); n = p/R**2
            E = np.sqrt(1-v*v+n*n)
            ch = (E+v*n)/(1-v*v); sh = (n+v*E)/(1-v*v)
            dR = R*s.dm(r)/(3*m)+v*s.dlag(r)
            return [r*dR*E/ch, -r*half*R*s.dm(r)*sh]
        sol = ode(rhs, np.log(r0), np.log(s.b), np.array([R0, 0*R0]), rtol=rtol, atol=1e-30)
        R, p = sol.y[:, -1]
        tau = s.lag(s.b)-(2.0/3.0)*R**1.5/np.sqrt(2.0)
        return R, p/R**2, tau, sol

    def far_time(s, R, n, tau):
        """far clock time; t = 0 of the cloud is zero; t_S = t - g(R), g = 2 sqrt(2R) + 2 ln((sqrt R - sqrt 2)/(sqrt R + sqrt 2))"""
        g = 2*np.sqrt(2*R)+2*np.log((np.sqrt(R)-np.sqrt(2.0))/(np.sqrt(R)+np.sqrt(2.0)))
        return s.ts0+tau-g+vac_T(R, n, 1.0)

    def T(s, delta, **kw):
        R, n, tau, _ = s.slice_(delta, **kw)
        return s.far_time(R, n, tau)

    def rate(s, delta):
        """dt_c/dT from the slices alone, by a complex step in the centre's time"""
        h = 1e-30
        T = s.T(delta+1j*h*1.0)
        return -s.ts0*h/np.imag(T)              # t_c = -delta ts0
