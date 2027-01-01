"""
ECS3 case C: light falling straight in, m = lambda v for 0 < v < 1, M = lambda afterwards (units: v_0 = 1).
ds^2 = -(1 - 2m/r) dv^2 + 2 dv dr + r^2 dOmega^2.   Slices: see ecs3_radial.py.  Inside the gas they are orbits in (x = v/r, Z).
Volumes are given without the factor 4 pi.
"""
import numpy as np
from ecs3_lib import *
from ecs3_radial import cone_x, ray_x


def nE(f, Z):
    q = 2*np.sqrt(2*Z)
    return (f-2*Z)/q, (f+2*Z)/q


def far_T(v, r, C, M):
    """far time of the even slice with r^2 n = -C that leaves the event (v, r) in the empty outside; also from inside the horizon"""
    def f(u):
        n = -C*u*u; E = np.sqrt(1-2*M*u+C*C*u**4+0j if np.iscomplexobj(C) or np.iscomplexobj(u) else 1-2*M*u+C*C*u**4)
        return (1/(E*(E-n))-1-2*M*u)/(u*u)
    us = 1/r; uc = 1/(1.5*M)
    ed = [0.0]+[uc*2.0**(-k) for k in range(20, 1, -1)]
    lo = [uc*(1-2.0**(-k)) for k in range(1, 46)]
    hi = [uc*(1+2.0**(-k)) for k in range(45, -1, -1)]+[uc*2.0**k for k in range(2, 30)]
    ed = [q for q in ed+lo+[uc]+hi if q < np.real(us)*(1-1e-15)]
    s = 0.0
    for a, b in zip(ed[:-1], ed[1:]): s = s+gl(f, a, b)
    s = s+gl(f, ed[-1], us)
    return v-r-2*M*np.log(r/(2*M))+s


class CaseC:
    def __init__(s, lam, half=1.0):
        s.lam = lam; s.M = lam; s.half = half
        s.xA, s.xB = cone_x(lam), cone_x(lam, True)
        s.ZA, s.ZB = (1-lam*s.xA)/2, (1-lam*s.xB)/2
        s.x1, s.x2 = ray_x(lam) if lam <= 1/16 else (np.nan, np.nan)

    def rhs(s, u, Y):
        """u = ln v;  ln x, ln Z, volume/v^3, then N, W = r N_l, and both with the gas pressure left out"""
        x = np.exp(Y[0]); Z = np.exp(Y[1]); f = 1-2*s.lam*x
        out = [1-x*(f/2+Z), 2*x*(1-s.lam*x-2*Z), -3*Y[2]+np.sqrt(2*Z)/x**2]
        if s.half != 1: out[1] -= 4*(1-s.half)*s.lam*x/(f+2*Z)        # sabotage S1: matter term of the slice's equation cut
        if len(Y) > 3:
            n, E = nE(f, Z); k = x*np.sqrt(2*Z)            # dl/(r du)
            for j, w in ((3, 1.0), (5, 0.5)):
                N, W = Y[j], Y[j+1]
                out += [k*W, k*((6*n*n+w*s.lam/Z)*N-W*E)]
        return out

    def at1(s, Y):
        """r, n, E, C, T where the slice leaves the gas (v = 1)"""
        r = np.exp(-Y[0]); Z = np.exp(Y[1]); n, E = nE(1-2*s.M/r, Z); C = -r*r*n
        return r, n, E, C, far_T(1.0, r, C, s.M)

    def dTds(s, Y):
        """d(T)/d(u) along a family, by a complex step"""
        d = s.rhs(0.0, Y[:3]); h = 1e-30
        return np.imag(s.at1(np.array([Y[0]+1j*h*d[0], Y[1]+1j*h*d[1]]))[4])/h

    def cone_state(s):
        n, E = nE(1-2*s.lam*s.xA, s.ZA)
        r, n, E, C, T = s.at1([np.log(s.xA), np.log(s.ZA)])
        return 2*s.lam*s.xA, n, C, T

    def before(s, U, u0=-36.0, clock=False):
        """smooth centre: meets v = 0 at r = -t_c with Z = 1/2; start at v = e^u0 with -t_c = 1"""
        v = np.exp(u0); Y = [u0-np.log1p(v), np.log(0.5)+2*v*0.5*0, (1.0/3)/v**3]
        if clock: Y += [1.0, 0.0, 1.0, 0.0]
        return ode(s.rhs, u0, U, Y, rtol=1e-12, atol=1e-16, dense=True)


if __name__ == '__main__':
    print('ECS3 case C, before the meeting (time zero: v = 0, the ray that closes on p)')
    for lam in (1/32., 1/20.):
        c = CaseC(lam); mu, n, C, T = c.cone_state(); M = c.M
        s0 = s_light(mu, n*n)
        print('lambda = 1/%.0f: even cone v/r %.8f  depth %.8f  n %.8f  power s %.8f  T_p/M %.8f  C_p/M^2 %.7f' % (1/lam, c.xA, mu, n, s0, T/M, C/M**2))
        print('   other even cone v/r %.6f (depth %.5f);  light leaves p along v/r = %.6f and %.6f' % (c.xB, 2*lam*c.xB, c.x1, c.x2))
        so = c.before(26.0, clock=True); rows = []
        for U in (0.0, 1, 2, 4, 8, 12, 16, 20):
            Y = so.sol(U); r, nn, E, CC, TT = c.at1(Y); tc = np.exp(-U); rate = tc/c.dTds(Y)
            f = lambda u, W: [-W[1]/np.sqrt(1-2*M*u+CC**2*u**4), -6*CC*CC*u*u*W[0]/np.sqrt(1-2*M*u+CC**2*u**4)]
            N = [ode(f, 1/r, 0.0, [Y[j], Y[j+1]*r]).y[0, -1] for j in (3, 5)]
            rows.append((U, tc, rate, 1/N[0], 1/N[1]))
            print('   own time left %.4e M   (T_p - T)/M %.6e   C/M^2 %+.7f   depth at the gas edge %.5f   rate %.8f   clock %.8f   no S %.8f' %
                  (tc/M, (T-TT)/M, CC/M**2, 2*M/r, rate, 1/N[0], 1/N[1]))
        q = np.array(rows); i, j = 4, 6
        sl = lambda k: np.log(q[i, k]/q[j, k])/np.log(q[i, 1]/q[j, 1])
        print('   power from the slices %.8f   from the clock %.8f   formula %.8f   off %.1e   |  no S: %.6f (off %.1f per cent), formula without S %.6f' %
              (sl(2), sl(3), s0, abs(sl(2)/s0-1), sl(4), 100*(sl(4)/sl(2)-1), s_no_pressure(mu, n*n)))
        U = np.linspace(-20, 20, 4001); print('   deepest place on these slices %.5f' % max(2*lam*np.exp(so.sol(u)[0]) for u in U))
