"""
ECS3, case C: light falling straight in (Vaidya), ds^2 = -(1-2m(v)/r) dv^2 + 2 dv dr + r^2 dOmega^2.
Even slices, v as the running variable (it grows along every slice), Z = 1/eta^2, dl/dv = sqrt(2Z):
     dr/dv = f/2 + Z,     dZ/dv = (2Z/r)(1 - m/r - 2Z),     f = 1 - 2m/r
     n = (f-2Z)/(2 sqrt(2Z)),  E = (f+2Z)/(2 sqrt(2Z)).
r and Z are continuous where m jumps (the volume r^2 sqrt(2 r_v - f) has the momentum r^2/sqrt(2Z)).
Before v = 0 space is flat.  A slice with a smooth centre at own time t_c < 0 meets v = 0 at r = -t_c with Z = 1/2.
"""
import numpy as np
from ecs3_lib import ode, rstar, vac_T, gl, CMAX
from scipy.optimize import brentq


class Radial:
    """pieces: list of (v_start, a, b): m = a + b v from v_start on"""
    def __init__(s, pieces):
        s.p = pieces
        s.M = pieces[-1][1]+0.0                       # last piece must be constant

    def rhs(s, a, b, half=1.0):
        def f(v, Y):
            r, Z = Y
            m = a+b*v
            return [0.5-m/r+Z, (2*Z/r)*(1-m/r-2*Z)]
        return f

    def run(s, v0, r0, Z0, vend=None, rtol=1e-12, rstop=None, dense=False):
        """follow an even slice from (v0, r0, Z0); returns list of solution pieces and the last state"""
        out = []
        Y = np.array([r0, Z0]); v = v0
        for i, (vs, a, b) in enumerate(s.p):
            ve = s.p[i+1][0] if i+1 < len(s.p) else vend
            if ve is None: break
            if ve <= v: continue
            evs = []
            e0 = lambda vv, YY: np.real(YY[0])-1e-9
            e0.terminal = True; evs.append(e0)
            if rstop is not None and i+1 == len(s.p):
                e1 = lambda vv, YY: np.real(YY[0])-rstop
                e1.terminal = True; e1.direction = 1; evs.append(e1)
            sol = ode(s.rhs(a, b), v, ve, Y, rtol=rtol, atol=1e-15, events=evs, dense=dense)
            out.append((sol, a, b))
            v = sol.t[-1]; Y = sol.y[:, -1]
            if sol.status == 1: break
        return out, v, Y

    def nE(s, m, r, Z):
        f = 1-2*m/r
        q = 2*np.sqrt(2*Z)
        return (f-2*Z)/q, (f+2*Z)/q

    def far(s, v0, r0, Z0, rtol=1e-12):
        """far time T, pull C = -r^2 n outside everything; None if the slice does not get out"""
        M = s.M
        rs = max(6*M, 1.5*np.real(r0), 1e-3)
        out, v, Y = s.run(v0, r0, Z0, vend=s.p[-1][0]+1e4*(M+abs(r0)), rstop=rs, rtol=rtol)
        r, Z = Y
        if np.real(r) < 2.5*M: return None
        n, E = s.nE(M, r, Z)
        T = v-rstar(r, M) if not np.iscomplexobj(r) else v-(r+2*M*np.log(r/(2*M)-1))
        return T+vac_T(r, n, M), -r*r*n


def cone_x(lam, far_root=False):
    """v/r on the even cone through p: 3 lam x^2 - 2x + 2 = 0"""
    q = np.sqrt(1-6*lam)
    return ((1+q) if far_root else (1-q))/(3*lam)


def ray_x(lam):
    q = np.sqrt(1-16*lam)
    return (1-q)/(4*lam), (1+q)/(4*lam)
