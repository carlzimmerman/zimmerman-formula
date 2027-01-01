"""
ECS3: what lies outside an incoming edge when only ONE outgoing stream is left there.  Used for the smooth core of case A and for the
outer part of case B.  Every outgoing shell keeps its mass m and its energy per angular momentum g from the place where it crossed
the edge; its path is known in closed form up to one quadrature:  (du/dt)^2 = g^2 - u^2 + 2 m u^3,  u = 1/r, t = swept angle.
A slice is followed from label to label (label = place on the edge).
Three forms, by how the shells move:
  'w'      shells that can turn: u = u2 - w^2, w < 0 before the closest approach, > 0 after (no trouble at the turning point);
           the variable followed is x with r = (1 + x^2)/u2, of the same sign as w
  'direct' shells that move outwards at the crossing and after
  'light'  shells with so little angular momentum that they move as radial light (label = retarded time U)
"""
import numpy as np
from scipy.interpolate import CubicSpline
from ecs3_lib import *

GX40, GW40 = np.polynomial.legendre.leggauss(40)


def roots(g, m):
    """u2 (largest u the shell reaches) and u1 < 0 of g^2 - u^2 + 2 m u^3"""
    a = g; b = -g
    for _ in range(60):
        da = (g*g-a*a+2*m*a**3)/(-2*a+6*m*a*a); a -= da
        if abs(da) < 1e-16*abs(a): break
    for _ in range(60):
        db = (g*g-b*b+2*m*b**3)/(-2*b+6*m*b*b); b -= db
        if abs(db) < 1e-16*abs(b): break
    return a, b


class Seg:
    """one stretch of labels"""
    def __init__(s, kind, q, r, t, g, m, rd):
        s.kind = kind; s.a, s.b = min(q[0], q[-1]), max(q[0], q[-1])
        o = np.argsort(q); q, r, t, g, m, rd = [np.asarray(k)[o] for k in (q, r, t, g, m, rd)]
        C = lambda y: CubicSpline(q, y)
        s.lr, s.t, s.lg, s.m = C(np.log(r)), C(t), C(np.log(g)), C(m)
        if kind == 'w':
            w = []
            for ri, gi, mi, rdi in zip(r, g, m, rd):
                u2, u1 = roots(gi, mi); u = 1/ri; w2 = max(u2-u, 0.0)
                w.append(rdi*u/np.sqrt((u2-u1-w2)*(1-2*mi*(u1+2*u2-w2))))
            s.w = C(np.array(w))
        for k in ('lr', 't', 'lg', 'm', 'w'):
            if hasattr(s, k): setattr(s, 'd'+k, getattr(s, k).derivative())

    def at(s, q):
        g = np.exp(s.lg(q)); return float(g), float(s.m(q)), float(g*s.dlg(q)), float(s.dm(q))

    # r <-> the variable followed
    def to_state(s, q, r, outgoing=True):
        if s.kind != 'w': return r
        g, m, _, _ = s.at(q); u2, u1 = roots(g, m); x = np.sqrt(max(r*u2-1, 0.0)); return x if outgoing else -x
    def radius(s, q, x):
        if s.kind != 'w': return x
        g, m, _, _ = s.at(q); u2, u1 = roots(g, m); return (1+x*x)/u2

    def rhs(s, q, Y):
        """Y = (x or r, r^2 n, volume[, N, W, N', W'])"""
        x, p = Y[0], Y[1]
        g, m, dg, dm = s.at(q)
        if s.kind == 'w':
            u2, u1 = roots(g, m)
            d2 = (2*g*dg+2*u2**3*dm)/(2*u2-6*m*u2*u2); d1 = (2*g*dg+2*u1**3*dm)/(2*u1-6*m*u1*u1)
            def H(w):
                P1 = u2-u1-w*w; P2 = 1-2*m*(u1+2*u2-w*w)
                h = 2/np.sqrt(P1*P2)
                return h, -0.5*h*((d2-d1)/P1+(-2*dm*(u1+2*u2-w*w)-2*m*(d1+2*d2))/P2)
            w = np.sqrt(u2)*x/np.sqrt(1+x*x)
            # third root u3: P2 = 2m (u3 - u2 + w^2).  Where the shell lingers near r = 3m the two roots nearly meet; w = k sinh(h) resolves that
            wx = float(s.w(q)); k = np.sqrt(min(1/(2*max(m, 1e-3/u2))-u1-2*u2, 100*u2)); ha, hb = np.arcsinh(wx/k), np.arcsinh(w/k)
            h = 0.5*(hb-ha); hh = 0.5*(hb+ha)+h*GX40
            I = h*np.sum(GW40*H(k*np.sinh(hh))[1]*k*np.cosh(hh))
            Hw = H(w)[0]; wq = (H(wx)[0]*float(s.dw(q))-float(s.dt(q))-I)/Hw
            r = (1+x*x)/u2; u = 1/r; rq = -(d2-2*w*wq)*r*r
            rd = 2*w/(u*Hw)
        elif s.kind == 'direct':
            r = x; u = 1/r; ux = np.exp(-float(s.lr(q))); F = lambda v: g*g-v*v+2*m*v**3
            h = 0.5*(ux-u); v = 0.5*(ux+u)+h*GX40
            I = h*np.sum(GW40*(g*dg+dm*v**3)/F(v)**1.5)
            sF = np.sqrt(F(u))
            uq = sF*(float(s.dt(q))-ux*float(s.dlr(q))/np.sqrt(F(ux))-I)
            rq = -uq*r*r; rd = sF*r
        else:
            r = x
        A = 1-2*m/r; n = p/(r*r); E = np.sqrt(A+n*n)
        if s.kind == 'light':
            dU = float(s.dt(q)); dl = -(E+n)*dU
            out = [E*dl, dm*r/(E+n), r*r*dl]
            if len(Y) > 3:
                # r^2 * 8 pi E = 2 dm/dl * ... : radial light, energy density seen = flux
                sr = 2*abs(out[1]/dl)/r
                src = 6*n*n+sr
        else:
            b = (r*g-rd)/(E-n); ch, sh = 0.5*(b+1/b), 0.5*(b-1/b)
            dl = rq/(r*g*ch)
            if s.kind == 'direct': dx = E*dl
            elif abs(x) > 1: dx = (E*dl+r*d2/u2)*u2/(2*x)
            else: dx = (1+x*x)**1.5/np.sqrt(u2)*(wq+sh*dl/(r*Hw)-0.5*d2/u2*w)
            out = [dx, -(dm/g)*sh, r*r*dl]
            if len(Y) > 3: src = 6*n*n+2*(dm/rq)*ch*ch
        for j, w in ((3, 1.0), (5, 0.5)):
            if len(Y) > j:
                N, W = Y[j], Y[j+1]; Q = 6*n*n+w*(src-6*n*n)
                out += [W/r*dl, (Q*N-W*E)/r*dl]
        return out

    def follow(s, q0, q1, Y, rtol=1e-10, dense=False):
        sc = np.array([1e-15]*3+[1e-14]*(len(Y)-3))
        return ode(s.rhs, q0, q1, Y, rtol=rtol, atol=sc, dense=dense)


class Outside:
    """list of stretches, ordered from the edge's end (inner labels) to the outermost shell; then the empty outside"""
    def __init__(s, segs, ends, M, g_out, r_ref, tS_ref):
        """segs[i] runs from ends[i][0] to ends[i][1] outwards, each in its own label; the outermost shell has t_S = tS_ref at r = r_ref"""
        s.segs, s.ends, s.M, s.g, s.rr, s.tr = segs, ends, M, g_out, r_ref, tS_ref; s.rtol = 1e-10
    def tS(s, r):
        f = lambda x: 1-2*s.M/x
        h = lambda q: np.exp(q)/(f(np.exp(q))*np.sqrt(1-f(np.exp(q))*np.exp(-2*q)/s.g**2))
        return s.tr+graded(h, np.log(s.rr), np.log(r))
    def through(s, i, q, r, p, V=0.0, extra=None, outgoing=True, keep=None):
        """slice that is at label q of stretch i with radius r and r^2 n = p; returns r, n, C, T, volume at the outermost shell"""
        Y = [s.segs[i].to_state(q, r, outgoing), p, V]+(list(extra) if extra is not None else [])
        for j in range(i, len(s.segs)):
            sg = s.segs[j]; a, e = s.ends[j]
            if j == i: a = q
            if a != e:
                so = sg.follow(a, e, Y, rtol=s.rtol, dense=keep is not None); Y = list(so.y[:, -1])
                if keep is not None: keep.append((j, so))
            r = sg.radius(e, Y[0])
            if j+1 < len(s.segs): Y[0] = s.segs[j+1].to_state(s.ends[j+1][0], r, True)
        n = Y[1]/r**2
        return r, n, -Y[1], s.tS(r)+vac_T(r, n, s.M), Y[2], Y[3:]
