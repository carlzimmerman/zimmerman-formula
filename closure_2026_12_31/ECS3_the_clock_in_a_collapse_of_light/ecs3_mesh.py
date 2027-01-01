"""
ECS3, the second way: the volume of a slice made stationary on a mesh.  No equation is followed along the slice.
The slice is a chain of straight pieces tau(r), tau = r (y + 1), at fixed radii r_i; volume = sum of r^2 sqrt(S) dr with
   S = -V + 2Q p - A p^2,  p = dy/dln r = tau' - (y + 1),
V, Q, A from tables made with the paper's radial equations.  Newton's method, three meshes, extrapolated.
The outer end is a given event on the outermost shell (r = 1, y = y1); the pull there is C = -r^2 n = dVol/dtau_N.
Inner end: free (smooth centre), or held at p (tau = 0 at r = 0).
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from ecs3_lib import *
from ecs3_tables import *


class Metric:
    """V, Q, A and their y-derivatives on the whole line, case A (both = False) or case B"""
    def __init__(s, kap, both, e=E0):
        s.e = e; s.kap = kap; s.both = both
        s.h0 = amount_for(kap, e); s.yt = -1-np.sqrt(1+e*e)
        r1 = region1(s.h0, e, dens=True); s.r1 = r1; s.c = r1['c']
        # region 1: smooth functions of w = sqrt(y - yt)
        d1 = r1['d1']
        da = np.linspace(0, d1, 6001); za = np.linspace(r1['z1'], 26.0, 12001)[1:]
        Ya = r1['a'].sol(da); Yb = r1['b'].sol(za)
        d = np.concatenate((da, e-np.exp(-za))); zm = np.concatenate((e-da, np.exp(-za)))
        Y = np.concatenate((Ya, Yb), axis=1)
        zp = e+d; Hp = np.exp(Y[2]); Hm = np.exp(Y[3])
        l, k, A, Q = alg1(zp*zm, zp, zm, Hp, np.exp(Y[3]-np.log(zm)), Hm, e)
        ep = zp*zp*A/(1+Q)**2; em = zm*zm*A/(1+Q)**2
        SA = 0.5*Hp*(ep-1/ep)+0.5*(Hm*em-np.exp(Y[3]-np.log(em)))
        w = np.sqrt(np.maximum(Y[0]-s.yt, 0.0)); w[0] = 0.0
        keep = np.concatenate(([True], np.diff(w) > 1e-13))
        w = w[keep]; s.w = w
        s.t1 = [CubicSpline(w, q[keep]) for q in (d, A, Q, k, Hp+Hm, SA)]
        # region 2
        if not both:
            t2 = region2A(kap, e); s.width = t2['width']
            sol = t2['sol'].sol
            def f2(y):
                A, Q, L = sol(y-s.c)
                R = rhs2A(y, [A, Q, L], e)
                return A, Q, R[0], R[1]
            s.f2 = f2
        else:
            s.q = q_for(kap, e); sB, s.chi = region2B(s.q, e)
            half = sB.y[5, -1]; s.width = 2*half
            ww = np.linspace(0, sB.t[-1], 20001); YY = sB.sol(ww)
            kp = np.concatenate(([True], np.diff(YY[5]) > 1e-14))
            yy = YY[5][kp]; s.half = half
            spA, spQ, s1, s2 = [CubicSpline(yy, YY[i][kp]) for i in range(4)]
            yl = yy[-1]
            def f2(y):
                u = y-(s.c+half); g = np.sign(u); a = np.minimum(np.abs(u), yl)
                A, Q, L1, L2 = spA(a), np.maximum(spQ(a), -1.0), s1(a), s2(a)
                V, d, z, C1, C2, a1, a2 = streams(A, np.minimum(Q, 1-1e-15), L1, L2, e)
                with np.errstate(all='ignore'):
                    S = 0.5*(np.exp(L1)*z*z*A/(d*np.maximum(1+Q, 1e-13)**2)-C1/a1)-0.5*C2*(a2-1/a2)
                return A, g*Q+(g == 0)*Q, g*A*S, 1-2*A-C1-C2
            s.f2 = f2
        s.yi = s.c+s.width

    def inner(s, y):
        """flat ball and region 1 (y <= c)"""
        V = y*y+2*y; Q = -(y+1); A = np.ones_like(y); dV = 2*y+2; dQ = -np.ones_like(y); dA = np.zeros_like(y)
        m = y > s.yt
        if np.any(m):
            w = np.minimum(np.sqrt(y[m]-s.yt), s.w[-1])
            d, a, q, k, SC, SA = [t(w) for t in s.t1]
            V[m] = s.e**2-d*d; A[m] = a; Q[m] = q; dV[m] = 2*k; dQ[m] = 1-2*a-SC/d; dA[m] = a*SA/d
        return V, Q, A, dV, dQ, dA

    def __call__(s, y):
        y = np.atleast_1d(np.asarray(y, float))
        out = [np.empty_like(y) for _ in range(6)]
        m1 = y <= s.c; m3 = y >= s.yi; m2 = ~m1 & ~m3
        if np.any(m1):
            for o, q in zip(out, s.inner(y[m1].copy())): o[m1] = q
        if np.any(m2):
            A, Q, dA, dQ = s.f2(y[m2]); V = (Q*Q-1)/A
            for o, q in zip(out, (V, Q, A, (2*Q*dQ-V*dA)/A, dQ, dA)): o[m2] = q
        if np.any(m3):
            if not s.both:
                x = y[m3]-s.yi
                res = (x*x+2*x, -(1+x), np.ones_like(x), 2*x+2, -np.ones_like(x), np.zeros_like(x))
            else:
                V, Q, A, dV, dQ, dA = s.inner(2*s.c+s.width-y[m3]); res = (V, -Q, A, -dV, dQ, -dA)
            for o, q in zip(out, res): o[m3] = q
        return out


class Mesh:
    """nodes r; one sample point rm and weight w for every piece (midpoint in the mapping variable, so that the square-root
    behaviour at the sheet of turning is integrated without loss); fr = place of rm inside its piece"""
    def __init__(s, r, rm, w):
        s.r, s.rm, s.w = r, rm, w
        s.dr = np.diff(r); s.fr = (rm-r[:-1])/s.dr


def flow_step(met, m, tau, g, theta):
    """a step uphill for certain: (stiffness + mass/theta) step = g, with the stiffness -d2(vol)/d(slope)2 > 0 (a discrete, implicit
    flow of the slice along its own K)"""
    N = len(tau)-1
    if hasattr(met, 'stiff'): S, k = met.stiff(m, tau)
    else:
        tm = tau[:-1]+m.fr*np.diff(tau); p = np.diff(tau)/m.dr-tm/m.rm
        V, Q, A, *_ = met(tm/m.rm-1)
        S = -V+2*Q*p-A*p*p
        k = m.w*m.rm**2*(A*S+(Q-A*p)**2)/S**1.5/m.dr**2
    ms = m.w*np.sqrt(S)/theta
    ab = np.zeros((3, N+1))
    ab[1, :-1] += k+ms; ab[1, 1:] += k+ms; ab[0, 1:] = -k; ab[2, :-1] = -k
    st = np.zeros(N+1); st[:N] = solve_banded((1, 1), ab[:, :N]*np.array([[1.0]]*3), g[:N])
    return st


def climb_flow(met, m, tau, steps=3000, tol=1e-10):
    """climb by the certain steps alone (free centre); step length doubles when it works, halves when not.  Returns tau, volume, pull
    at the edge, steps, whether the volume ever fell"""
    vol, g = vol_grad(met, m, tau); th = 1.0; fell = False; n = 0
    for it in range(steps):
        st = flow_step(met, m, tau, g, th)
        new = vol_grad(met, m, tau+st)
        if new is None or new[0] < vol-1e-14*abs(vol):
            th *= 0.3
            if th < 1e-12: break
            continue
        gain = new[0]-vol; fell |= gain < -1e-13*abs(vol)
        tau = tau+st; vol, g = new; n += 1; th = min(th*1.6, 1e6)
        if np.max(np.abs(st)/np.maximum(m.r, m.r[1])) < tol and th > 10: break
    return tau, vol, g[-1], n, fell


def mesh_from(N, r_s):
    """from r_s (the sheet where the gas turns, or p's first light cone) outwards; spacing ~ sqrt(r - r_s) at first, then equal ratios"""
    k = np.arcsinh(np.sqrt(1/r_s-1)); q = np.linspace(0, 1, N+1); qm = 0.5*(q[1:]+q[:-1])
    r = r_s*(1+np.sinh(k*q)**2); r[0] = r_s; r[-1] = 1.0
    return Mesh(r, r_s*(1+np.sinh(k*qm)**2), r_s*k*np.sinh(2*k*qm)/N)


def mesh_log(N, r1):
    """0, then equal ratios from r1 to 1"""
    x = np.linspace(np.log(r1), 0.0, N); xm = 0.5*(x[1:]+x[:-1])
    return Mesh(np.concatenate(([0.0], np.exp(x))), np.concatenate(([0.5*r1], np.exp(xm))), np.concatenate(([r1], np.exp(xm)*(x[1]-x[0]))))


def vol_grad(met, m, tau):
    """volume/(4 pi) and its derivative to every tau_i; None if a piece is not spacelike"""
    if hasattr(met, 'vol_grad'): return met.vol_grad(m, tau)
    tm = tau[:-1]+m.fr*np.diff(tau); tp = np.diff(tau)/m.dr; rm = m.rm
    y = tm/rm-1; p = tp-(y+1)
    V, Q, A, dV, dQ, dA = met(y)
    S = -V+2*Q*p-A*p*p
    if np.any(S <= 0) or np.any(~np.isfinite(S)): return None
    sq = np.sqrt(S)
    Lp = m.w*rm**2*(Q-A*p)/sq/m.dr
    Lu = m.w*rm*(-dV+2*dQ*p-dA*p*p-2*Q+2*A*p)/(2*sq)
    g = np.zeros_like(tau)
    g[:-1] += (1-m.fr)*Lu-Lp
    g[1:] += m.fr*Lu+Lp
    return np.sum(m.w*rm**2*sq), g


def climb(met, m, tau, held=False, itmax=120, tol=1e-12, trace=None):
    """damped Newton steps that keep the slice spacelike; free: the volume has to grow"""
    r = m.r; N = len(r)-1
    i0 = 1 if held else 0
    un = np.arange(i0, N)
    res = vol_grad(met, m, tau)
    if res is None: raise RuntimeError('start not spacelike')
    vol, g = res
    sc = np.concatenate((m.dr, m.dr[-1:]))
    last = np.inf
    for it in range(itmax):
        J = np.zeros((3, N+1))
        for col in range(3):
            idx = un[un % 3 == col]
            f = 1e-6
            while True:
                h = np.zeros(N+1); h[idx] = f*sc[idx]
                gp = vol_grad(met, m, tau+h); gm = vol_grad(met, m, tau-h)
                if gp is not None and gm is not None: break
                f *= 1e-2
                if f < 1e-14: raise RuntimeError('no room')
            dg = gp[1]-gm[1]
            for k in (-1, 0, 1):
                row = idx+k; ok = (row >= 0) & (row <= N)
                J[1+k, idx[ok]] = dg[row[ok]]/(2*h[idx[ok]])
        ab = J[:, i0:N].copy(); ab[0, 0] = 0; ab[2, -1] = 0
        st = np.zeros(N+1); st[i0:N] = solve_banded((1, 1), ab, -g[i0:N])
        if np.dot(st, g) < 0 and not held:                                  # not uphill: a plain uphill step instead
            st = np.zeros(N+1); st[i0:N] = g[i0:N]/np.abs(ab[1])
        lam = 1.0; new = None
        while lam > 1e-14:
            new = vol_grad(met, m, tau+lam*st)
            if new is not None and (new[0] > vol-1e-13*abs(vol) or held or lam < 1e-3): break
            lam *= 0.5
        if new is None: break
        tau = tau+lam*st; vol, g = new
        err = np.max(np.abs(st)*lam/np.maximum(r, r[1]))
        if trace is not None: trace.append((it, lam, vol, err))
        if lam == 1.0 and (err < tol or (err < 1e-7 and err > 0.3*last)): break
        last = err
    return tau, vol, g, it


def lean_start(met, r, y1, lean):
    """any spacelike slice: dy/dln r = (Q + g)/A with |g| < 1 chosen at will, from the outer end inwards, straight at the centre"""
    from scipy.integrate import solve_ivp
    def f(x, Y):
        V, Q, A, *_ = met(Y)
        return (Q+lean(np.exp(x)))/A
    x = np.log(r[1:])
    s = solve_ivp(f, (x[-1], x[0]), [y1], t_eval=x[::-1], rtol=1e-7, atol=1e-9, max_step=0.05)
    y = s.y[0][::-1]
    tau = np.concatenate(([0.0], r[1:]*(y+1)))
    # straight at the centre: flat time is tau before p and tau - r yi inside p's first light cone
    tau[0] = tau[1]-(met.yi*r[1] if y[0] >= met.yi else 0.0)
    return tau


def free_slice(met, y1, lean=lambda r: 0.0*r, N0=400, levels=3, rough=2e-4):
    """largest slice with the outer end at the event (r = 1, y = y1) and a free, smooth centre.
    First a rough mesh over everything.  Then: inside the sheet of turning (own time t < 0 at the centre) or inside p's first light
    cone (t > 0) space is flat and empty and the best slice there is the flat one, t = const, so the mesh starts on that sheet, at
    r_s = t/(y_t + 1) or r_s = t, and t itself is moved until the volume is stationary.
    returns extrapolated (C/r^2 at the edge, t at the centre in units r, volume/4 pi), their last change, slice, climb"""
    m = mesh_log(300, rough); r = m.r
    tau = lean_start(met, r, y1, lean); tau[-1] = y1+1
    log = []
    tau, vol, g, it = climb(met, m, tau, trace=log)
    tc = tau[0]; out = []
    for lev in range(levels):
        N = N0*2**lev; q = np.linspace(0, 1, N+1)
        rs = tc/(met.yt+1) if tc < 0 else tc
        m = mesh_from(N, rs)
        keep = [m.r, np.interp(m.r, r, tau) if lev == 0 else CubicSpline(np.linspace(0, 1, len(tau)), tau)(q)]
        def pull(t):
            rs = t/(met.yt+1) if t < 0 else t
            m = mesh_from(N, rs)
            t0 = t if t < 0 else t+rs*met.yi               # tau on the sheet
            ta = keep[1]+(t0-keep[1][0])*(1-q*q); ta[0] = t0; ta[-1] = y1+1
            ta, vol, g, it = climb(met, m, ta, held=True)
            keep[0], keep[1] = m.r, ta
            return g[0], g[-1], vol+rs**3/3
        a, b = tc, tc*(1+1e-4)
        fa = pull(a); fb = pull(b)
        for k in range(20):
            c = b-fb[0]*(b-a)/(fb[0]-fa[0])
            a, fa, b = b, fb, c
            fb = pull(b)
            if abs(b/a-1) < 1e-11 or abs(fb[0]) < 1e-15: break
        tc = b; r, tau = keep
        out.append((fb[1], tc, fb[2]))
    o = np.array(out)
    e1 = o[-2]+(o[-2]-o[-3])/3; e2 = o[-1]+(o[-1]-o[-2])/3
    return e2, np.abs(e2-e1), r, tau, log


def held_slice(met, y1, r1, N0=400, levels=3):
    """largest slice from p (r = 0, tau = 0) to the event (r = 1, y = y1); start: the straight cone"""
    out = []; r = None
    for lev in range(levels):
        m = mesh_log(N0*2**lev, r1); rn = m.r
        tau = rn*(y1+1) if r is None else np.interp(rn, r, tau)
        if r is not None:
            # keep y, not tau, smooth near p
            yy = np.interp(np.log(rn[1:]), np.log(r[1:]), tau_old[1:]/r[1:]); tau = np.concatenate(([0.0], rn[1:]*yy))
        tau[0] = 0.0; tau[-1] = y1+1; r = rn
        tau, vol, g, it = climb(met, m, tau, held=True)
        tau_old = tau
        out.append((g[-1], -g[0], vol))
    o = np.array(out)
    e1 = o[-2]+(o[-2]-o[-3])/3; e2 = o[-1]+(o[-1]-o[-2])/3
    return e2, np.abs(e2-e1), r, tau
