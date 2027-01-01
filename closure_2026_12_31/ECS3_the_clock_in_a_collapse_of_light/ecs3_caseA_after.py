"""
ECS3 case A after the meeting: the slice without pull at p, the slice held at p, how many are held, volumes (two ways), climbs.
Also the two ways before the meeting (three slices) and sabotage S1.   argument: nothing, or the shifts to do
"""
import sys, warnings
import numpy as np
from ecs3_lib import *
from ecs3_caseA import CaseA, vac_vol_diff
from ecs3_mesh import *
warnings.filterwarnings('ignore')

TIMES = (0.01, 0.1, 1.0, 10.0, 100.0)


class Shell:
    """the outermost shell seen in the y-chart: y at r/b = X"""
    def __init__(s, met, kap):
        sol = region2A(kap)['sol']; e = met.e
        def f(y, Y):
            A, Q, L = sol.sol(y-met.c); V = (Q*Q-1)/A; d = np.sqrt(e*e-V); z = e+d
            return [A/(1+Q)-1/(d*z)]
        s.met = met
        ev = lambda y, Y: Y[0]-np.log(3e3)
        ev.terminal = True
        s.p = ode(f, met.c, met.yi-1e-5, [0.0], dense=True, rtol=1e-12, events=ev)
    def y(s, X):
        return brentq(lambda q: s.p.sol(q)[0]-np.log(X), s.met.c, s.p.t[-1], xtol=1e-15)


class Family:
    """one family of slices as tables in L: X, n, C, T, dT/dL, volume inside"""
    def __init__(s, c, so, lo=-16.0, hi=46.0, num=6201):
        s.c, s.so = c, so
        s.L = np.linspace(lo, hi, num)
        q = np.array([c.at(so, u) for u in s.L])
        s.X, s.C, s.T, s.dT = [CubicSpline(s.L, q[:, k]) for k in (0, 2, 3, 4)]
        s.one = bool(np.all(np.diff(q[s.L < 18, 3]) < 0))  # far time runs one way along the whole family (to where rounding sets in)
    def find(s, T, lo=-15.5, hi=45.0):
        L = brentq(lambda u: s.T(u)-T, lo, hi, xtol=1e-12)
        for _ in range(3): L -= (s.c.at(s.so, L)[3]-T)/s.dT(L)
        return float(L)


X20, W20 = np.polynomial.legendre.leggauss(20)


def excess(c, F, H, Lh):
    """volume/(4 pi) of the slice without pull minus the held one, without subtracting two large numbers.
    The slices without pull fill the region between them, and their unit normals have no divergence (K = 0), so the flux of these
    normals through the held slice is the volume of the free one:   V_free - V_held = integral over the held slice of (cosh beta - 1),
    beta = angle between the two normals at the same place.  Never negative: a proof as well as a number."""
    M = c.M; fr, hu = F.so, H.so
    def chm1(A, n1, n2):
        E1, E2 = np.sqrt(A+n1*n1), np.sqrt(A+n2*n2)
        sh = (n1*E2-n2*E1)/A                              # sinh beta
        return sh*sh/(1+np.sqrt(1+sh*sh))                 # cosh beta - 1
    top = fr.sol(fr.t[0])[0]
    def f(q):
        out = []
        for L in q:
            Y = hu.sol(L+Lh); X = np.exp(Y[0]); n = Y[1]/X**2
            # inside the gas the normal of the free family depends on X only
            nf = fr.sol(brentq(lambda u: fr.sol(u)[0]-Y[0], fr.t[0], fr.t[-1], xtol=1e-14))[1]/X**2 if Y[0] < top else 0.0
            A, nu, sg, rs, dl, Cm = c.local(X, n)
            out.append(np.exp(3*L)*X**3*dl*chm1(A, n, nf))
        return np.array(out)
    a = max(hu.t[0]-Lh, -30.0)
    ed = np.concatenate((np.linspace(a, -8, 5)[:-1], np.linspace(-8, 0, 9))) if a < -8 else np.linspace(a, 0, 9)
    s = 0.0
    for p, q in zip(ed[:-1], ed[1:]): s += 0.5*(q-p)*np.sum(W20*f(0.5*(p+q)+0.5*(q-p)*X20))
    Xh, nh, Ch, T, _, _ = c.at(hu, Lh)
    guess = [None]
    def g(u):
        r = 1/u; n = -Ch*u*u; A = 1-2*M*u
        th = T-vac_T(r, n, M)
        G = lambda L: F.T(L)-vac_T(r, -F.C(L)*u*u, M)-th
        # the free slice through the same event
        if guess[0] is None:
            L = brentq(G, -15.0, 40.0, xtol=1e-12)
        else:
            x0, x1 = guess[0], guess[0]+1e-3; f0, f1 = G(x0), G(x1)
            for _ in range(30):
                x0, f0, x1 = x1, f1, x1-f1*(x1-x0)/(f1-f0)
                if abs(x1-x0) < 1e-11: break
                f1 = G(x1)
                if f1 == f0: break
            L = x1
        guess[0] = L
        return r**4/np.sqrt(A+n*n)*chm1(A, n, -F.C(L)*u*u)
    ed = np.array([1.0, 0.6, 0.3, 0.15, 0.06, 0.02, 0.0])/Xh
    for p, q in zip(ed[1:], ed[:-1]):
        us = 0.5*(p+q)+0.5*(q-p)*X20
        s += 0.5*(q-p)*np.sum(W20[::-1]*np.array([g(u) for u in us[::-1]]))
    return s


def after(kap, mesh):
    c = CaseA(kap); M = c.M
    cn = c.S.cone()[0]; X0 = np.exp(cn[0]); n0 = cn[1]/X0**2; Tp = c.S.T(X0, n0); Cp = -X0*X0*n0
    fr = c.free(); hu = c.hung()
    print('shift %.2f: C_p/M^2 %.7f   T_p/M %.7f' % (kap, Cp/M**2, Tp/M))
    if mesh:
        met = Metric(kap, False); sh = Shell(met, kap)
    F, H = Family(c, fr), Family(c, hu)
    print('   far time runs one way along the slices without pull: %s, along the held ones: %s' % (F.one, H.one))
    # smallest times: do both join on to the cone?
    for nm, so, fa in (('without pull', fr, F), ('held at p', hu, H)):
        L = fa.find(Tp+1e-6*M)
        print('   %-13s at T_p + 1e-6 M: (C - C_p)/M^2 = %+.2e' % (nm, (c.at(so, L)[2]-Cp)/M**2))
    for dT in TIMES:
        T = Tp+dT*M
        Lf = F.find(T); Lh = H.find(T)
        Xf, nf, Cf, _, _, Vf = c.at(fr, Lf); Xh, nh, Ch, _, _, Vh = c.at(hu, Lh)
        direct = Vf-Vh+vac_vol_diff(Xf, Cf, Xh, Ch, M)
        g = lambda q, L: sum(gl(lambda u: (q.C(u)-Cp)*(-q.dT(u)), a, b) for a, b in zip(np.linspace(L, 45, 41)[:-1], np.linspace(L, 45, 41)[1:]))
        integ = g(F, Lf)-g(H, Lh)
        exc = excess(c, F, H, Lh)
        print('   T_p %+8.2f M  C/M^2: without pull %+.7f, held %+.7f   extra volume of the first (M^3): angle sum %.7e, from C in time %.7e (off %.1e); plain difference of the two sums %.7e' %
              (dT, Cf/M**2, Ch/M**2, exc/M**3, integ/M**3, abs(integ/exc-1), direct/M**3))
        if mesh and dT in (0.1, 1.0, 10.0):
            y1 = sh.y(Xf); tc = np.exp(-Lf)/Xf
            ef, erf, *_ = free_slice(met, y1)
            print('      mesh, without pull: C/M^2 %+.7f (off %.1e), own time at the centre %.8e M (slice: %.8e), volume inside off %.1e' %
                  (ef[0]*Xf**2/M**2, abs(ef[0]*Xf**2/Cf-1), ef[1]*Xf/M, tc*Xf/M, ef[2]*Xf**3/Vf-1))
            y2 = sh.y(Xh); cp = np.exp(-2*Lh)/Xh**2
            eh, erh, *_ = held_slice(met, y2, 0.01*np.sqrt(cp))
            print('      mesh, held at p:    C/M^2 %+.7f (off %.1e), pull at p %.7e M^2 (slice: %.7e), volume inside off %.1e' %
                  (eh[0]*Xh**2/M**2, abs(eh[0]*Xh**2/Ch-1), eh[1]*Xh**2/M**2, cp*Xh**2/M**2, eh[2]*Xh**3/Vh-1))
            # mesh volumes at one far time
            dm = ef[2]*Xf**3-eh[2]*Xh**3+vac_vol_diff(Xf, Cf, Xh, Ch, M)
            print('      extra volume of the slice without pull from the mesh %.7e M^3 (off %.1e)' % (dm/M**3, abs(dm/direct-1)))
    return c, fr, hu, Tp, Cp, F, H


def scan(c, Tp, T, lo, hi, num=241):
    """all slices of far time T, by their C outside: followed inwards; do they pass before p (meet p's last closing ray) or after it?"""
    M = c.M; res = []
    for C in np.linspace(lo, hi, num):
        f = lambda X: c.S.tS(X)+vac_T(X, -C/X**2, M)-T
        # the place on the outermost shell
        a, b = 1.0+1e-9, 1e4
        try:
            X = brentq(f, a, b, xtol=1e-12)
        except ValueError:
            res.append((C, 'x')); continue
        ev = lambda L, Y: Y[0]-1e-9
        ev.terminal = True
        big = lambda L, Y: Y[0]-25.0
        big.terminal = True
        s = ode(c.S.rhs, 0.0, -60.0, [np.log(X), -C], events=[ev, big], rtol=1e-10, atol=1e-12)
        res.append((C, 'before' if len(s.t_events[0]) else 'after'))
    return res


def climbs(c, fr, Tp, dT, met, sh):
    """five rough starts, outer end fixed, centre free"""
    T = Tp+dT*c.M; L = c.find(fr, T, -20, 45); X, n, C, _, _, V = c.at(fr, L)
    y1 = sh.y(X); tc = np.exp(-L)/X
    starts = (('level with r = const', lambda r: 0.0*r), ('leaning forward 0.7', lambda r: 0.7*np.ones_like(r)),
              ('leaning back 0.7', lambda r: -0.7*np.ones_like(r)), ('wavy', lambda r: 0.6*np.sin(6*np.log(r))),
              ('the straight cone through p', None))
    print('   climbs at T_p + %.1f M (slice without pull: own time %.6f M, C/M^2 %.6f, volume %.7f)' % (dT, tc*X/c.M, C/c.M**2, V/c.M**3))
    for nm, lean in starts:
        m = mesh_log(300, 2e-4)
        if lean is None: tau = m.r*(y1+1)
        else: tau = lean_start(met, m.r, y1, lean)
        tau[-1] = y1+1
        v0 = vol_grad(met, m, tau)[0]; t0 = tau[0]
        ta, v, C1, it, fell = climb_flow(met, m, tau)
        print('      %-28s starts at own time %+.4f M with volume %.6f; ends after %3d steps at %+.6f M, C/M^2 %.6f, volume %.7f; volume ever fell: %s' %
              (nm, t0*X/c.M, v0*X**3/c.M**3, it, ta[0]*X/c.M, C1*X*X/c.M**2, v*X**3/c.M**3, fell))


if __name__ == '__main__':
    todo = [float(q) for q in sys.argv[1:]] or [0.5, 0.9, 0.2, 0.05, 0.01]
    print('ECS3 case A after the meeting (volumes without the factor 4 pi)')
    if 0.5 in todo:
        c = CaseA(0.5); ch = CaseA(0.5, half=0.5); met = Metric(0.5, False); sh = Shell(met, 0.5)
        b, bh = c.before(30.0), ch.before(30.0)
        print('before the meeting, two ways, shift 0.50; S1 = matter term halved in the followed slice')
        for L in (1.0, 3.0, 6.0):
            X, n, C, T, dT, V = c.at(b, L); y1 = sh.y(X); tc = np.exp(-c.r1['xH']-L)
            e2, err, *_ = free_slice(met, y1)
            # S1: the sabotaged slice through the same event on the outermost shell
            Ls = brentq(lambda q: np.exp(bh.sol(q)[0])-X, 1e-3, 29) if np.exp(bh.sol(1e-3)[0]) < X < np.exp(bh.sol(29.)[0]) else np.nan
            Cs = -bh.sol(Ls)[1] if np.isfinite(Ls) else np.nan
            print('   L %.0f  C/M^2 followed %.9f, mesh %.9f, off %.1e (mesh\'s own change %.1e);  own time %.8e / %.8e M;  S1: %s' %
                  (L, C/c.M**2, e2[0]*X*X/c.M**2, abs(e2[0]*X*X/C-1), err[0]*X*X/c.M**2, -tc/c.M, e2[1]*X/c.M,
                   'C/M^2 %.6f, parts by %.1e' % (Cs/c.M**2, abs(Cs/(e2[0]*X*X)-1)) if np.isfinite(Cs) else 'no such slice reaches this event at all'))
    for kap in todo:
        c, fr, hu, Tp, Cp, F, H = after(kap, kap == 0.5)
        for dT in (1.0, 10.0):
            T = Tp+dT*c.M
            Ch = c.at(hu, H.find(T))[2]; Cf = c.at(fr, F.find(T))[2]
            lo = min(4*Ch, Ch-20*c.M**2); hi = 20*c.M**2
            r = [q for q in scan(c, Tp, T, lo, hi) if q[1] != 'x']
            ch = [(a[0], b[0]) for a, b in zip(r[:-1], r[1:]) if a[1] != b[1]]
            print('   scan at T_p + %.0f M, %d slices with C/M^2 from %.1f to %.1f: changes between "before p" and "after p": %d, between C/M^2 = %s (held slice: %.4f)' %
                  (dT, len(r), r[0][0]/c.M**2, r[-1][0]/c.M**2, len(ch), ', '.join('%.3f and %.3f' % (a/c.M**2, b/c.M**2) for a, b in ch), Ch/c.M**2))
        if kap == 0.5:
            met = Metric(kap, False); sh = Shell(met, kap)
            climbs(c, fr, Tp, 1.0, met, sh)
