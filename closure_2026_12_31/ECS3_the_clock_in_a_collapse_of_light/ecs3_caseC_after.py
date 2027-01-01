"""
ECS3 case C after the meeting.  Inside the gas every slice is an orbit in (x = v/r, Z), and p can be left
   along the far even cone x_B with a finite lean              -> no pull at p (the "slice without pull"),
   along the first light ray x_1, Z -> 0                       -> held at p, one of them at each far time,
   along the later rays, all of which start with x -> x_2      -> held at p, a whole range at each far time;
slices that start on the singular line r = 0, v > 0 are followed too.
Units v_0 = 1; volumes without the factor 4 pi.     argument: inverse of lambda (32 or 20)
"""
import sys, warnings
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from ecs3_lib import *
from ecs3_caseC import *
from ecs3_caseA import vac_vol_diff
from ecs3_mesh import *
warnings.filterwarnings('ignore')
TIMES = (0.01, 0.1, 1.0, 10.0, 100.0)
X20, W20 = np.polynomial.legendre.leggauss(20)


class Orb:
    """one family of slices: position u on the orbit when v = 1;  r, C, T, volume inside as functions of u"""
    def __init__(s, c, Y0, U, grow=None):
        s.c = c; s.so = ode(c.rhs, 0.0, U, Y0, rtol=1e-12, atol=1e-18, dense=True); s.U = U
    def at(s, u):
        Y = s.so.sol(u); r, n, E, C, T = s.c.at1(Y); return r, C, T, Y[2], n
    def build(s, lo, hi, num=5001):
        s.u = np.linspace(lo, hi, num); q = np.array([s.at(a)[:4] for a in s.u])
        s.tT, s.tC = CubicSpline(s.u, q[:, 2]), CubicSpline(s.u, q[:, 1]); s.lo, s.hi = lo, hi
    def find(s, T, lo, hi):
        return brentq(lambda a: s.at(a)[2]-T, lo, hi, xtol=1e-15, rtol=1e-15)


class Free:
    """the slices without pull: they leave the far cone to one side (early times) or to the other (late times); in between, at one
    moment T_B, the slice lies on that cone through the whole gas"""
    def __init__(s, c, U=60.0):
        lam = c.lam; s.c = c
        Y = np.array([np.log(c.xB), np.log(c.ZB)])
        F = lambda Y: np.array(c.rhs(0.0, [Y[0], Y[1], 0.0])[:2])
        h = 1e-6; J = np.array([(F(Y+h*e)-F(Y-h*e))/(2*h) for e in np.eye(2)]).T
        w, v = np.linalg.eig(J); i = np.argmax(w); e = v[:, i]; e = -e*np.sign(e[0]); s.rates = np.sort(w)
        V = np.sqrt(2*c.ZB)/(3*c.xB**2)
        a = Y+1e-9*e; s.p = Orb(c, [a[0], a[1], V], U)
        a = Y-1e-9*e
        q = ode(c.rhs, 0.0, 4.0, [a[0], a[1], V], rtol=1e-12, atol=1e-18, dense=True, events=s.stop())
        s.m = Orb.__new__(Orb); s.m.c = c; s.m.so = q; s.m.U = q.t[-1]
        s.TB = s.p.at(0.0)[2]
        # last place on the late side from which a slice still gets out: there T grows without limit
        lo, hi = 0.0, s.m.U
        for _ in range(70):
            k = 0.5*(lo+hi)
            if s.good(k): lo = k
            else: hi = k
        s.us = lo
        up = np.concatenate((np.linspace(47, 3, 2500), np.linspace(3, 0.3, 1500)[1:]))
        um = s.us-np.exp(np.linspace(np.log(s.us-0.3), np.log(1e-13), 1500)) if s.us > 0.31 else np.array([])
        q = np.array([s.p.at(a)[1:3] for a in up]+[s.m.at(a)[1:3] for a in um])
        # does far time run one way along the whole family?  places closer than 1e-12 to the end of the late side are rounding
        ok = np.concatenate((np.full(len(up), True), s.us-um > 1e-12)) & np.isfinite(q[:, 1])
        s.Tp = c.cone_state()[3]; z = q[ok, 1]; z = z[z-s.Tp > 1e-9*c.M]
        s.one = bool(np.all(np.diff(z) > 0)); s.one_to = z.max()
        q = q[np.isfinite(q[:, 1])]
        t = np.log(np.maximum(q[:, 1]-s.Tp, 1e-300)); k = np.concatenate(([True], np.diff(np.maximum.accumulate(t)) > 1e-9)); k &= t > np.log(1e-9*c.M)
        s.CT = CubicSpline(t[k], q[k, 0]); s.tlim = (t[k][0], t[k][-1])
    def stop(s):
        e = lambda u, Y: Y[0]-8.0
        e.terminal = True
        return e
    def good(s, u):
        q = s.m.at(u); return np.isfinite(q[2]) and q[1] > CMAX*s.c.M**2*(1+1e-15)
    def at_T(s, T):
        """r, C, T, volume inside, n at far time T; also which side and where"""
        if T < s.TB: o, u = s.p, s.p.find(T, 0.0, 47.0)
        else: o, u = s.m, s.m.find(T, 0.0, s.us)
        return o.at(u)+(o, u)
    def C_of(s, T):
        return float(s.CT(np.log(T-s.Tp)))
    def integral(s, T, Cp):
        """time integral of C - C_p from the meeting to T"""
        I = lambda o, a, b, P: sum(gl(lambda q: np.array([(o.at(k)[1]-Cp)*s.c.dTds(o.so.sol(k)) for k in q]), x, y) for x, y in zip(P[:-1], P[1:]))
        o, u = s.at_T(T)[5:]
        if o is s.p: return -I(s.p, u, 47.0, np.linspace(u, 47.0, 80))
        P = s.us-np.exp(np.linspace(np.log(s.us), np.log(max(s.us-u, 1e-16)), 90)); P[0] = 0.0; P[-1] = u
        return -I(s.p, 0.0, 47.0, np.linspace(0.0, 47.0, 80))+I(s.m, 0.0, u, P)


def first_ray(c, U=60.0):
    gam = 2*c.x1*(1-c.lam*c.x1); Z = 1e-13
    return Orb(c, [np.log(c.x1), np.log(Z), np.sqrt(2*Z)/c.x1**2/(3+gam/2)], U)


def inward(c, T, C, umin=-60.0):
    """slice (T, C) followed inwards from outside: where does it end; a radius ro outside which it is a plain outside slice; volume inside ro"""
    M = c.M
    if abs(C) > CMAX*M*M*(1+1e-9):
        f = lambda lr: far_T(1.0, np.exp(lr), C, M)-T
        a, b = np.log(1e-7*M), np.log(1e5)
        if f(a) < 0: return 'line', np.nan, np.nan, None          # already on r = 0 outside the gas
        ro = r1 = np.exp(brentq(f, a, b, xtol=1e-15)); V0 = 0.0
        n = -C/r1**2; E = np.sqrt(1-2*M/r1+n*n); Z = (E-n)**2/2
    else:
        # the slice has a narrowest place near r = 3M/2: follow it in v, which runs through it
        ro = 1.0; n = -C/ro**2; E = np.sqrt(1-2*M/ro+n*n); v0 = T-far_T(0.0, ro, C, M)
        e0 = lambda v, Y: Y[0]-1e-3*M
        e0.terminal = True
        q = ode(lambda v, Y: [0.5-M/Y[0]+Y[1], (2*Y[1]/Y[0])*(1-M/Y[0]-2*Y[1]), Y[0]**2*np.sqrt(2*Y[1])], v0, 1.0, [ro, (E-n)**2/2, 0.0], rtol=1e-12, atol=1e-15, events=e0)
        if q.status == 1: return 'line', np.nan, np.nan, None
        r1, Z, V0 = q.y[:, -1]; V0 = -V0
    g = lambda u, Y: c.rhs(u, [Y[0], Y[1], 0.0])[:2]+[np.exp(3*u)*np.sqrt(2*np.exp(Y[1]))/np.exp(2*Y[0])]
    e1 = lambda u, Y: max(Y[0]-np.log(10*c.xB), Y[1]-np.log(1e5))          # falling on to r = 0 at v > 0 (Z ~ r^-4 there)
    e2 = lambda u, Y: Y[0]+5.0
    e3 = lambda u, Y: (Y[1]+60.0) if abs(Y[0]-np.log(c.x2)) < 1e-3 or abs(Y[0]-np.log(c.x1)) < 1e-3 else 1.0
    for q in (e1, e2, e3): q.terminal = True
    s = ode(g, 0.0, umin, [-np.log(r1), np.log(Z), 0.0], events=[e1, e2, e3], rtol=1e-11, atol=1e-13, dense=True)
    k = 'line' if len(s.t_events[0]) else 'before' if len(s.t_events[1]) else 'held'
    V = V0-s.y[2, -1]
    if k == 'line':                                           # the last bit, r^2 dr/E with E = C_e/r^2
        r = np.exp(s.t[-1]-s.y[0, -1]); nn = nE(1-2*c.lam*np.exp(s.y[0, -1]), np.exp(s.y[1, -1]))[0]; V += r**3/(5*abs(nn))
    return k, ro, V, s


def ang(r):
    return (r-1)**2/(2*r)


def excess(c, F, hu, uh):
    """V(no pull) - V(held) as the integral over the held slice of (cosh beta - 1); beta from ln(Z_held/Z_free)/2 at the same place"""
    M = c.M
    X = lambda a: F.p.so.sol(a)[0]
    Zf = lambda lx: np.exp(F.p.so.sol(brentq(lambda a: X(a)-lx, 0.0, F.p.U, xtol=1e-14))[1])
    s = 0.0
    ed = np.linspace(max(-uh, -14.0), 0.0, 15)
    for p, q in zip(ed[:-1], ed[1:]):
        for t, w in zip(0.5*(p+q)+0.5*(q-p)*X20, 0.5*(q-p)*W20):
            Y = hu.so.sol(uh+t); Z = np.exp(Y[1])
            s += w*np.exp(3*t)*np.sqrt(2*Z)/np.exp(2*Y[0])*ang(np.sqrt(Z/Zf(Y[0])))
    r1, Ch, T, V, n1 = hu.at(uh)
    ed = np.array([1.0, 0.8, 0.5, 0.3, 0.15, 0.06, 0.02, 0.0])/r1
    for p, q in zip(ed[1:], ed[:-1]):
        for x, w in zip(0.5*(p+q)+0.5*(q-p)*X20, 0.5*(q-p)*W20):
            r = 1/x; v = T-far_T(0.0, r, Ch, M)
            # the slice without pull through the same event: a little earlier than T; once the table ends its C is the hole's last one
            CT = lambda t: float(F.CT(t)) if t < F.tlim[1] else CMAX*M*M
            G = lambda t: far_T(v, r, CT(t), M)-F.Tp-np.exp(t)
            Cf = CT(brentq(G, F.tlim[0], np.log(T-F.Tp)+1e-6, xtol=1e-13))
            eh = np.sqrt(1-2*M*x+Ch**2*x**4); ef = np.sqrt(1-2*M*x+Cf**2*x**4)
            s += w*r**4/eh*ang((eh+Ch*x*x)/(ef+Cf*x*x))
    return s


class MetricC:
    """mesh in r with v(r) as the unknown: volume density r^2 sqrt(2 v' - f v'^2)"""
    def __init__(s, lam, rs): s.lam, s.rs = lam, rs              # rs: size of the mesh's unit
    def parts(s, m, v):
        r = m.rm*s.rs; vm = v[:-1]+m.fr*np.diff(v); p = np.diff(v)/(m.dr*s.rs)
        mm = s.lam*np.clip(vm, 0, 1); md = np.where((vm > 0) & (vm < 1), s.lam, 0.0)
        return r, vm, p, 1-2*mm/r, md, m.w*s.rs, m.dr*s.rs
    def vol_grad(s, m, v):
        r, vm, p, f, md, w, dr = s.parts(m, v); S = 2*p-f*p*p
        if np.any(S <= 0) or np.any(~np.isfinite(S)) or np.any(p <= 0): return None
        sq = np.sqrt(S); Lp = w*r*r*(1-f*p)/sq/dr; Lu = w*r*md*p*p/sq
        g = np.zeros_like(v); g[:-1] += (1-m.fr)*Lu-Lp; g[1:] += m.fr*Lu+Lp
        return np.sum(w*r*r*sq), g
    def stiff(s, m, v):
        r, vm, p, f, md, w, dr = s.parts(m, v); S = 2*p-f*p*p
        return S, w*r*r/S**1.5/dr**2


def mesh_C(c, r1, start, held=None, N0=800, rmin=1e-5, levels=3):
    """outer end at the event v = 1, r = r1.  held = None: inner end free; else slices start at r = rmin r1 on the ray v = held r"""
    met = MetricC(c.lam, r1); out = []; v = None
    for lev in range(levels):
        N = N0*2**lev
        m = mesh_log(N, rmin)
        if held is not None:
            x = np.linspace(np.log(rmin), 0, N+1); xm = 0.5*(x[1:]+x[:-1]); m = Mesh(np.exp(x), np.exp(xm), np.exp(xm)*(x[1]-x[0])); m.r[-1] = 1.0
        vn = start(m.r*r1) if v is None else np.interp(m.r, r, v)
        vn[-1] = 1.0
        if held is not None: vn[0] = held*rmin*r1
        r = m.r
        if held is None: v, vol, C, it, fell = climb_flow(met, m, vn)
        else: v, vol, g, it = climb(met, m, vn, held=True); C = g[-1]
        if held is None:
            try: v, vol, g, it = climb(met, m, v, itmax=30); C = g[-1]
            except Exception: pass
        out.append((C, v[0], vol))
    o = np.array(out); e1, e2 = [o[k]+(o[k]-o[k-1])/3 for k in (-2, -1)]
    return e2, np.abs(e2-e1), m, v


def mesh_centre_C(c, r1, tc, N0=400, levels=3):
    """smooth centre before p: flat inside v = 0, mesh from there (r_s = -t_c) to the event (v = 1, r = r1); t_c moved until the volume is stationary"""
    met = MetricC(c.lam, r1); out = []; prev = None
    for lev in range(levels):
        N = N0*2**lev; q = np.linspace(0, 1, N+1)
        if prev is None:
            m = mesh_from(N, -tc/r1); keep = [(m.r-m.r[0])/(1-m.r[0])]
        else: keep = [CubicSpline(np.linspace(0, 1, len(prev)), prev)(q)]
        def pull(t):
            m = mesh_from(N, -t/r1); v = keep[0].copy(); v[0], v[-1] = 0.0, 1.0
            v, vol, g, it = climb(met, m, v, held=True); keep[0] = v
            return g[0], g[-1], vol+(-t)**3/3
        a, b = tc, tc*(1+1e-4); fa, fb = pull(a), pull(b)
        for k in range(20):
            a, fa, b = b, fb, b-fb[0]*(b-a)/(fb[0]-fa[0]); fb = pull(b)
            if abs(b/a-1) < 1e-11: break
        tc = b; prev = keep[0]; out.append((fb[1], tc, fb[2]))
    o = np.array(out); e1, e2 = [o[k]+(o[k]-o[k-1])/3 for k in (-2, -1)]
    return e2, np.abs(e2-e1)


if __name__ == '__main__':
    inv = float(sys.argv[1]) if len(sys.argv) > 1 else 32.0
    c = CaseC(1/inv); M = c.M; mu, n, Cp, Tp = c.cone_state(); main = inv == 32.0
    print('ECS3 case C, lambda = 1/%.0f:  T_p/M %.8f  C_p/M^2 %.7f' % (inv, Tp/M, Cp/M**2))
    if main:
        print('two ways before the meeting (mesh: outer end at the event where the slice leaves the gas); S1 = matter term halved in the followed slice')
        so = c.before(26.0); sh = CaseC(1/inv, half=0.5).before(26.0)
        for U in (1.0, 3.0, 6.0):
            r1, nn, E, C, T = c.at1(so.sol(U)); tc = -np.exp(-U)
            e2, er = mesh_centre_C(c, r1, 0.9*tc)
            g = lambda q: -sh.sol(q)[0]-np.log(r1)          # S1: the sabotaged slice through the same event on the edge of the gas
            if g(-5.0)*g(26.0) < 0:
                us = brentq(g, -5.0, 26.0, xtol=1e-13); Cs = c.at1(sh.sol(us))[3]; t1 = 'C/M^2 %.6f, parts by %.1e' % (Cs/M**2, abs(Cs/e2[0]-1))
            else: t1 = 'no such slice reaches this event at all'
            print('   own time %+.5e M: C/M^2 followed %.9f, mesh %.9f, off %.1e (mesh\'s own change %.1e); own time from the mesh %+.5e M; volume inside off %.1e;  S1: %s' %
                  (tc/M, C/M**2, e2[0]/M**2, abs(e2[0]/C-1), er[0]/M**2, e2[1]/M, e2[2]/so.sol(U)[2]-1, t1))
    F = Free(c); hu = first_ray(c)
    print('rates at the far even cone (one in, one out): %.5f, %.5f;  the slice that lies on that cone through the whole gas: T_p %+.4f M' % (F.rates[0], F.rates[1], (F.TB-Tp)/M))
    th = np.array([hu.at(a)[2] for a in np.linspace(20, 1e-3, 2000)])
    print('   far time runs one way along the slices without pull: %s (followed to T_p %+.0f M; from there on they are the hole\'s last slice to 12 digits), along those held on the first ray: %s' %
          (F.one, (F.one_to-Tp)/M, bool(np.all(np.diff(th[th-Tp > 1e-9*M]) > 0))))
    print('   without pull  at T_p + 1e-6 M: (C - C_p)/M^2 = %+.2e' % ((F.at_T(Tp+1e-6*M)[1]-Cp)/M**2))
    print('   first ray     at T_p + 1e-6 M: (C - C_p)/M^2 = %+.2e' % ((hu.at(hu.find(Tp+1e-6*M, 0.0, 40.0))[1]-Cp)/M**2))
    def integral_h(u):
        ed = np.linspace(u, 47.0, 60)
        g = lambda q: np.array([(hu.at(a)[1]-Cp)*(-c.dTds(hu.so.sol(a))) for a in q])
        return sum(gl(g, p, q) for p, q in zip(ed[:-1], ed[1:]))
    for dT in TIMES:
        T = Tp+dT*M; uh = hu.find(T, 0.0, 47.0); rh, Ch, _, Vh, _ = hu.at(uh)
        if dT <= 45:
            rf, Cf, _, Vf, _, _, _ = F.at_T(T)
            direct = Vf-Vh+vac_vol_diff(rf, Cf, rh, Ch, M)
            integ = F.integral(T, Cp)-integral_h(uh); ex = excess(c, F, hu, uh)
            print('   T_p %+7.2f M  C/M^2: without pull %+.7f, held on the first ray %+.7f   extra volume of the first (M^3): angle sum %.7e, from C in time %.7e (off %.1e), plain difference %.7e' %
                  (dT, Cf/M**2, Ch/M**2, ex/M**3, integ/M**3, abs(integ/ex-1), direct/M**3))
        else:
            # so late that the slice without pull is the hole's last slice to all digits: C = 3 sqrt3/4 M^2, volume grows evenly
            T1 = Tp+30*M; integ = F.integral(T1, Cp)+(CMAX*M*M-Cp)*(T-T1)-integral_h(uh); ex = excess(c, F, hu, uh)
            print('   T_p %+7.2f M  C/M^2: without pull %+.7f (the hole\'s last slice), held on the first ray %+.7f   extra volume of the first (M^3): angle sum %.7e, from C in time %.7e (off %.1e)' % (dT, CMAX, Ch/M**2, ex/M**3, integ/M**3, abs(integ/ex-1)))
    # the range
    for dT in (1.0, 10.0):
        T = Tp+dT*M; rf, Cf, _, Vf, _, _, _ = F.at_T(T); uh = hu.find(T, 0.0, 47.0); rh, Ch, _, Vh, _ = hu.at(uh)
        w = Cf-Ch
        grid = np.concatenate((np.linspace(Ch-3*w, Ch-1e-3*w, 20), np.linspace(Ch+1e-3*w, Cf-1e-3*w, 41), np.linspace(Cf+1e-3*w, Cf+3*w, 20)))
        kinds = [inward(c, T, C)[0] for C in grid]
        seq = [kinds[0]]
        for k in kinds: seq += [k] if k != seq[-1] else []
        def edge(lo, hi, k):
            for _ in range(45):
                m_ = 0.5*(lo+hi)
                if inward(c, T, m_)[0] == k: lo = m_
                else: hi = m_
            return 0.5*(lo+hi)
        print('   T_p %+.0f M, %d slices by their C outside: going up in C they end, in order: %s' % (dT, len(grid), ' | '.join(seq)))
        e1 = edge(Ch-w, 0.5*(Ch+Cf), 'before'); e2 = edge(0.5*(Ch+Cf), Cf+w, 'held')
        print('      edges found by halving: C/M^2 = %.7f and %.7f;  first ray %.7f, without pull %.7f' % (e1/M**2, e2/M**2, Ch/M**2, Cf/M**2))
        rows = []
        for fq in (0.001, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97, 0.995):
            C = Ch+fq*w; k, r1, V, so = inward(c, T, C)
            rows.append((fq, V-Vf+vac_vol_diff(r1, C, rf, Cf, M)))
        print('      volume minus that of the slice without pull (M^3), from the first ray to it: %.6e' % ((Vh-Vf+vac_vol_diff(rh, Ch, rf, Cf, M))/M**3)+''.join(', %.6e' % (q[1]/M**3) for q in rows)+', 0')
        mono = all(b[1] > a[1] for a, b in zip(rows[:-1], rows[1:])) and rows[-1][1] < 0
        print('      grows all the way towards the slice without pull: %s' % mono)
        ln = []
        for fq in (0.001, 0.01, 0.05, 0.2, 0.5, 1.0, 2.0):
            C = Cf+fq*w; k, r1, V, so = inward(c, T, C)
            if k == 'line' and so is not None: ln.append((fq, (V-Vf+vac_vol_diff(r1, C, rf, Cf, M))/M**3, np.exp(so.t[-1])/M))
        print('      slices that start on the singular line instead, volume minus that of the slice without pull (M^3) [v/M where they start]: '+', '.join('%.4e [%.3f]' % q[1:] for q in ln))
    if main:
        T = Tp+1.0*M; rf, Cf, _, Vf, _, _, _ = F.at_T(T); uh = hu.find(T, 0.0, 47.0); rh, Ch, _, Vh, _ = hu.at(uh)
        print('   mesh and climbs at T_p + 1 M, inner end free to go anywhere (centre, p, singular line)')
        from scipy.integrate import solve_ivp
        def rough(Zr):
            """any spacelike slice through the outer event: dv/dr = 1/(f/2 + Z) with Z > 0 chosen at will"""
            def st(r):
                f = lambda x, v: np.exp(x)/max(0.5-c.lam*min(max(v[0], 0.0), 1.0)/np.exp(x)+Zr(np.exp(x)/rf), 1e-3)
                x = np.log(r[1:]); q = solve_ivp(f, (x[-1], x[0]), [1.0], t_eval=x[::-1], rtol=1e-8, atol=1e-10, max_step=0.05).y[0][::-1]
                return np.concatenate(([q[0]-(q[1]-q[0])/(r[2]-r[1])*r[1]], q))
            return st
        for nm, st, rmin in (('straight from p', lambda r: r/rf, 1e-5), ('level (Z = 0.5)', rough(lambda r: 0.5), 1e-4), ('leaning back (Z = 2)', rough(lambda r: 2.0), 1e-4),
                       ('wavy', rough(lambda r: 0.5*np.exp(0.8*np.sin(4*np.log(r)))), 1e-4), ('from the singular line', lambda r: 0.5+0.5*r/rf, 5e-3)):
            met = MetricC(c.lam, rf); m = mesh_log(800, rmin); v0 = st(m.r*rf); v0[-1] = 1.0
            q0 = met.vol_grad(m, v0)
            if q0 is None: print('      %-26s not spacelike, left out' % nm); continue
            v, vol, C, it, fell = climb_flow(met, m, v0, steps=8000)
            print('      %-26s inner end at v = %+.4f M, volume %.6f, ends after %4d steps at v = %+.2e M, C/M^2 %.6f, volume %.6f (slice without pull: C/M^2 %.6f, volume %.6f); ever fell: %s' %
                  (nm, v0[0]/M, q0[0]/M**3, it, v[0]/M, C/M**2, vol/M**3, Cf/M**2, Vf/M**3, fell))
        met = MetricC(c.lam, rf); g2 = []
        for N in (800, 1600):
            m = mesh_log(N, 1e-5); v, vol, C, it, fell = climb_flow(met, m, m.r.copy(), steps=8000); g2.append((C, vol))
        C2, V2 = [b+(b-a)/3 for a, b in zip(*g2)]
        print('      mesh, free end, 800 and 1600 pieces extrapolated: C/M^2 %.7f, followed %.7f, off %.1e; volume inside off %.1e' % (C2/M**2, Cf/M**2, abs(C2/Cf-1), V2/Vf-1))
        for rm in (1e-3, 1e-4):
            e2, er, m, v = mesh_C(c, rh, lambda r: c.x1*rm*rh+(1-c.x1*rm*rh)*(r-rm*rh)/(rh-rm*rh), held=c.x1, rmin=rm)
            print('      mesh, held on the first ray at r = %.0e of the gas edge: C/M^2 %.7f, followed %.7f, off %.1e; volume inside off %.1e' % (rm, e2[0]/M**2, Ch/M**2, abs(e2[0]/Ch-1), e2[2]/Vh-1))
