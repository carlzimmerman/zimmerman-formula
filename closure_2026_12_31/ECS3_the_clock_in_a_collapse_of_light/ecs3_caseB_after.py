"""
ECS3 case B after the meeting: slices without pull (by the mirror symmetry the images of the slices before the meeting, computed here
directly), the slice held at p, how many are held, the extra volume two ways; the two ways before the meeting with sabotage S1; climbs.
argument: shifts to do (0.5 does the mesh, S1 and the climbs too).      volumes without the factor 4 pi
"""
import sys, warnings, time
import numpy as np
from scipy.interpolate import CubicSpline
from ecs3_lib import *
from ecs3_caseA import vac_vol_diff
from ecs3_caseB import *
from ecs3_mesh import *
warnings.filterwarnings('ignore')
TIMES = (0.01, 0.1, 1.0, 10.0, 100.0)
G12, H12 = np.polynomial.legendre.leggauss(12)


class Fam:
    """one family of slices on the later half, in pieces; each piece has one parameter q; tables of T and C, exact values on demand"""
    def __init__(s, c, pieces):
        s.c = c; s.p = []; c.out.rtol = 1e-9               # tables roughly, the slices that are used finely
        s.one = True                                       # does far time run one way along the whole family?
        for f, qs in pieces:
            z = [f(q) for q in qs]; T = np.array([k[4] for k in z]); C = np.array([k[3] for k in z])
            t = T[T > 1e-9*c.M]; d = np.diff(t)*np.sign(t[-1]-t[0]); s.one &= bool(np.all(d > -1e-7*t[1:]))      # smaller steps are below the tables' accuracy
            o = np.argsort(T); T, C, qs = T[o], C[o], np.asarray(qs)[o]
            k = np.concatenate(([True], np.diff(T) > 1e-13*T[1:])); T, C, qs = T[k], C[k], qs[k]
            s.p.append((f, T[0], T[-1], CubicSpline(np.log(T), qs), CubicSpline(np.log(T), C/T), min(qs), max(qs)))
        s.Tlo, s.Thi = min(q[1] for q in s.p), max(q[2] for q in s.p); c.out.rtol = 1e-12
    def piece(s, T):
        b = [q for q in s.p if q[1] <= T <= q[2]]
        return b[0] if b else min(s.p, key=lambda q: min(abs(np.log(q[1]/T)), abs(np.log(q[2]/T))))
    def q0(s, T):
        p = s.piece(T); return p, float(p[3](np.log(T)))
    def C(s, T):
        """C at far time T: an exact slice next to it, a second one closer still, and the slope of the table for what is left"""
        p, q = s.q0(T); z = p[0](q); z = p[0](min(max(q+float(p[3](np.log(T), 1))/T*(T-z[4]), p[5]), p[6])); return z[3]+s.slope(p, T)*(T-z[4])
    def slope(s, p, T):
        """dC/dT; the table holds C/T, which hardly changes at early times"""
        return float(p[4](np.log(T))+p[4](np.log(T), 1))
    def Cs(s, T):
        return T*float(s.piece(T)[4](np.log(T)))
    def find(s, T):
        """the slice at far time T"""
        p, a = s.q0(T); fa = p[0](a)[4]-T; b = a+1e-5; fb = p[0](b)[4]-T
        for _ in range(12):
            if fb == fa or abs(fb) < max(1e-13, s.c.out.rtol)*T: break
            a, fa, b = b, fb, b-fb*(b-a)/(fb-fa); fb = p[0](b)[4]-T
        return p[0], b


def families(c, xm=24.0, lmax=4.0, qmin=2.0):
    r1 = c.A1.r1; xH = r1['xH']; c.vol1(0.5)
    F = Fam(c, [(lambda x: c.free_at('between', x), np.concatenate((xH+np.linspace(1e-9, 0.6, 12), xH+np.linspace(0.6, xm, 120)[1:]))),
                (lambda z: c.free_at('zeta', z), np.concatenate((np.linspace(20, 6, 8), np.linspace(6, r1['z1']+1e-9, 30)[1:]))),
                (lambda d: c.free_at('d', d), np.linspace(r1['d1'], 1e-9, 20)),
                (lambda l: c.free_at('late', np.exp(l)), np.log(c.rturn)+np.linspace(1e-9, 1.0, 12)),
                (lambda l: c.free_at('late', np.exp(l)), np.log(c.rturn)+np.linspace(0.999999, lmax, 30))])
    c.held_orbit(); c.out.rtol = 1e-9
    while c.held_at(qmin)[4] < 1.05*TIMES[-1]*c.M: qmin -= 0.1      # the table has to reach the last time
    H = Fam(c, [(lambda x: c.held_at(x), np.concatenate((np.linspace(qmin, 3.3, max(16, int((3.3-qmin)/0.08))), np.linspace(3.3, xm+6, 170)[1:])))])
    return F, H


class Early:
    """C_free - C_held at early far times, where it is too small to be found by subtracting: both slices are then close to the even cone and
    to each other.  Delta(y) = n_held - n_free at the same place obeys  d ln Delta/dy = dG/dn,  dn/dy = G(y, n) the slices' own equation; it is
    followed along the free slice from a place where subtraction still gives 8 digits.  Then  C_free - C_held = -Delta (C_n - T_n dC/dT)"""
    def __init__(s, c, F):
        s.c, s.F = c, F; fo, ho = c.free_orbit(), c.held_orbit(); s.x0 = fo.t[0]
        nh = lambda y: ho.sol(brentq(lambda q: ho.sol(q)[0]-y, ho.t[0], ho.t[-1], xtol=1e-14, rtol=1e-15))[1]
        dl = lambda x: nh(-fo.sol(x)[0])+fo.sol(x)[1]
        for x in s.x0+np.linspace(1.0, 20.0, 191):
            if 0 < dl(x) < 1e-4*abs(fo.sol(x)[1]): break
        s.xa = x
        def f(x, L):
            y, n = fo.sol(x)[:2]; k = c.orbit_rhs(x, [y, n+1e-30j, 0.0]); return [np.imag(k[1]/k[0])/1e-30*np.real(k[0])]
        xe = next((q for q in np.linspace(x+2.0, fo.t[-1], 400) if abs(fo.sol(q)[0]) < 1e-9), fo.t[-1]-1e-9)      # closer than that the orbit is rounding
        s.L = ode(f, x, xe, [np.log(dl(x))], rtol=1e-11, atol=1e-12, dense=True)
        x1 = x+1.5; s.check = np.exp(s.L.sol(x1)[0])/dl(x1)-1
        s.xs = x+2.0                                       # from here on (earlier far times) the linear form is used
        s.Ts = F.p[0][0](s.xs)[4]
    def D(s, T):
        c, F = s.c, s.F; p, q = F.q0(T); Y = c.free_orbit().sol(q); k, w, r = c.place2(-Y[0]); n = -Y[1]; h = 1e-4*abs(n)
        u, v = [c.out.through(k, w, r, (n+e*h)*r*r) for e in (1, -1)]
        return -np.exp(s.L.sol(q)[0])*((u[2]-v[2])-(u[3]-v[3])*F.slope(p, T))/(2*h)


def time_integral(F, H, T, M, early):
    """integral of C_free - C_held from the meeting to T"""
    def d(t):
        if t < early.Ts: return early.D(t) if t > F.Tlo*1.01 else 0.0
        x = F.Cs(t)-H.Cs(t)                                # the tables are good to about 1e-7 of C: enough where the two differ by a good part of C
        return x if abs(x) > 1e-2*abs(F.Cs(t)) else F.C(t)-H.C(t)
    a, b = np.log(1e-7*M), np.log(T); n = max(6, int((b-a)/1.0)); s = 0.0
    for p, q in zip(np.linspace(a, b, n+1)[:-1], np.linspace(a, b, n+1)[1:]):
        for u, w in zip(0.5*(p+q)+0.5*(q-p)*G12, 0.5*(q-p)*H12): s += w*np.exp(u)*d(np.exp(u))
    return s


def chm1(A, n1, n2):
    E1, E2 = np.sqrt(A+n1*n1), np.sqrt(A+n2*n2); sh = (n1*E2-n2*E1)/A
    return sh*sh/(1+np.sqrt(1+sh*sh))


def excess(c, F, H, T):
    """extra volume of the slice without pull as the integral over the held slice of (cosh(angle) - 1); see case A"""
    fh, qh = H.find(T); z = fh(qh); ho = c.held_orbit(); fo = c.free_orbit(); M = c.M
    Ye = ho.sol(qh); k, w, r = c.place2(Ye[0]); scale = r/np.exp(qh); s = 0.0
    # between p's cones: the free normal depends on y only
    nf = lambda y: -fo.sol(brentq(lambda x: -fo.sol(x)[0]-y, fo.t[0], fo.t[-1], xtol=1e-14))[1]
    top = -fo.sol(fo.t[0])[0]; ed = np.linspace(0.0, qh, 25)
    for p, q in zip(ed[:-1], ed[1:]):
        for u, wt in zip(0.5*(p+q)+0.5*(q-p)*G12, 0.5*(q-p)*H12):
            y, n, _ = ho.sol(u)
            if y >= top: continue
            A = c.gas(y)[0]; s += wt*(np.exp(u)*scale)**3/np.sqrt(A+n*n)*chm1(A, n, nf(y))
    # outside the edge: for every place on the held slice the free slice through it
    keep = []; c.out.through(k, w, r, Ye[1]*r*r, 0.0, None, keep=keep)
    lT = np.log(T)
    def free_n(j, lab, rr):
        """n of the slice without pull through the place (label, r): its far time lies between that of the slice that meets the edge
        at this label and T"""
        sg = c.out.segs[j]; y = float(c.sB.sol(lab)[5])
        def R(lt):
            kp = []; place(c, F, np.exp(lt), kp)
            for jj, so in kp:
                if jj == j and min(so.t[0], so.t[-1]) <= lab <= max(so.t[0], so.t[-1]):
                    Y = so.sol(lab); rf = sg.radius(lab, Y[0]); return rf/rr-1, Y[1]/rf**2
            return -1.0, np.nan
        x = brentq(lambda q: -fo.sol(q)[0]-y, fo.t[0], fo.t[-1], xtol=1e-14) if y < top else fo.t[0]
        rt = c.out.rtol; c.out.rtol = 1e-9; lo = np.log(F.p[0][0](x)[4]); c.out.rtol = rt
        re = np.exp(float(sg.lr(lab))); hi = lT; fl, (fh, nh) = re/rr-1, R(hi); nl = np.nan
        if fl >= 0: return -fo.sol(x)[1] if y < top else nh
        side = 0
        for _ in range(40):
            m = (lo*fh-hi*fl)/(fh-fl); m = min(max(m, lo+1e-6*(hi-lo)), hi-1e-12*(hi-lo)); fm, nm = R(m)
            if not np.isfinite(nm): lo, fl = m, fl; continue
            if fm > 0:
                hi, fh, nh = m, fm, nm
                if side == 1: fl *= 0.5
                side = 1
            else:
                lo, fl, nl = m, fm, nm
                if side == -1: fh *= 0.5
                side = -1
            if abs(fm) < 1e-13 or hi-lo < 1e-13: break
        return nm
    lost = 0.0
    for j, so in reversed(keep):
        sg = c.out.segs[j]
        if so.t[0] == so.t[-1]: continue
        ed = np.linspace(so.t[-1], so.t[0], 4)
        for p, q in zip(ed[:-1], ed[1:]):
            for u, wt in zip(0.5*(p+q)+0.5*(q-p)*G12, 0.5*(q-p)*H12):
                Y = so.sol(u); rr = sg.radius(u, Y[0]); n = Y[1]/rr**2; A = 1-2*sg.at(u)[1]/rr
                dV = abs(sg.rhs(u, Y[:3])[2]); nn = free_n(j, u, rr)
                if not np.isfinite(nn): lost += abs(wt)*dV; continue
                s += abs(wt)*dV*chm1(A, n, nn)
    # empty outside
    R1, n1, Ch, Th = z[1:5]; g0 = [np.log(T)]
    def g(u):
        r = 1/u; n = -Ch*u*u; A = 1-2*M*u; th = Th-vac_T(r, n, M)
        G = lambda lt: np.exp(lt)-vac_T(r, -F.Cs(np.exp(lt))*u*u, M)-th
        x0, x1 = g0[0], g0[0]-1e-3; f0, f1 = G(x0), G(x1)
        for _ in range(30):
            if f1 == f0: break
            x0, f0, x1 = x1, f1, x1-f1*(x1-x0)/(f1-f0)
            if abs(x1-x0) < 1e-12: break
            f1 = G(x1)
        g0[0] = x1
        sl = (f1-f0)/(x1-x0) if f1 != f0 and x1 != x0 else 0.0
        if not (np.isfinite(sl) and sl > 0): sl = np.exp(x1)
        for _ in range(2): x1 -= (np.exp(x1)-vac_T(r, -F.C(np.exp(x1))*u*u, M)-th)/sl      # the table's own error taken out with exact slices
        return r**4/np.sqrt(A+n*n)*chm1(A, n, -F.C(np.exp(x1))*u*u)
    ed = np.array([1.0, 0.5, 0.2, 0.07, 0.02, 0.0])/R1
    for p, q in reversed(list(zip(ed[1:], ed[:-1]))):
        us = 0.5*(p+q)+0.5*(q-p)*G12; s += 0.5*(q-p)*np.sum(H12*np.array([g(u) for u in us]))
    return s, lost


def place(c, F, T, keep):
    """the free slice at far time T (from the table, to 1e-8), its course outside the edge kept"""
    p, q = F.q0(T); i = [k[0] for k in F.p].index(p[0]); r1 = c.A1.r1
    if i == 0:
        Y = c.free_orbit().sol(q); k, w, r = c.place2(-Y[0]); return c.out.through(k, w, r, -Y[1]*r*r, 0.0, None, keep=keep)
    if i in (1, 2):
        t = c.t3 if i == 1 else c.t4; sol = (r1['b'] if i == 1 else r1['a']).sol
        r = np.exp(float(CubicSpline(t[:, 0][::-1], np.log(t[:, 1])[::-1])(q))); Y = sol(q)
        k = 0 if i == 2 else (1 if q < c.t3[c.iL[0], 0] else 2); return c.out.through(k, q, r, -Y[5]*r*r, 0.0, None, keep=keep)
    return c.out.through(0, 0.0, np.exp(q), 0.0, 0.0, None, keep=keep)


def inward(c, T, C, mirrored=False):
    """the slice (T, C) followed inwards: does it pass after p or before it?  Slices that cross the last shell of the first stream
    before the mirror moment are followed in the mirror image (T -> -T, C -> -C, before <-> after)"""
    M = c.M; o = c.out; f = lambda X: o.tS(X)+vac_T(X, -C/X**2, M)-T
    if f(1.0+1e-9) > 0:
        if mirrored: return 'x'
        k = inward(c, -T, -C, True); return {'after': 'before', 'before': 'after'}.get(k, k)
    X = brentq(f, 1.0+1e-9, 1e5, xtol=1e-13)
    r, p = X, -C
    for j in range(len(o.segs)-1, -1, -1):
        sg = o.segs[j]; a, e = o.ends[j]
        ev = lambda q, Y: Y[0]-np.exp(float(sg.lr(q)))
        ev.terminal = True
        if ev(e, [r]) < 0: return 'x'
        so = ode(lambda q, Y: sg.rhs(q, [Y[0], Y[1], 0.0])[:2], e, a, [r, p], rtol=1e-9, atol=1e-12, events=ev); r, p = so.y[:, -1]
        if so.status == 1:
            lab = so.t[-1]
            if j <= 2: return 'after'                          # inside p's first light cone
            y = float(c.sB.sol(lab)[5]); hb = c.half-1e-7
            up = lambda x, Y: Y[0]-hb
            dn = lambda x, Y: Y[0]+hb
            up.terminal = True; dn.terminal = True
            q = ode(lambda x, Y: c.orbit_rhs(x, [Y[0], Y[1], 0.0])[:2], 0.0, -60.0, [min(y, hb-1e-9), p/r**2], events=[up, dn], rtol=1e-9, atol=1e-12)
            return 'after' if len(q.t_events[0]) else 'before' if len(q.t_events[1]) else 'p'
    return 'after'


def lean_startB(met, r, y1, lean):
    """as in ecs3_mesh, with the flat centre of the later half"""
    t = lean_start(met, r, y1, lean); y = t[1]/r[1]-1
    t[0] = t[1]-(r[1]*(2*met.c+met.width+2) if y > met.yi else 0.0)
    return t


if __name__ == '__main__':
    todo = [float(q) for q in sys.argv[1:]] or [0.5, 0.9, 0.2, 0.05, 0.01]
    print('ECS3 case B after the meeting; T_p = 0, C_p = 0')
    for kap in todo:
        t0 = time.time(); c = CaseB(kap); M = c.M; xH = c.A1.r1['xH']
        print('shift %.2f' % kap)
        if kap == 0.5:
            print('   before the meeting, two ways: pull at the edge of the gas, r^2 n/r^2, and own time in units of the radius there; S1 = matter term halved in the followed slice')
            met = Metric(kap, True); mid = met.c+met.half; ch = CaseB(kap, half=0.5); so, sh = c.free_orbit(), ch.free_orbit()
            for x in (1.0, 3.0, 6.0):
                y, n = so.sol(xH+x)[:2]; e2, er, *_ = free_slice(met, mid+y); V = so.sol(xH+x)[2]
                try:
                    xs = brentq(lambda q: sh.sol(q)[0]-y, sh.t[0], sh.t[-1], xtol=1e-13); ns = sh.sol(xs)[1]; t1 = 'parts by %.1e' % abs(ns/n-1)
                except ValueError: t1 = 'no such slice reaches this event at all'
                print('      x %.0f: pull followed %.10f, mesh %.10f, off %.1e (mesh\'s own change %.1e);  own time %.9f / %.9f;  volume inside off %.1e;  S1: %s' %
                      (x, n, -e2[0], abs(e2[0]/n+1), er[0], -np.exp(-xH-x), e2[1], e2[2]/V-1, t1), flush=True)
        F, H = families(c); c.out.rtol = 2e-13; early = Early(c, F)
        print('   C_free - C_held is taken from the linear form before T_p + %.3g M; there it agrees with plain subtraction to %.1e (n) and %.1e (C)' %
              (early.Ts/M, abs(early.check), abs(early.D(2*early.Ts)/(F.C(2*early.Ts)-H.C(2*early.Ts))-1)))
        print('   far time runs one way along the slices without pull: %s, along the held ones: %s' % (F.one, H.one))
        for nm, fam in (('without pull', F), ('held at p', H)):
            f, q = fam.find(1e-6*M); print('   %-13s at T_p + 1e-6 M: C/M^2 = %+.3e' % (nm, f(q)[3]/M**2))
        for dT in TIMES:
            T = dT*M; c.out.rtol = 2e-13 if dT < 0.5 else 1e-10 if dT < 50 else 1e-9
            f, q = F.find(T); zf = f(q); h, p = H.find(T); zh = h(p)
            direct = zf[5]-zh[5]+vac_vol_diff(zf[1], zf[3], zh[1], zh[3], M); it = time_integral(F, H, T, M, early)
            if dT <= 1: ex, lost = excess(c, F, H, T); how = 'angle sum'
            else: ex, lost, how = direct, 0.0, 'plain difference of the two sums'
            print('   T_p %+8.2f M  C/M^2: without pull %+.7f, held %+.7f   extra volume of the first (M^3): %s %.7e, from C in time %.7e (off %.1e)%s%s' %
                  (dT, zf[3]/M**2, zh[3]/M**2, how, ex/M**3, it/M**3, abs(it/ex-1), '; plain difference %.7e' % (direct/M**3) if dT <= 1 else '', '' if lost == 0 else '  [no free slice found on %.1e M^3 of it]' % (lost/M**3)), flush=True)
            if kap == 0.5 and dT in (0.1, 1.0, 10.0):
                Y = c.held_orbit().sol(p); cp = 0.5*np.sqrt(2/1e-10)*np.exp(-2*p)
                # (r^2 n has no limit at p here: the slice runs along p's first light cone against the stream that falls in)
                eh, er, *_ = held_slice(met, mid+Y[0], 0.01*np.sqrt(cp))
                print('      mesh, held at p: r^2 n/r^2 at the edge %.10f, followed %.10f, off %.1e; volume inside off %.1e' % (-eh[0], Y[1], abs(eh[0]/Y[1]+1), eh[2]/Y[2]-1), flush=True)
        for dT in (1.0, 10.0):
            T = dT*M; h, p = H.find(T); Ch = h(p)[3]
            g = np.linspace(min(4*Ch, Ch-20*M*M), 20*M*M, 161); r = [(C, inward(c, T, C)) for C in g]; r = [k for k in r if k[1] != 'x']
            w = [(a[0], b[0], a[1], b[1]) for a, b in zip(r[:-1], r[1:]) if a[1] != b[1]]
            print('   scan at T_p + %.0f M, %d slices with C/M^2 from %.1f to %.1f: changes between "before p" and "after p": %d, between C/M^2 = %s (held slice: %.4f)' %
                  (dT, len(r), r[0][0]/M**2, r[-1][0]/M**2, len(w), ', '.join('%.3f and %.3f' % (a/M**2, b/M**2) for a, b, *_ in w), Ch/M**2), flush=True)
        if kap == 0.5:
            T = M; f, q = F.find(T); z = f(q); Y = c.free_orbit().sol(q); y1 = mid-Y[0]; R = 1.0
            print('   climbs at T_p + 1 M, outer end at the place where the slice without pull crosses the edge (it has own time %.6f r there, pull %.6f, volume %.7f r^3)' % (np.exp(-q), -Y[1], Y[2]))
            for nm, lean in (('level with r = const', lambda r: 0.0*r), ('leaning forward 0.7', lambda r: 0.7*np.ones_like(r)), ('leaning back 0.7', lambda r: -0.7*np.ones_like(r)),
                             ('wavy', lambda r: 0.6*np.sin(6*np.log(r))), ('the straight cone through p', None)):
                m = mesh_log(300, 2e-4); ta = m.r*(y1+1) if lean is None else lean_startB(met, m.r, y1, lean); ta[-1] = y1+1
                v = vol_grad(met, m, ta)
                if v is None: print('      %-28s not spacelike on this mesh, left out' % nm); continue
                t, vol, C1, it, fell = climb_flow(met, m, ta)
                print('      %-28s starts at own time %+.4f with volume %.6f; ends after %3d steps at %+.6f, pull %.6f, volume %.7f; volume ever fell: %s' % (nm, ta[0], v[0], it, t[0], -C1, vol, fell), flush=True)
        print('   [%.0f s]' % (time.time()-t0), flush=True)
