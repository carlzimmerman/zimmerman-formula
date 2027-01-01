"""
ECS3 L8, case A: the light that leaves p is trapped later.  One thin heavy shell of light falls in at v = v_s after the meeting, through
the outgoing gas and through p's first light cone, on to the smooth centre of the flat space behind it.  It is so heavy that all the gas
it meets, and p's light, are inside the horizon of the sum from then on.
On the shell: r, the slice's direction against the falling light (z = E - n) and every particle's p_r run through;  the mass jump goes as
e^-psi, d psi = p_r/(r g) dm along the shell;  a gas shell keeps  m' = m + jump  and  g' = g - jump p_r/r  afterwards.
Slices behind the shell are followed in (r, z): z stays positive where r has a narrowest place.   argument: shift
"""
import sys, warnings
import numpy as np
from scipy.interpolate import CubicSpline
from ecs3_lib import *
from ecs3_caseA import CaseA, vac_vol_diff
from ecs3_trapC import beyond
warnings.filterwarnings('ignore')
GX40, GW40 = np.polynomial.legendre.leggauss(40)


class TrapA:
    def __init__(s, kap, vs, Mt, lmin=-32.0):
        s.c = c = CaseA(kap); s.vs, s.Mt = vs, Mt; s.rx = vs/2; s.lmin = lmin
        G, e, muc, M = c.G, c.e, c.muc, c.M; dM = Mt-M
        def f(l, Y):                                       # along the shell before it changes anything: ln r, swept angle, psi
            b = np.exp(l); X = np.exp(Y[0]-l); A = 1-muc/X; rd = np.sqrt(G*G*X*X-A); rs = 1+e*rd
            return [rs*A/((G*X+rd)*G*X), -rs/(G*X), muc*(G*X+rd)/(2*A*G*X*X)]
        b = np.exp(lmin); s.so = ode(f, lmin, 0.0, [np.log(s.rx)+e*b/(2*G*s.rx), 0.0, 0.0], rtol=1e-12, atol=1e-15, dense=True)
        l = np.linspace(lmin, 0.0, 6001); Y = s.so.sol(l); r = np.exp(Y[0]); X = np.exp(Y[0]-l); A = 1-muc/X; rd = np.sqrt(G*G*X*X-A)
        D = dM*np.exp(Y[2][-1]-Y[2]); pr = (G*X+rd)/(A*r); s.D0 = D[0]
        s.l = l; s.rs_ = r; m = muc*np.exp(l)/2+D; g = G*np.exp(-l)-D*pr/r; fh = 1-2*m/r
        # g' for small b: G/b (1 - 2 D/(r A)) is fine as it stands
        rdh = r*(fh*pr-g); s.ok = bool(np.all(fh < 0) and np.all(rdh < 0) and np.all(g < 0))
        s.fh, s.gh, s.mh, s.rdh = fh, g, m, rdh
        dr = np.array([f(a, y)[0] for a, y in zip(l, Y.T)])*r
        C = lambda y: CubicSpline(l, y)
        s.r_, s.t_, s.g_, s.m_ = C(np.log(r)), C(Y[1]), C(g*np.exp(l)), C(m)
        dU = C(-2*dr/fh); s.dU = dU
        s.dr_, s.dt_, s.dg_, s.dm_ = [q.derivative() for q in (s.r_, s.t_, s.g_, s.m_)]
        s.lL = l[np.argmin(np.abs(np.abs(r*g)-1e4))]
        # the outermost shell afterwards: v as a function of r
        g1, m1 = g[-1], m[-1]; s.r1 = r[-1]; s.vf, s.vs = vs, c.S.tS(s.r1)+rstar(s.r1, M)   # the shell's v as counted behind p's light, and as counted outside
        def w(x, V):
            q = -np.sqrt(g1*g1-(1-2*m1/x)/(x*x)); return [1/(x*x*(g1-q)*q)]
        s.vo = ode(w, s.r1, 1e-3*Mt, [s.vs], rtol=1e-12, atol=1e-14, dense=True); s.M1 = m1

    def rhs(s, l, Y):
        """behind the shell, from label to label: r, z = E - n, volume"""
        r, z = Y[:2]; m = float(s.m_(l)); dm = float(s.dm_(l)); A = 1-2*m/r; E, n = 0.5*(A/z+z), 0.5*(A/z-z)
        if l < s.lL:
            dl = -(A/z)*float(s.dU(l)); dz = -2*z*dm/(r*A)
        else:
            eb = np.exp(-l); gb = float(s.g_(l)); g = gb*eb; dg = (float(s.dg_(l))-gb)*eb
            u = 1/r; ux = np.exp(-float(s.r_(l))); F = lambda v: g*g-v*v+2*m*v**3
            h = 0.5*(ux-u); v = 0.5*(ux+u)+h*GX40; I = h*np.sum(GW40*(g*dg+dm*v**3)/F(v)**1.5)
            sF = np.sqrt(F(u)); uq = sF*(-float(s.dt_(l))-ux*float(s.dr_(l))/np.sqrt(F(ux))-I); rq = -uq*r*r
            rd = -sF*r; d = A/(r*g+rd)                      # r g - rd
            b = d/z; dl = rq/(r*g*0.5*(b+1/b)); dz = -dm*z/(r*r*g*d)
        return [E*dl, dz+(m/r**2+2*n*z/r)*dl, r*r*dl]

    def finish(s, l, r, z, V=0.0):
        """from label l on the shell (or on p's first light cone: l = lmin) out to far: C, far time, volume inside, r there; None if the
        slice does not get out"""
        e = lambda q, Y: Y[0]-2e-3*s.Mt
        e.terminal = True
        q = ode(s.rhs, l, 0.0, [r, z, V], rtol=1e-11, atol=1e-14, events=e) if l < 0 else None
        if q is not None:
            if q.status == 1: return None
            r, z, V = q.y[:, -1]
        return beyond(float(s.vo.sol(r)[0]), r, z*z/2, s.M1, V)

    def on_shell(s, so, l):
        """slice of an orbit (free or held) that meets the shell at label l: r and z there"""
        X = np.exp(float(s.so.sol(l)[0])-l); c = s.c
        L = brentq(lambda q: so.sol(q)[0]-np.log(X), so.t[0], 60.0, xtol=1e-13); n = so.sol(L)[1]/X**2; A = 1-c.muc/X; E = np.sqrt(A+n*n)
        return X*np.exp(l), (A/(E+n) if n > 0 else E-n), so.sol(L)[2]*np.exp(3*l)

    def inside(s, r1):
        """slice without pull that meets the shell behind p's first light cone, at r1 < r_x (flat up to there, so E - n = 1): first through
        the hole of mass D0 to that cone, then through the gas; (far time, C, r1) or None"""
        D = s.D0; h = lambda r: s.vf+2*(r-s.rx)+4*D*np.log((2*D-r)/(2*D-s.rx))
        e1 = lambda v, W: v-h(W[0])
        e2 = lambda v, W: W[0]-2e-3*D
        e1.terminal = e2.terminal = True
        q = ode(lambda v, W: [0.5-D/W[0]+W[1], (2*W[1]/W[0])*(1-D/W[0]-2*W[1]), W[0]**2*np.sqrt(2*W[1])], s.vf, s.vf+60*D, [r1, 0.5, r1**3/3], rtol=1e-12, atol=1e-15, events=[e1, e2])
        if not len(q.t_events[0]): return None
        try: k = s.finish(s.lmin, q.y[0, -1], np.sqrt(2*q.y[1, -1]), q.y[2, -1])
        except RuntimeError: return None
        return None if k is None else (k[1], k[0], r1, k[2], k[3])

    def early(s, so, L):
        """slice of an orbit that leaves the gas before it meets the shell: (r on the shell, C, far time); None if it does not belong here"""
        c = s.c; M = c.M; X = np.exp(so.sol(L)[0]); n = so.sol(L)[1]/X**2; v = c.S.tS(X)+rstar(X, M)
        if v >= s.vs: return None
        A = 1-2*M/X; E = np.sqrt(A+n*n); z = A/(E+n) if n > 0 else E-n
        q = ode(lambda v, W: [0.5-M/W[0]+W[1], (2*W[1]/W[0])*(1-M/W[0]-2*W[1]), W[0]**2*np.sqrt(2*W[1])], v, s.vs, [X, z*z/2, so.sol(L)[2]], rtol=1e-12, atol=1e-15).y[:, -1]
        k = beyond(s.vs, q[0], q[1], s.Mt, q[2]); return None if k is None else (q[0],)+k

    def table(s, so, L0):
        """far time, C, r on the shell for one family, early slices first, up to the last one that gets out (found by halving)"""
        Le = brentq(lambda L: s.c.S.tS(np.exp(so.sol(L)[0]))+rstar(np.exp(so.sol(L)[0]), s.c.M)-s.vs, -12.0, L0, xtol=1e-12); rows = []
        for L in np.linspace(L0, Le+1e-9, 160):
            k = s.early(so, L)
            if k is not None: rows.append((k[2], k[1], k[0], k[3], k[4]))
        def g(l):
            r, z, V = s.on_shell(so, l)
            try: k = s.finish(l, r, z, V)
            except RuntimeError: return None
            return None if k is None else (k[1], k[0], r, k[2], k[3])
        lo, hi = -1e-9, -0.4
        while g(hi) is not None and hi > -20: lo, hi = hi, hi-0.4
        for _ in range(48):
            m = 0.5*(lo+hi)
            if g(m) is not None: lo = m
            else: hi = m
        for l in lo+np.exp(np.linspace(np.log(-1e-9-lo), np.log(1e-12), 260)):
            k = g(l)
            if k is not None: rows.append(k)
        if lo < -19:                                       # and on, behind p's first light cone
            a, b = 1e-9, 0.999
            for _ in range(48):
                m = 0.5*(a+b)
                if s.inside(s.rx*(1-m)) is not None: a = m
                else: b = m
            rows = [q for q in rows if q[2] > s.rx*(1+1e-7)]
            for m in a-np.exp(np.linspace(np.log(a-1e-9), np.log(1e-12), 260)):
                k = s.inside(s.rx*(1-m))
                if k is not None: rows.append(k)
            lo = s.rx*(1-a)
        r = np.array(rows); k = [0]
        for j in range(1, len(r)):
            if r[j, 0] > r[k[-1], 0]+1e-9: k.append(j)
        return r[k], lo


if __name__ == '__main__':
    kap = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
    vs, Mt = 10.0, 3.6; t = TrapA(kap, vs, Mt); c = t.c; cn = c.S.cone()[0]; X0 = np.exp(cn[0]); Tp = c.S.T(X0, cn[1]/X0**2)
    print('ECS3 case A, trapped later: shift %.2f, a thin heavy shell at v = %.4f (gas edge b_0 = 1, v = 0 is the last ray that closes on p), mass seen from far M_t = %.2f = %.1f times the gas' % (kap, t.vs, Mt, Mt/c.M))
    print('   it meets the outermost gas shell at r = %.4f = %.3f M_t and p\'s first light at r = %.4f; all the gas it meets, and p\'s light, are inside the horizon from then on: %s' % (t.r1, t.r1/Mt, t.rx, t.ok))
    print('   mass of the hole behind p\'s light %.4f M_t; mass outside all of it from the gas shells %.10f (should be M_t = %.2f)' % (t.D0/Mt, t.M1, Mt))
    fr, hu = c.free(), c.hung(); L0 = c.find(fr, Tp+1e-4*c.M, -20, 45); L1 = c.find(hu, Tp+1e-4*c.M, -20, 45)
    (tf, lf), (th, lh) = t.table(fr, L0), t.table(hu, L1)
    w = lambda l: 'inside the gas, at label b = %.6f b_0' % np.exp(l) if l < 0 else 'behind p\'s first light cone, at r = %.6f' % l
    print('   the last slices that get out cross the heavy shell: without pull %s;  held %s' % (w(lf), w(lh)))
    Cf, Ch = CubicSpline(tf[:, 0], tf[:, 1]), CubicSpline(th[:, 0], th[:, 1]); T0 = float(np.interp(-2*Mt, -tf[:, 2], tf[:, 0])); Tq = tf[0, 0]
    print('   the slice without pull meets the heavy shell at r = 2 M_t at far time T_0, %.3f M_t after the first slice past p;  times below are counted from T_0, in M_t;  the hole\'s last slice has C/M_t^2 = %.7f' % ((T0-Tq)/Mt, CMAX)); assert T0 > Tq
    chk = []
    for tb in (tf, th):
        for x in (0.5, 3.0, 7.0):                          # growth between two slices of the table against the mean C
            k = np.searchsorted(tb[:, 0], T0+x*Mt); i, j = tb[k-1], tb[k+1]; dV = j[3]-i[3]+vac_vol_diff(j[4], j[1], i[4], i[1], Mt); T = 0.5*(i[0]+j[0])
            chk.append((dV/(j[0]-i[0]), float(CubicSpline(tb[:, 0], tb[:, 1]).integrate(i[0], j[0])/(j[0]-i[0]))))
    print('   check, growth of the volume with far time against C (six pairs of slices): '+', '.join('%.7f / %.7f' % q for q in chk))
    for dT in (-1, 0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15):
        T = T0+dT*Mt
        if not (max(tf[0, 0], th[0, 0]) < T < min(tf[-1, 0], th[-1, 0])): print('   T_0 %+5.1f M_t: outside the table' % dT); continue
        a, b = float(Cf(T)), float(Ch(T)); d = a-b; C = 0.5*(a+b); h = lambda u: 1/(1-2*Mt*u+C*C*u**4)**1.5
        print('   T_0 %+5.1f M_t: C/M_t^2 without pull %+.8f, held %+.8f, difference %.3e;  apart at r = 3 M_t by %.3e M_t' % (dT, a/Mt**2, b/Mt**2, d/Mt**2, d*gl(h, 0.0, 1/(3*Mt), 8)/Mt))
    g = np.linspace(T0, T0+30*Mt, 3001); g = g[(g < tf[-1, 0]) & (g < th[-1, 0])]; d = (Cf(g)-Ch(g))/Mt**2
    k = np.where(np.abs(d) > 1e-3)[0]; i, j = np.searchsorted(g, T0+12*Mt), np.searchsorted(g, T0+16*Mt)
    print('   difference below 1e-3 M_t^2 from T_0 + %.1f M_t on; between T_0 + 12 and + 16 M_t it falls by e in %.4f M_t (the clock on the hole\'s last slice: 1.8371)' % ((g[k[-1]+1]-T0)/Mt if len(k) else 0.0, (g[j]-g[i])/Mt/np.log(d[i]/d[j])))
