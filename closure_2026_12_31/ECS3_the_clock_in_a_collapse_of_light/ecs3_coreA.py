"""
ECS3 L7, case A with a smooth core: the shells smaller than eps are left out, so there is no singular point at all.
Up to the incoming path of the smallest shell the solution is the self-similar one; outside that path one outgoing stream is left
(ecs3_edge.py); inside the smallest shell space is flat for ever.   argument: shift
"""
import sys, warnings
import numpy as np
from ecs3_lib import *
from ecs3_caseA import CaseA
from ecs3_edge import *
warnings.filterwarnings('ignore')


class CoreA:
    def __init__(s, c):
        """tables along the incoming path of the smallest shell; unit: its radius where it turns (d = 0)"""
        s.c = c; e = c.e; r1 = c.r1; s.r1 = r1
        # the outgoing branch: ln r along it, zero on p's past cone:  dX/dd = rdot+/(-k)
        def loc(w, d, zm):
            zp = e+d; l, k, A, Q = alg1(zp*zm, zp, zm, np.exp(w[2]), np.exp(w[3]-np.log(zm)), np.exp(w[3]), e); P = 0.5*(1+Q)
            return zp, l, k, A, P
        a, b = r1['a'].sol, r1['b'].sol
        def fa(d, Y): zp, l, k, A, P = loc(a(d), d, e-d); return [0.5*(zp*l-2*P/zp)/(-k)]
        def fb(z, Y): zm = np.exp(-z); zp, l, k, A, P = loc(b(z), e-zm, zm); return [zm*0.5*(zp*l-2*P/zp)/(-k)]
        za, zb = r1['z1'], r1['b'].t[-1]
        q1 = ode(fa, 0.0, r1['d1'], [0.0], dense=True); q2 = ode(fb, za, zb, [q1.y[0, -1]], dense=True)
        s.Xp0 = -q2.y[0, -1]                               # ln(r/b) on the outgoing branch at the turn
        X = lambda w, q: q(w)[0]+s.Xp0
        # tables
        da = np.linspace(0.0, r1['d1'], 3001); zz = np.linspace(za, min(zb, 24.0), 4001)
        # places equally spread in the label ln(b/eps), up to 15: at small shifts it runs fast in z, and m grows like b
        lab = lambda z: b(z)[6]-X(z, q2.sol)+s.Xp0
        q = np.array([lab(z) for z in zz]); i = np.argmax(~(q < 15.0)) or len(q); i = max(i, 2)
        zz = np.unique(np.concatenate((np.interp(np.arange(q[0], q[i-1], 0.004), q[:i], zz[:i]), zz[:i:4]))); zz[0] = za
        zz = zz[np.concatenate(([True], np.diff(zz) > 1e-7))]
        rows = []
        for d in da:
            w = a(d); zp, l, k, A, P = loc(w, d, e-d); r = np.exp(w[6]); rows.append((d, r, w[7], 0.5*(zp*l+2*P/zp)/r, r*(1-A)/2, 0.5*(zp*l-2*P/zp), w[6]-X(d, q1.sol)+s.Xp0))
        s.ta = np.array(rows); rows = []
        for z in zz:
            zm = np.exp(-z); w = b(z); zp, l, k, A, P = loc(w, e-zm, zm); r = np.exp(w[6])
            rows.append((z, r, w[7], 0.5*(zp*l+2*P/zp)/r, r*(1-A)/2, 0.5*(zp*l-2*P/zp), w[6]-X(z, q2.sol)+s.Xp0))
        s.tb = np.array(rows)                              # last column: ln(b/eps)
        s.beps = np.exp(-s.Xp0)                            # b of the smallest shell in the unit used
        s.lba, s.lbb = CubicSpline(da, s.ta[:, 6]), CubicSpline(zz, s.tb[:, 6])

    def outside(s, ratio):
        """everything for b_0/eps = ratio; lengths in units b_0 = 1"""
        L = np.log(ratio); u = 1/(ratio*s.beps)            # unit change: r(b_0 units) = r*u
        mk = lambda t, k: Seg('w', t[:k, 0], t[:k, 1]*u, t[:k, 2], t[:k, 3]/u, t[:k, 4]*u, t[:k, 5])
        sa = mk(s.ta, len(s.ta))
        if L <= s.ta[-1, 6]:
            q = brentq(lambda d: s.lba(d)-L, 0, s.ta[-1, 0], xtol=1e-14); segs, ends = [sa], [(0.0, q)]
        else:
            q = brentq(lambda z: s.lbb(z)-L, s.tb[0, 0], s.tb[-1, 0], xtol=1e-13)
            k = min(len(s.tb), np.searchsorted(s.tb[:, 0], q)+8); sb = mk(s.tb, k)
            segs, ends = [sa, sb], [(0.0, s.ta[-1, 0]), (s.tb[0, 0], q)]
        g, m, _, _ = segs[-1].at(q)
        # time zero as in the uncut case: the outermost shell passes r = 1 when v = 0 there
        o = Outside(segs, ends, m, g, 1.0, -rstar(1.0, m)); o.r0 = u
        o.b_in = 1/segs[0].at(0.0)[0]
        return o

    def slice_(s, o, w, clock=False):
        """flat centre up to the smallest shell at its phase w (> 0: on the way out), r = (1 + w^2)/u2"""
        sg = o.segs[0]; r = sg.radius(0.0, w)
        ex = [1.0, 0.0, 1.0, 0.0] if clock else None
        out = o.through(0, 0.0, r, 0.0, r**3/3, ex, outgoing=w > 0)
        return (r,)+out


if __name__ == '__main__':
    kap = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
    c = CaseA(kap); M = c.M; cn = c.S.cone()[0]; X0 = np.exp(cn[0]); Tp = c.S.T(X0, cn[1]/X0**2)
    fr, hu = c.free(), c.hung(); k = CoreA(c)
    print('ECS3 case A with a smooth core, shift %.2f: shells smaller than eps left out' % kap)
    print(' the one slice with a smooth centre at two far times, against the slice without pull and the slice held at p of the case with the point')
    ref = {}
    for dT in (1.0, 10.0):
        T = Tp+dT*M; ref[dT] = [c.at(q, c.find(q, T, -20, 45))[2] for q in (fr, hu)]
    tc0 = {dT: np.exp(-c.find(fr, Tp+dT*M, -20, 45)) for dT in (1.0, 10.0)}   # where the slice without pull meets p's first light cone
    for ratio in (10, 100, 1000, 10000, 100000)+((1000000,) if kap < 0.05 else ()):
        o = k.outside(ratio); txt = ''; chk = None
        for dT in (1.0, 10.0):
            if ratio > 1e5 and dT > 1: txt += '   T_p + %2.0f M: not run (slow, and not needed)' % dT; continue
            T = Tp+dT*M; f = lambda w: k.slice_(o, w)[4]-T; o.rtol = 1e-7        # roughly first
            W = lambda a: np.sqrt(np.expm1(a))             # a = ln(r/closest approach) of the smallest shell
            a0 = np.log(tc0[dT]*roots(*o.segs[0].at(0.0)[:2])[0]); lo, hi = max(a0-0.3, 1e-4), max(a0, 0.0)+0.3
            try:
                while f(W(lo)) > 0 and lo > 1e-6: lo = max(lo-1.0, 1e-4) if lo > 1e-4 else 1e-6
                while f(W(hi)) < 0: hi += 0.7
                a = brentq(lambda a: f(W(a)), lo, hi, xtol=1e-5)
            except (ValueError, RuntimeError):             # so large a core that its smallest shell has not turned by then
                txt += '   T_p + %2.0f M: smallest shell not yet on its way out' % dT; continue
            # then two fine slices beside it and one on the line through them; what is left of the miss in T is taken out with their slope
            o.rtol = 1e-9; z0, z1 = k.slice_(o, W(a)), k.slice_(o, W(a+1e-4)); a += 1e-4*(T-z0[4])/(z1[4]-z0[4]); w = W(a); z = k.slice_(o, w)
            C = z[3]+(T-z[4])*(z1[3]-z0[3])/(z1[4]-z0[4]); Cf, Ch = ref[dT]
            txt += '   T_p + %2.0f M: C/M^2 %+.8f, gap %.3e of the way to the held slice' % (dT, C/M**2, abs(C-Cf)/abs(Ch-Cf))
            # the clock's own equation on one of them
            if ratio in (100, 10000) and dT == 1.0:
                h = 0.03; q = [k.slice_(o, W(a+j*h)) for j in (-2, -1, 1, 2)]
                g0 = o.segs[0].at(0.0)[0]
                # own time at the centre: the smallest shell runs on a straight line r^2 = 1/g^2 + t^2
                D = lambda y: (y[0]-8*y[1]+8*y[2]-y[3])/(12*h)
                rate = D([np.sqrt(x[0]**2-1/g0**2) for x in q])/D([x[4] for x in q])
                z = k.slice_(o, w, clock=True); Y = z[6]
                N1 = 1/c.N_far.__func__(type('o', (), dict(M=o.M))(), z[1], z[2], Y[0], Y[1]); N2 = 1/c.N_far.__func__(type('o', (), dict(M=o.M))(), z[1], z[2], Y[2], Y[3])
                chk = '      check at eps = b_0/%d: dt_c/dT from two slices %.7f, clock\'s equation %.7f, without the gas pressure %.7f' % (ratio, rate, N1, N2)
        print('   eps = b_0/%-6d mass %.8f of the uncut one' % (ratio, o.M/M)+txt, flush=True)
        if chk: print(chk)
    print('   uncut: without pull C/M^2 %+.8f and %+.8f;  held at p %+.8f and %+.8f' % (ref[1.0][0]/M**2, ref[10.0][0]/M**2, ref[1.0][1]/M**2, ref[10.0][1]/M**2))
