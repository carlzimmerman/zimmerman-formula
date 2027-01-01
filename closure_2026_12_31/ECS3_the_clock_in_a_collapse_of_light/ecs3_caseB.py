"""
ECS3 case B: two self-similar streams with equal shifts (Paper III, Theorem 9.3, the "matched sphere"); its own mirror image in time.
Cut: both streams end with a last shell; the two last shells cross at the mirror moment at r = 1 (place S0).  Outside one of them a
single stream is left (ecs3_edge.py), outside both it is empty.  Units r(S0) = 1; time zero = mirror moment, so T_p = 0 and C_p = 0
if the mirror moment is the only even cone through p.
Everything is computed on the later half (T > 0); the slices before the meeting are the mirror images (T -> -T, C -> -C).
Names on the later half: "first" = outgoing stream, "second" = infalling stream; the edge is the last shell of the second.
"""
import warnings
import numpy as np
from scipy.interpolate import CubicSpline
from ecs3_lib import *
from ecs3_tables import *
from ecs3_caseA import CaseA
from ecs3_edge import *
warnings.filterwarnings('ignore')
BIG = 1e4                                                 # shells with g r above this move as radial light to 1e-8


def knots(wend, n):
    """places between the mirror moment (w = 0) and p's first light cone: the gas changes over one unit of w near the mirror moment and only
    slowly further out, and the cone is at w = 2555 for shift 0.01"""
    a = min(20.0, wend); k = np.linspace(0, a, n)
    return np.concatenate((k, a*(wend/a)**np.linspace(0, 1, n)[1:])) if wend > a else k


class CaseB:
    def __init__(s, kap, half=1.0, fine=1):
        s.kap = kap; s.e = e = E0; s.hf = half; s.fine = fine  # half = 0.5: sabotage S1, matter term halved;  fine = 2: twice as many places in every table
        s.q = q_for(kap); sB, s.chi = region2B(s.q); s.sB = sB
        s.half = sB.y[5, -1]; s.Am = 1/(2*s.q); s.M = (1-s.Am)/2; s.mu = 1-s.Am
        s.wend = sB.t[-1]
        s.A1 = CaseA(kap, half)                                  # region 1 (and the clock through it) is that of case A with the same shift
        s.in_ = s.A1.start_inner()                         # N, W, N', W', volume on p's last closing ray, |t_c| = 1
        w = knots(s.wend, 12000*fine+1); Y = sB.sol(w)
        kp = np.concatenate(([True], np.diff(Y[5]) > 1e-15))
        s.sp = [CubicSpline(Y[5][kp], Y[i][kp]) for i in range(4)]; s.ymax = Y[5][kp][-1]
        s.edge()

    # ---- gas between p's cones at y (0 = mirror moment, + = later)
    def gas(s, y):
        a = min(abs(y), s.ymax); A, Q, L1, L2 = [float(f(a)) for f in s.sp]
        Q = min(max(Q, -1+1e-13), 0.0)
        if y < 0: Q, L1, L2 = -Q, L2, L1
        V = (Q*Q-1)/A; d = np.sqrt(s.e**2-V); z = s.e+d
        # first: e^sig1 = z sqrt(A)/(1+Q); second: e^-sig2 = z sqrt(A)/(1-Q)
        return A, Q, np.exp(L1)/d, np.exp(L2)/d, z*np.sqrt(A)/(1+Q), (1-Q)/(z*np.sqrt(A))

    def orbit_rhs(s, x, Y):
        """slices between the cones: y, n, volume/r^3, then the clock: N, W, N', W'"""
        y, n, v = Y[:3]
        A, Q, C1, C2, b1, b2 = s.gas(y)
        sA = np.sqrt(A); E = np.sqrt(A+n*n); bn = (E+n)/sA              # e^nu
        r1, r2 = bn/b1, bn/b2                                          # e^(nu-sig)
        fl = 0.5*C1*(r1*r1-1/(r1*r1))+0.5*C2*(r2*r2-1/(r2*r2))
        out = [(Q+n/E)/A, -2*n-s.hf*fl/(2*E), -3*v+1/E]
        if len(Y) > 3:
            sr = 0.5*C1*(r1*r1+2+1/(r1*r1))+0.5*C2*(r2*r2+2+1/(r2*r2))  # 2 sum C cosh^2
            for j, w in ((3, 1.0), (5, 0.5)):
                N, W = Y[j], Y[j+1]; out += [W/E, (6*n*n+w*sr)*N/E-W]
        return out

    def edge(s):
        """tables along the last shell of the second stream, from S0 to p's first light cone and on to the sheet where the gas turns"""
        e = s.e
        def f(w, Y):                                       # x = ln r, t (swept angle of the crossing stream), U
            A, Q, L1, L2, LR, y = s.sB.sol(w); Q = max(Q, -1+1e-15)
            V = (Q*Q-1)/A; d = np.sqrt(e*e-V); z = e+d; sA = np.sqrt(A)
            b1, b2 = z*sA/(1+Q), (1-Q)/(z*sA); dy = (1-Q*Q)/(2*A)
            ch, sh = 0.5*(b2+1/b2), 0.5*(b2-1/b2); den = ch+Q*sh
            return [dy*A*sh/den, dy*0.5*(b1/b2+b2/b1)*sA/den, dy*np.exp(Y[0])/(b2*den)]
        so = ode(f, 0.0, s.wend, [0.0, 0.0, 0.0], rtol=1e-12, atol=1e-14, dense=True)
        ww = knots(s.wend, 6000*s.fine+1); rows = []
        for w in ww:
            A, Q, L1, L2, LR, y = s.sB.sol(w); Q = max(Q, -1+1e-15); V = (Q*Q-1)/A; d = np.sqrt(e*e-V); z = e+d; sA = np.sqrt(A)
            b1 = z*sA/(1+Q); x, t, U = so.sol(w); r = np.exp(x)
            rows.append((w, r, t, U, 0.5*sA*(b1+1/b1)/r, r*(1-A)/2, 0.5*sA*(b1-1/b1), y))
        s.t2 = np.array(rows); x0, t0, U0 = so.y[:, -1]
        r1 = s.A1.r1; a, b = r1['a'].sol, r1['b'].sol
        def loc(w, d, zm):
            zp = e+d; l, k, A, Q = alg1(zp*zm, zp, zm, np.exp(w[2]), np.exp(w[3]-np.log(zm)), np.exp(w[3]), e); return zp, l, k, A, 0.5*(1+Q)
        def g(w, d, zm, x):
            zp, l, k, A, P = loc(w, d, zm)
            return [0.5*(zp*l-2*P/zp)/(-k), (zp*zp+zm*zm)/(2*zp*zm)/k, np.exp(x)*zp/(2*P*k)]
        za, zb = r1['z1'], min(r1['b'].t[-1], 25.0)
        q1 = ode(lambda z, Y: [np.exp(-z)*k for k in g(b(z), e-np.exp(-z), np.exp(-z), Y[0])], zb, za, [x0, 0.0, U0], rtol=1e-12, atol=1e-14, dense=True)
        q2 = ode(lambda d, Y: g(a(d), d, e-d, Y[0]), r1['d1'], 0.0, q1.y[:, -1], rtol=1e-12, atol=1e-14, dense=True)
        def table(lab, sol, fw, zmf):
            rows = []
            for q in lab:
                w = fw(q); zm = zmf(q); d = e-zm; zp, l, k, A, P = loc(w, d, zm); x, t, U = sol(q); r = np.exp(x)
                rows.append((q, r, t, U, 0.5*(zm*l+2*P/zm)/r, r*(1-A)/2, -0.5*(zm*l-2*P/zm), d))
            return np.array(rows)
        s.t3 = table(np.linspace(zb, za, 6000*s.fine+1), q1.sol, b, lambda z: np.exp(-z))
        s.t4 = table(np.linspace(r1['d1'], 0.0, 3000*s.fine+1), q2.sol, a, lambda d: e-d)
        # stretches, from the inside out
        segs, ends, names = [], [], []
        def add(kind, t, nm):
            if len(t) < 6: return
            segs.append(Seg(kind, t[:, 0], t[:, 1], t[:, 3] if kind == 'light' else t[:, 2], t[:, 4], t[:, 5], t[:, 6])); names.append(nm)
        add('direct', s.t4, 4); ends.append((0.0, r1['d1']))
        gr = s.t3[:, 1]*s.t3[:, 4]; i = np.argmax(gr < BIG)           # t3 runs from the cone outwards in label zb -> za
        add('direct', s.t3[i-3:], 3); ends.append((za, s.t3[i, 0]))
        add('light', s.t3[:i+4], 3); ends.append((s.t3[i, 0], zb))
        gr = s.t2[:, 1]*s.t2[:, 4]; j = np.argmax(gr > BIG)
        add('light', s.t2[j-3:], 2); ends.append((s.wend, s.t2[j, 0]))
        add('direct', s.t2[:j+4], 2); ends.append((s.t2[j, 0], 0.0))
        s.out = Outside(segs, ends, s.M, s.t2[0, 4], 1.0, 0.0); s.names = names
        s.rturn = s.t4[-1, 1]; s.iL = (i, j)

    # ---- where a slice meets the edge
    def place2(s, y):
        """label w, radius and stretch for a meeting between the mirror moment and p's first light cone, at y > 0"""
        w = brentq(lambda q: float(s.sB.sol(q)[5])-y, 0.0, s.wend, xtol=1e-19, rtol=1e-15)
        r = np.exp(float(CubicSpline(s.t2[:, 0], np.log(s.t2[:, 1]))(w))); k = 4 if w < s.t2[s.iL[1], 0] else 3
        return k, w, r

    def free_orbit(s):
        """slices with a smooth centre on the later half, between p's first light cone and the mirror cone: x = ln(r/t_c), y falls from +half"""
        if not hasattr(s, 'fo'):
            r1 = s.A1.r1; I = s.in_; xH, nH = r1['xH'], r1['nH']
            # followed on the earlier half (mirror image)
            s.fo = ode(s.orbit_rhs, xH, xH+45.0, [-s.half+1e-12, nH, I[4]/np.exp(3*xH), I[0], I[1], I[2], I[3]], rtol=1e-13, atol=1e-16, dense=True)
        return s.fo

    def held_orbit(s):
        """slices held at p: they leave p along its first light cone"""
        if not hasattr(s, 'ho'):
            W = 1e-10; A = s.gas(s.half)[0]; d = W/(6-s.chi); sm = np.sqrt(2/W); n = 0.5*(sm-A/sm); E = 0.5*(sm+A/sm)
            # volume near p: dV = r^2 dr/E with E ~ r^-(3-chi)
            s.ho = ode(s.orbit_rhs, 0.0, 45.0, [s.half-d, n, 1/(E*(6-s.chi))], rtol=1e-13, atol=1e-16, dense=True)
        return s.ho

    def free_at(s, kind, q, clock=False):
        """one slice with a smooth centre, T > 0.  kind 'between': meets the edge between the cones, x on the orbit = q;
        'zeta', 'd': meets it inside p's first light cone at that place (two charts); 'late': all the gas is on its way out, innermost shell at r = q"""
        e = s.e; r1 = s.A1.r1
        if kind == 'between':
            Y = s.free_orbit().sol(q); y = -Y[0]
            k, w, r = s.place2(y); tc = r/np.exp(q)
            o = s.out.through(k, w, r, -Y[1]*r*r, Y[2]*r**3, Y[3:] if clock else None)
        elif kind in ('zeta', 'd'):
            far = kind == 'zeta'
            t = s.t3 if far else s.t4; sol = (r1['b'] if far else r1['a']).sol
            r = np.exp(float(CubicSpline(t[:, 0][::-1], np.log(t[:, 1])[::-1])(q))); Y = sol(q); tc = r/np.exp(Y[4])
            k = 0 if not far else (1 if q < s.t3[s.iL[0], 0] else 2)
            o = s.out.through(k, q, r, -Y[5]*r*r, s.vol1(q, far)*(r/np.exp(Y[4]))**3, None)
        else:
            g, m, _, _ = s.out.segs[0].at(0.0); r = q
            tc = s.tc0+np.sqrt(r*r-1/g**2)-np.sqrt(s.rturn**2-1/g**2)
            o = s.out.through(0, 0.0, r, 0.0, r**3/3, [1.0, 0.0, 1.0, 0.0] if clock else None)
        return (tc,)+o                                     # tc, R, n, C, T, V, clock

    def vol1(s, q, far=False):
        """volume inside on the slice with a smooth centre, |t_c| = 1, up to the place q inside p's first light cone"""
        if not hasattr(s, 'v1'):
            r1 = s.A1.r1; e = s.e; a, b = r1['a'].sol, r1['b'].sol
            def f(Y, d, zm):
                zp = e+d; l, k, A, Q = alg1(zp*zm, zp, zm, np.exp(Y[2]), np.exp(Y[3]-np.log(zm)), np.exp(Y[3]), e)
                n = Y[5]; E = np.sqrt(A+n*n); return -(1/k)*A/(Q+n/E)*d*np.exp(3*Y[4])/E
            rt = 1/np.sqrt(1+e*e)
            p1 = ode(lambda d, V: [f(a(d), d, e-d)], 0.0, r1['d1'], [rt**3/3], dense=True)
            p2 = ode(lambda z, V: [np.exp(-z)*f(b(z), e-np.exp(-z), np.exp(-z))], r1['z1'], 25.0, [p1.y[0, -1]], dense=True)
            s.v1 = (p1.sol, p2.sol)
            s.tc0 = s.rturn*np.sqrt(1+e*e)                 # own time when the last shell of the second stream touches the sheet: r = t/2
        return float(s.v1[1 if far else 0](q)[0])

    def held_at(s, q):
        """the slice held at p, x on its orbit = q where it meets the edge"""
        Y = s.held_orbit().sol(q); k, w, r = s.place2(Y[0])
        return (r/np.exp(q),)+s.out.through(k, w, r, Y[1]*r*r, Y[2]*r**3)


if __name__ == '__main__':
    import time; t0 = time.time()
    print('ECS3 case B, two streams with equal shifts: the meeting (T_p = 0 and C_p = 0 by the mirror symmetry)')
    for kap in (0.9, 0.5, 0.2, 0.05, 0.01):
        c = CaseB(kap); k2 = 0.0; s0 = s_light(c.mu, 0.0); c.vol1(0.5)
        # even cones between p's cones: k + 3Q = 0
        ys = np.linspace(-c.half+1e-6, c.half-1e-6, 4001)
        def kq(y):
            A, Q, C1, C2, b1, b2 = c.gas(y); Di = (C1*b1*b1+C2*b2*b2)/A; Do = (C1/b1**2+C2/b2**2)/A
            return -Q+0.25*((1+Q)**2*Di-(1-Q)**2*Do)+3*Q
        K = np.array([kq(y) for y in ys]); nc = int(np.sum(K[:-1]*K[1:] < 0)+np.sum(K == 0))
        print('shift %.2f: shift on the first light cone %.8f, depth at the mirror moment %.8f, even cones through p: %d, power s %.8f, M = %.6f r(S0)' % (kap, c.chi, c.mu, nc, s0, c.M), flush=True)
        rows = []
        for x in (1.0, 2.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0):
            xH = c.A1.r1['xH']
            h = 0.02; q = [c.free_at('between', xH+x+j*h) for j in (-2, -1, 1, 2)]; z = c.free_at('between', xH+x, clock=True)
            D = lambda i: (q[0][i]-8*q[1][i]+8*q[2][i]-q[3][i])/(12*h)
            rate = D(0)/D(4)
            nf = CaseA.N_far.__get__(type('o', (), dict(M=c.M))())
            N1, N2 = 1/nf(z[1], z[2], z[6][0], z[6][1]), 1/nf(z[1], z[2], z[6][2], z[6][3])
            rows.append((x, z[0], rate, N1, N2))
            print('   own time left %.4e M  (T_p - T)/M %.6e  C/M^2 %+.7f   rate %.8f   clock %.8f   no S %.8f' % (z[0]/c.M, z[4]/c.M, -z[3]/c.M**2, rate, N1, N2), flush=True)
        r = np.array(rows); j = [k for k in range(len(r)) if abs(r[k, 2]/r[k, 3]-1) < 1e-6][-1]; i = int(np.argmin(np.abs(r[:, 0]-r[j, 0]+8)))      # as in case A
        sl = lambda k: np.log(r[i, k]/r[j, k])/np.log(r[i, 1]/r[j, 1])
        print('   (slices with x = %.0f and %.0f) power from the slices %.8f   from the clock %.8f   formula %.8f   off %.1e   |  no S %.6f (off %.1f per cent)   [%.0f s]' %
              (r[i, 0], r[j, 0], sl(2), sl(3), s0, abs(sl(2)/s0-1), sl(4), 100*(sl(4)/sl(2)-1), time.time()-t0), flush=True)
        # depth depends on y alone where both streams or the first one run; the last shell of the second stream passes every y
        d = [np.max(2*t[:, 5]/t[:, 1]) for t in (c.t2, c.t3, c.t4)]
        print('   depth 2m/r: at p when met %.6f;  deepest place on the slices between p\'s cones %.6f, inside p\'s last closing cone %.6f' % (c.mu, d[0], max(d[1:])), flush=True)
