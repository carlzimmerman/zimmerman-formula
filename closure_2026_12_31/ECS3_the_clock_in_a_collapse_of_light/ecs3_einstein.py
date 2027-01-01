"""
ECS3 L1: do Einstein's equations hold?  This program sees only the metric, as numbers:
   the paper's chart   ds^2 = r^2(-V ds^2 - 2 ds dy + dOmega^2),  r = e^{-s}/R(y)                 [V, R]
   the one-chart form  ds^2 = r^2(-V dx^2 + 2 Q dx dy - A dy^2 + dOmega^2),  r = e^x              [V, Q, A], regular on both cones of p
It builds the curvature from finite differences of the metric, traces the particles itself by Hamilton's equations in that
metric, starting at rest in y on the sheet of turning, and adds up their stress from the spreading of neighbouring paths
(labels s0; amount per label e^{-2 s0} a_turn, a_turn = h0/R_turn^2).  Nothing is fitted.
argument  half : sabotage S3, the angular pressure of the gas halved
"""
import sys
import numpy as np
from ecs3_lib import *
from ecs3_tables import *

HALF = 0.5 if 'half' in sys.argv else 1.0
e = E0
TH = 1.1
D1 = np.array([1/280., -4/105., 1/5., -4/5., 0, 4/5., -1/5., 4/105., -1/280.])          # 8th order
D2 = np.array([-1/560., 8/315., -1/5., 8/5., -205/72., 8/5., -1/5., 8/315., -1/560.])


def g_paper(W, s, th):
    V, R = W; r2 = np.exp(-2*s)/R**2
    G = np.zeros((4, 4)); G[0, 0] = -r2*V; G[0, 1] = G[1, 0] = -r2; G[2, 2] = r2; G[3, 3] = r2*np.sin(th)**2
    return G


def g_one(W, x, th):
    V, Q, A = W; r2 = np.exp(2*x)
    G = np.zeros((4, 4)); G[0, 0] = -r2*V; G[0, 1] = G[1, 0] = r2*Q; G[1, 1] = -r2*A; G[2, 2] = r2; G[3, 3] = r2*np.sin(th)**2
    return G


def curvature(gf, W, u0, hy, hu=0.02, ht=0.02):
    """Einstein tensor; W: dict j -> metric numbers at y0 + j hy; u0 = s or x"""
    g = lambda J: gf(W[J[1]], u0+J[0]*hu, TH+J[2]*ht)
    h = [hu, hy, ht]
    g0 = g((0, 0, 0))
    d = np.zeros((4, 4, 4)); dd = np.zeros((4, 4, 4, 4))
    for c in range(3):
        for j in range(-4, 5):
            J = [0, 0, 0]; J[c] = j; m = g(J)
            d[c] += D1[j+4]*m/h[c]; dd[c, c] += D2[j+4]*m/h[c]**2
        for c2 in range(c+1, 3):
            m = np.zeros((4, 4))
            for j in range(-4, 5):
                for j2 in range(-4, 5):
                    if j and j2:
                        J = [0, 0, 0]; J[c] = j; J[c2] = j2
                        m += D1[j+4]*D1[j2+4]*g(J)
            dd[c, c2] = dd[c2, c] = m/(h[c]*h[c2])
    gi = np.linalg.inv(g0)
    Gl = 0.5*(np.einsum('bac->abc', d)+np.einsum('cab->abc', d)-d)              # Gamma_{a,bc}
    Gu = np.einsum('ad,dbc->abc', gi, Gl)
    Ri = 0.5*(np.einsum('bcaf->abcf', dd)+np.einsum('afbc->abcf', dd)-np.einsum('acbf->abcf', dd)-np.einsum('bfac->abcf', dd)) \
        + np.einsum('dbc,daf->abcf', Gl, Gu)-np.einsum('dbf,dac->abcf', Gl, Gu)
    Rc = np.einsum('ac,abcf->bf', gi, Ri)
    return Rc-0.5*np.einsum('ab,ab', gi, Rc)*g0


class Oracle:
    """metric numbers on one region: integrates the radial equations to any y asked for"""
    def __init__(s, f, y0, Y0, out):
        s.f, s.y0, s.Y0, s.out = f, y0, np.array(Y0, float), out
    def at(s, y):
        return s.Y0 if y == s.y0 else ode(s.f, s.y0, y, s.Y0, rtol=3e-14, atol=1e-16).y[:, -1]
    def __call__(s, y):
        return s.out(s.at(y))
    def table(s, ys):
        up = np.sort(ys[ys > s.y0]); dn = np.sort(ys[ys <= s.y0])[::-1]
        res = []
        for part in (dn, up):
            Y = s.Y0; y = s.y0; o = []
            for q in part:
                if q != y: Y = ode(s.f, y, q, Y, rtol=3e-14, atol=1e-16).y[:, -1]; y = q
                o.append(s.out(Y))
            res.append(np.array(o))
        return np.concatenate((dn[::-1], up)), np.vstack([q for q in (res[0][::-1], res[1]) if len(q)])


def trace_paper(Vf, dVf, lRf, dlf, start, yend, sign):
    """H = g^{ab}p_a p_b/2, J = 1, in the paper's chart; state s, y, p_s, p_y"""
    def f(la, Y):
        s, y, a, b = Y
        ir2 = np.exp(2*s+2*lRf(y)); V = Vf(y)
        H = 0.5*(-2*a*b+V*b*b+1)
        return [sign*ir2*(-b), sign*ir2*(-a+V*b), -sign*2*ir2*H, -sign*ir2*(0.5*dVf(y)*b*b+2*dlf(y)*H)]
    ev = lambda la, Y: Y[1]-yend
    ev.terminal = True
    return ode(f, 0.0, 1e9, start, events=ev, rtol=1e-12, atol=1e-15, dense=True)


def trace_one(sp, start, yend, sign):
    """the same in the one-chart form; state x, y, p_x, p_y;  inverse metric r^-2 [[A, Q], [Q, V]]"""
    V, Q, A = sp; dV, dQ, dA = [q.derivative() for q in sp]
    def f(la, Y):
        x, y, a, b = Y
        ir2 = np.exp(-2*x)
        H = 0.5*(A(y)*a*a+2*Q(y)*a*b+V(y)*b*b+1)
        return [sign*ir2*(A(y)*a+Q(y)*b), sign*ir2*(Q(y)*a+V(y)*b), sign*2*ir2*H,
                -sign*ir2*0.5*(dA(y)*a*a+2*dQ(y)*a*b+dV(y)*b*b)]
    ev = lambda la, Y: Y[1]-yend
    ev.terminal = True
    return ode(f, 0.0, 1e9, start, events=ev, rtol=1e-12, atol=1e-15, dense=True)


def on_path(sol, y):
    yy = sol.y[1]; sg = np.sign(yy[-1]-yy[0])
    i = min(max(np.searchsorted(sg*yy, sg*y), 1), len(yy)-1)
    f = lambda q: sol.sol(q)[1]-y
    a, b = sol.t[i-1], sol.t[i]
    if f(a) == 0: return sol.sol(a)
    if f(a)*f(b) > 0: return sol.sol(a if abs(f(a)) < abs(f(b)) else b)
    return sol.sol(brentq(f, a, b, xtol=1e-16, rtol=1e-14))


def stress(u_here, lab, pa, pb, r2, vy, N0):
    """8 pi T_ab (lower) of one stream: label lab here, dy/dlambda = vy"""
    w = 2*N0*np.exp(-2*lab)/(r2*r2*abs(vy))
    T = np.zeros((4, 4))
    T[0, 0] = w*pa*pa; T[0, 1] = T[1, 0] = w*pa*pb; T[1, 1] = w*pb*pb
    T[2, 2] = w*0.5*HALF; T[3, 3] = T[2, 2]*np.sin(TH)**2
    return T


def st_paper(st, W, s, N0):
    V, R = W; r2 = np.exp(-2*s)/R**2
    return stress(s, s-st[0], st[2], st[3], r2, (-st[2]+V*st[3])/r2, N0)


def st_one(st, W, x, N0):
    V, Q, A = W; r2 = np.exp(2*x)
    return stress(x, -(x-st[0]), st[2], st[3], r2, (Q*st[2]+V*st[3])/r2, N0)


worst = 0.0
def report(tag, y, G, T, names):
    global worst
    comp = [(0, 0), (0, 1), (1, 1), (2, 2), (3, 3), (0, 2), (1, 2)]
    sc = max(abs(G[i, j]) for i, j in comp[:4])
    res = max(abs(G[i, j]-T[i, j])/sc for i, j in comp)
    worst = max(worst, res)
    print('   %-30s y %9.5f   G_%s %+.5e  G_%s %+.5e  G_yy %+.5e  G_th %+.5e   largest miss %.1e' %
          (tag, y, names[0], G[0, 0], names[1], G[0, 1], G[1, 1], G[2, 2], res))


def case(kap, both):
    h0 = amount_for(kap); r1 = region1(h0); c = r1['c']; yt = -1-np.sqrt(1+e*e)
    N0 = h0/yt**2
    print('shift %.2f, %s: amount a_turn %.9f, sheet of turning y = %.4f, past cone of p y = %.6f' %
          (kap, 'two streams' if both else 'one stream', h0/9, yt, c))
    # region 1, first in d from the sheet, then in y
    L = np.log(h0); d1 = 0.4*e
    def fd(d, Y):
        zp = e+d; zm = e-d
        l, k, A, Q = alg1(zp*zm, zp, zm, np.exp(Y[0]), np.exp(Y[1])/zm, np.exp(Y[1]), e)
        dy = -d/k
        return [-(2/k)*(1/zp-d*l), -(2/k)*(-1/zm-d*l), dy, -l*dy]
    s0 = ode(fd, 0.0, d1, [L, L, yt, np.log(-yt)], rtol=3e-14, atol=1e-16).y[:, -1]
    def fy(y, Y):
        V, a, b, lR = Y
        d = np.sqrt(e*e-V); zp = e+d; zm = V/zp
        l, k, A, Q = alg1(V, zp, zm, np.exp(a), np.exp(b)/zm, np.exp(b), e)
        return [2*k, 2*(1/(d*zp)-l), 2*(-1/(d*zm)-l), -l]
    orc = Oracle(fy, s0[2], [e*e-d1*d1, s0[0], s0[1], s0[3]], lambda Y: (Y[0], np.exp(Y[3])))
    # V and ln R as splines in sqrt(y - yt), even at the sheet
    w = np.linspace(0.0, 1.0, 4001)[1:]*np.sqrt(c-1e-7-yt)
    ys = yt+w**2; ys = ys[ys > yt+1e-5]
    Y, TT = orc.table(ys)
    W = np.concatenate(([0.0], np.sqrt(Y-yt)))
    bc = ((1, 0.0), 'not-a-knot')
    qV = CubicSpline(W, np.concatenate(([e*e], TT[:, 0])), bc_type=bc); qL = CubicSpline(W, np.concatenate(([np.log(-yt)], np.log(TT[:, 1]))), bc_type=bc)
    ww = lambda y: np.sqrt(max(y-yt, 0.0))
    dq = lambda q: (lambda y: 0.5*float(q(ww(y), 2)) if ww(y) < 2e-3 else float(q(ww(y), 1))/(2*ww(y)))
    Vf = lambda y: float(qV(ww(y))); Lf = lambda y: float(qL(ww(y)))
    start = [0.0, yt, -e, -1/e]
    out_p = trace_paper(Vf, dq(qV), Lf, dq(qL), start, c-2e-7, 1)
    in_p = trace_paper(Vf, dq(qV), Lf, dq(qL), start, yt+0.985*(c-yt), -1)
    for fr in (0.001, 0.01, 0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.97):
        y = yt+fr*(c-yt)
        hy = min(0.02, 0.12*(y-yt), 0.12*(c-y))
        Wd = {j: orc(y+j*hy) for j in range(-4, 5)}
        G = curvature(g_paper, Wd, 0.3, hy)
        report('inside, paper\'s chart', y, G, st_paper(on_path(out_p, y), Wd[0], 0.3, N0)+st_paper(on_path(in_p, y), Wd[0], 0.3, N0), ('ss', 'sy'))
    # region 2
    oc = lambda Y: ((Y[1]**2-1)/Y[0], Y[1], Y[0])
    lc = r1['lc']
    if not both:
        t2 = region2A(kap); wid = t2['width']; ym = None
        f = lambda y, Y: list(rhs2A(y, Y[:3]))+[-Y[0]/(1+Y[1]) if 1+Y[1] > 1e-12 else 0.0]
        o2 = Oracle(f, c, [2*lc, 1.0, np.log((1-kap)/(4*e)), r1['LRc']], lambda Y: oc(Y)+(np.exp(Y[3]),))
        ylast = c+wid-2e-4*wid
    else:
        q = q_for(kap); sB, chi = region2B(q); half = sB.y[5, -1]; ym = c+half; wid = 2*half
        LH = np.log(mid_H(q))
        o2 = Oracle(rhs2B, ym, [1/(2*q), 0.0, LH, LH, 0.0], lambda Y: oc(Y)+(np.exp(Y[4]),))
        ya = c+1e-5
        o2.Y0[4] += r1['LRc']-lc*(ya-c)-np.log(o2(ya)[3])                         # ln R joined at p's past cone
        ylast = c+wid-2e-4*wid
        print('   mirror moment y = %.6f, first light cone of p y = %.6f, its shift %.6f, depth at the mirror moment %.6f' % (ym, c+wid, chi, 1-1/(2*q)))
    yb = np.linspace(c+1e-7, ylast, 6001)
    yy, TT = o2.table(yb)
    sp = [CubicSpline(yy, TT[:, i]) for i in range(3)]
    # the outgoing particle over p's past cone: a straight step of 3e-7 in y, then p_y from the null condition
    s_, y_, a_, b_ = out_p.y[:, -1]
    dy = yy[0]-y_
    s1 = s_+dy*(-b_)/(-a_+Vf(y_)*b_); V1, Q1, A1, R1 = o2(yy[0]); l1 = A1/(1+Q1)
    b1 = -1/(-a_+np.sqrt(a_*a_-V1))
    x1 = -s1-np.log(R1)
    o_p = trace_one(sp, [x1, yy[0], -a_, b1+l1*a_], yy[-2], 1)
    if both:
        S1 = on_path(o_p, ym)
        # second stream: the mirror image, p^x -> -p^x, p^y kept, at the mirror moment
        Vm, Qm, Am, Rm = o2(ym)
        ux, uy = Am*S1[2]+Qm*S1[3], Qm*S1[2]+Vm*S1[3]
        ux = -ux
        st2 = [S1[0], ym, -Vm*ux+Qm*uy, Qm*ux-Am*uy]
        up = trace_one(sp, st2, yy[-2], 1); dn = trace_one(sp, st2, yy[1], -1)
    for fr in (0.01, 0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.97, 0.99):
        y = c+fr*wid
        hy = min(0.02, 0.12*(y-c), 0.12*(c+wid-y))
        Wd = {j: o2(y+j*hy) for j in range(-4, 5)}
        w0 = Wd[0][:3]
        S = on_path(o_p, y)
        T = st_one(S, w0, 0.3, N0)
        S2 = None
        if both:
            S2 = on_path(up if y > ym else dn, y) if abs(y-ym) > 1e-9 else np.array(st2)
            T = T+st_one(S2, w0, 0.3, N0)
        report('between p\'s cones, one chart', y, curvature(g_one, {j: Wd[j][:3] for j in Wd}, 0.3, hy), T, ('xx', 'xy'))
        if fr in (0.1, 0.5, 0.8):
            V, Q, A, R = Wd[0]; l = A/(1+Q); s = -0.3-np.log(R)
            def to_paper(P): return [-P[0]-np.log(R), P[1], -P[2], P[3]+l*P[2]]          # p_s = -p_x, p_y|s = p_y|x + l p_x
            T = st_paper(to_paper(S), (V, R), s, N0)
            if both: T = T+st_paper(to_paper(S2), (V, R), s, N0)
            report('between p\'s cones, paper\'s', y, curvature(g_paper, {j: (Wd[j][0], Wd[j][3]) for j in Wd}, s, hy), T, ('ss', 'sy'))


if __name__ == '__main__':
    print('ECS3 L1: Einstein tensor of the metric against the stress of traced particles%s' % ('   SABOTAGE S3: angular pressure halved' if HALF != 1 else ''))
    for kap, both in ((0.5, False), (0.2, False), (0.5, True), (0.2, True)):
        case(kap, both)
    print('largest miss anywhere, relative to the largest term at that place: %.2e   line 1e-5: %s' % (worst, 'HOLDS' if worst < 1e-5 else 'MISSED'))
