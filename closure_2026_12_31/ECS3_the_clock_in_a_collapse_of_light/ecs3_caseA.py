"""
ECS3 case A: one self-similar stream of light that misses the centre (Paper III, Theorem 9.4), cut outside.
Units: the outermost shell crosses p's past light cone at r = 1; time zero = that cone (v = 0 is the last ray that closes on p).
All slices of one family are one orbit in L = -ln(scale), because the gas is self-similar.
"""
import numpy as np
from ecs3_lib import *


class CaseA:
    def __init__(s, kap, half=1.0):
        s.kap = kap; s.half = half
        s.h0 = amount_for(kap)
        s.r1 = region1(s.h0, half=half, dens=True)
        s.S = StreamA(kap); s.M = s.S.M; s.muc = s.S.muc; s.G = s.S.G; s.e = s.S.e

    # ---- local pieces along a slice, per unit ln b
    def local(s, X, n):
        S = s.S
        A = 1-S.muc/X; sA = np.sqrt(A)
        nu = np.arcsinh(n/sA); rd = S.rd(X); sg = np.arcsinh(rd/sA)
        rs = 1+S.e*rd                                     # r_sigma/r
        dl = rs/(S.G*X*np.cosh(nu-sg))                    # dl/(r d ln b)
        Cm = S.muc/(2*X*rs)                               # C of the stream
        return A, nu, sg, rs, dl, Cm

    def rhs(s, L, Y):
        """ln X, p = X^2 n, volume/b^3 (4 pi left out), then N, W = r N_l, and N, W without the gas pressure"""
        X = np.exp(Y[0]); n = Y[1]/X**2
        A, nu, sg, rs, dl, Cm = s.local(X, n)
        out = list(s.S.rhs(L, Y[:2], s.half))
        out.append(-3*Y[2]+X**3*dl)
        if len(Y) > 3:
            E = np.sqrt(A)*np.cosh(nu)
            for j, w in ((3, 2.0), (5, 1.0)):
                N, W = Y[j], Y[j+1]
                q = 6*n*n+w*Cm*np.cosh(nu-sg)**2
                out += [W*dl, (q*N-W*E)*dl]
        return out

    # ---- clock in the empty outside: factor N(infinity) for N, W at r = X
    def N_far(s, X, n, N, W):
        C = -X*X*n
        f = lambda u, Y: [-Y[1]/np.sqrt(1-2*s.M*u+C*C*u**4), -6*C*C*u*u*Y[0]/np.sqrt(1-2*s.M*u+C*C*u**4)]
        return ode(f, 1/X, 0.0, [N, W*X]).y[0, -1]

    def start_inner(s):
        """clock through region 1 on the slice with a smooth centre, N = 1 at the centre; then the state on p's past cone"""
        r1 = s.r1; e = s.e
        def f(d, Y, zm, x, n, LHp, LHm):
            zp = e+d; V = zp*zm
            Hp, Hm = np.exp(LHp), np.exp(LHm)
            l, k, A, Q = alg1(V, zp, zm, Hp, np.exp(LHm-np.log(zm)), Hm, e)
            sA = np.sqrt(A); nu = np.arcsinh(n/sA); E = sA*np.cosh(nu)
            sp = np.log(zp*sA/(1+Q)); sm = np.log(zm*sA/(1+Q))
            dxd = -(1/k)*A/(Q+np.tanh(nu))                # d * dx/dd
            # C+ + C- carry 1/d; keep d*C
            out = []
            c2 = Hp*np.cosh(nu-sp)**2+0.25*(np.exp(2*(nu-sm)+LHm)+2*Hm+np.exp(-2*(nu-sm)+LHm))     # d * sum C cosh^2
            for j, w in ((0, 2.0), (2, 1.0)):
                N, W = Y[j], Y[j+1]
                out += [dxd*d*W/E, dxd*((6*n*n*d+w*c2)*N/E-W*d)]
            # volume: dVol/dx = r^3/E
            out.append(dxd*d*np.exp(3*x)/E)
            return np.array(out)
        a, b = r1['a'].sol, r1['b'].sol
        rt = 1/np.sqrt(1+e*e)
        q1 = ode(lambda d, Y: f(d, Y, e-d, a(d)[4], a(d)[5], a(d)[2], a(d)[3]), 0.0, r1['d1'], [1.0, 0.0, 1.0, 0.0, rt**3/3], rtol=1e-11)
        def g(z, Y):
            zm = np.exp(-z); w = b(z)
            return zm*f(e-zm, Y, zm, w[4], w[5], w[2], w[3])
        q2 = ode(g, r1['z1'], r1['b'].t[-1], q1.y[:, -1], rtol=1e-11)
        return q2.y[:, -1]                                # N, W, N', W', volume (unit |t_c| = 1)

    # ---- the three families
    def before(s, Lmax=40.0, clock=False):
        """slices with a smooth centre before p; L = ln(1/r_H), t_c = -exp(-xH - L)"""
        r1 = s.r1
        I = s.start_inner()
        rH = np.exp(r1['xH'])
        Y0 = [0.0, r1['nH'], I[4]/rH**3]
        if clock: Y0 += [I[0], I[1], I[2], I[3]]
        return ode(s.rhs, 0.0, Lmax, Y0, rtol=1e-12, atol=1e-16, dense=True)

    def free(s, Lmax=70.0, L0=-34.0):
        """slices without pull after p: flat inside p's first light cone, met at r = t_c; L = -ln t_c, labels from e^L0 t_c"""
        # state at label b: ln X = -ln b (with t_c = 1)
        b = np.exp(L0)
        return ode(s.rhs, L0, Lmax, [-L0, 0.0, b**-3/3.0], rtol=1e-12, atol=1e-16, dense=True)

    def hung(s, Lmax=70.0, r0=1e-3):
        """slices held at p with pull r^2 n -> +1 at p (scale: c_p = 1); L = -ln sqrt(c_p)"""
        b0 = s.G*r0**5/(10*s.e)
        L0 = np.log(b0)
        return ode(s.rhs, L0, Lmax, [np.log(r0/b0), 1/b0**2, r0**5/5/b0**3], rtol=1e-12, atol=1e-16, dense=True)

    def at(s, sol, L):
        """X, n, C, T, dT/dL, volume inside the outermost shell for the slice at L"""
        Y = sol.sol(L); X = np.exp(Y[0]); n = Y[1]/X**2; C = -Y[1]
        d = s.rhs(L, Y[:3]); XL = X*d[0]; CL = -d[1]
        f = 1-s.muc/X; E = np.sqrt(f+n*n)
        tp = 1/(f*np.sqrt(1-f/(X*X*s.G**2)))
        dT = (tp-n/(f*E))*XL+vac_dTdC(X, n, s.M)*CL
        return X, n, C, s.S.T(X, n), dT, Y[2]

    def find(s, sol, T, lo, hi):
        """L at far time T (T falls with L on the free branch and on the hung branch; rises on the branch before)"""
        return brentq(lambda L: s.at(sol, L)[3]-T, lo, hi, xtol=1e-13)


def vac_vol_diff(X1, C1, X2, C2, M):
    """volume/(4 pi) outside: slice 1 from X1 minus slice 2 from X2, out to infinity (C of both given)"""
    E = lambda C: (lambda u: np.sqrt(1-2*M*u+C*C*u**4))
    E1, E2 = E(C1), E(C2)
    X = max(X1, X2)
    s = 0.0
    if X1 < X: s += gl(lambda r: r*r/E1(1/r), X1, X, 40)
    if X2 < X: s -= gl(lambda r: r*r/E2(1/r), X2, X, 40)
    g = lambda u: (C2*C2-C1*C1)/(E1(u)*E2(u)*(E1(u)+E2(u)))
    ed = [0.0]+[2.0**(-k)/X for k in range(24, -1, -1)]
    return s+sum(gl(g, a, b) for a, b in zip(ed[:-1], ed[1:]))


if __name__ == '__main__':
    print('ECS3 case A, before the meeting.  M = mass seen from far; time zero = last ray that closes on p')
    print(' shift   a_turn/a*   r/b on cone   depth there    n there     power s     T_p/M        C_p/M^2')
    hs = 0.27924096744927
    keep = {}
    for kap in (0.9, 0.5, 0.2, 0.05, 0.01):
        c = CaseA(kap); keep[kap] = c
        cn = c.S.cone()
        assert len(cn) == 1
        X = np.exp(cn[0][0]); n = cn[0][1]/X**2; mu = c.muc/X; s0 = s_light(mu, n*n)
        c.X, c.n, c.s, c.Tp, c.Cp = X, n, s0, c.S.T(X, n), -X*X*n
        print(' %5.2f   %.7f   %.8f   %.8f   %.8f   %.8f   %.8f   %.7f' % (kap, c.h0/hs, X, mu, n, s0, c.Tp/c.M, c.Cp/c.M**2))
    print()
    print('slices from the smooth centre: L = ln(size of the gas / r where the slice meets the last closing ray)')
    print('"rate": dt_c/dT from the slices alone;  "clock": N(centre)/N(far) from the clock\'s equation;  "no S": the same with the gas pressure left out (S2)')
    for kap, c in keep.items():
        sol = c.before(44.0, clock=True); c.b4 = sol
        print('shift %.2f' % kap)
        rows = []
        for L in (0.5, 1, 2, 4, 8, 12, 16, 20, 30, 40):
            X, n, C, T, dT, V = c.at(sol, L)
            tc = np.exp(-c.r1['xH']-L)
            Y = sol.sol(L)
            rate = tc/dT
            N1 = 1/c.N_far(X, n, Y[3], Y[4]); N2 = 1/c.N_far(X, n, Y[5], Y[6])
            rows.append((L, tc, T, rate, N1, N2, c.muc/X))
            print('   L %5.1f  own time left %.4e M  (T_p - T)/M %.6e  C/M^2 %+.7f  depth at the gas edge %.5f  rate %.8f  clock %.8f  no S %.8f%s' %
                  (L, tc/c.M, (c.Tp-T)/c.M, C/c.M**2, c.muc/X, rate, N1, N2, '' if abs(rate/N1-1) < 1e-4 else '   (rate lost in rounding, not used)'))
        r = np.array(rows)
        j = [k for k in range(len(r)) if abs(r[k, 3]/r[k, 4]-1) < 1e-6][-1]; i = int(np.argmin(np.abs(r[:, 0]-r[j, 0]+8)))   # the last slice free of rounding, and one 8 e-folds earlier
        sl = lambda k: np.log(r[i, k]/r[j, k])/np.log(r[i, 1]/r[j, 1])
        print('   (slices with L = %.0f and %.0f) power from the slices %.8f   from the clock %.8f   formula %.8f   off %.1e   |  no S: %.6f (off %.1f per cent), formula without S %.6f' %
              (r[i, 0], r[j, 0], sl(3), sl(4), c.s, abs(sl(3)/c.s-1), sl(5), 100*(sl(5)/sl(3)-1), s_no_pressure(c.muc/c.X, c.n**2)))
        # deepest place on each slice
        Lm = np.linspace(0, 44, 4401); d = np.array([c.muc/np.exp(sol.sol(q)[0]) for q in Lm])
        # depth inside region 1 along the slice
        a, b = c.r1['a'].sol, c.r1['b'].sol; e = c.e; dm = 0
        for q in np.linspace(0, c.r1['d1'], 400):
            w = a(q); dm = max(dm, 1-alg1((e+q)*(e-q), e+q, e-q, np.exp(w[2]), np.exp(w[3])/(e-q), np.exp(w[3]), e)[2])
        for z in np.linspace(c.r1['z1'], c.r1['b'].t[-1], 800):
            w = b(z); zm = np.exp(-z); dm = max(dm, 1-alg1((2*e-zm)*zm, 2*e-zm, zm, np.exp(w[2]), np.exp(w[3])/zm, np.exp(w[3]), e)[2])
        print('   depth 2m/r: at p when met %.6f;  deepest place on the slices inside p\'s last closing ray %.6f, outside it %.6f' % (c.muc/c.X, dm, d.max()))
