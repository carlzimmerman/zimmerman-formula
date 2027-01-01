"""
ECS3: the one check with a band.  The single energy sqrt 3 is replaced by energies spread evenly over sqrt 3 - 0.05 ... sqrt 3 + 0.05
(Gauss points in the band; 6 and 12 of them).  Each energy has its own sheet of turning V = e^2, its own pair of streams in the
paper's equations.  Compared at the same shift on p's past cone: the even cone through p, its depth and its power.
"""
import numpy as np
from ecs3_lib import *


def solve(h, es, ws):
    """region 1 for amounts h*ws at energies es (falling order); returns state at p's past cone"""
    n = len(es)
    L = np.log(h*ws)
    Lp = np.full(n, -np.inf); Lm = np.full(n, -np.inf)
    V0 = es[0]**2; y = -1-np.sqrt(1+V0)
    st = None
    def alg(V, on, LP, LM):
        d = np.sqrt(np.maximum(es[on]**2-V, 0)); zp = es[on]+d; zm = V/zp
        Hp = np.exp(LP); Hm = np.exp(LM)
        N = np.sum(es[on]*(Hp-Hm)); w = np.sum(2*(Hp/zp-Hm/zm))
        l = (1-w)/((1+N)+np.sqrt((1+N)**2+V*(1-w)))
        return d, zp, zm, l, -(1+V*l)+N
    state = [y]
    LP = np.zeros(0); LM = np.zeros(0)
    for j in range(n):
        on = np.arange(j+1)
        LP = np.append(LP, L[j]); LM = np.append(LM, L[j])
        s1 = np.sqrt(es[j]**2-(es[j+1]**2 if j+1 < n else 0.0))
        last = j+1 == n
        if last: s1 = es[j]*0.8
        def f(s, Y):
            V = es[j]**2-s*s
            d, zp, zm, l, k = alg(V, on, Y[1:j+2], Y[j+2:])
            d = d.copy(); d[j] = s
            dds = np.where(d > 0, s/np.maximum(d, 1e-300), 1.0); dds[j] = 1.0
            return np.concatenate(([-s/k], -(2/k)*(dds/zp-s*l), -(2/k)*(-dds/zm-s*l)))
        ek0 = lambda s, Y: alg(es[j]**2-s*s, on, Y[1:j+2], Y[j+2:])[4]+1e-3
        ek0.terminal = True
        q = ode(f, 0.0, s1, np.concatenate(([state[0]], LP, LM)), rtol=1e-11, atol=1e-12, events=ek0)
        if q.status == 1: return None
        Y = q.y[:, -1]; state[0] = Y[0]; LP = Y[1:j+2]; LM = Y[j+2:]
        if last:
            # V -> 0 in zeta = ln V
            V1 = es[j]**2-s1*s1
            def g(u, Y):
                V = np.exp(-u)
                d, zp, zm, l, k = alg(V, on, Y[1:j+2], Y[j+2:])
                c = -V/(2*k)
                return np.concatenate(([c], c*2*(1/(d*zp)-l), c*2*(-1/(d*zm)-l)))
            k1 = alg(V1, on, LP, LM)[4]
            if k1 >= 0: return None
            ek = lambda u, Y: alg(np.exp(-u), on, Y[1:j+2], Y[j+2:])[4]+1e-6
            ek.terminal = True
            q = ode(g, -np.log(V1), -np.log(1e-12), Y, rtol=1e-11, atol=1e-12, events=ek)
            if q.status == 1: return None
            Y = q.y[:, -1]; state[0] = Y[0]; LP = Y[1:j+2]; LM = Y[j+2:]
    Hp = np.exp(LP); N = np.sum(es*Hp); C = np.sum(Hp/es)
    return dict(kap=1-N, c=state[0], Hp=Hp, lc=(1-C)/(2*(1+N)))


def rhs2(y, Y, es):
    """A, Q, ln h_j (H_j = h_j (1+Q)^2), then x, n of the slice"""
    n = len(es)
    A, Q = Y[:2]; L = Y[2:2+n]; h = np.exp(L)
    V = (Q*Q-1)/A
    d = np.sqrt(es**2-V); z = es+d
    C = h*(1+Q)**2/d
    Sj = h/(2*d)*(z*z*A-(1+Q)**4/(z*z*A)); S = np.sum(Sj)
    em = np.sum(h*(1+Q)**3/(d*z*z*A))
    out = np.concatenate(([A*S, 1-2*A-np.sum(C)], 2/(d*z)-2*(em+S)))
    if len(Y) > 2+n:
        nn = Y[-1]; sA = np.sqrt(A); nu = np.arcsinh(nn/sA); E = sA*np.cosh(nu)
        sg = np.log(z*sA/(1+Q))
        fac = A/(Q+np.tanh(nu))
        out = np.concatenate((out, [fac, fac*(-2*nn-np.sum(C*np.sinh(2*(nu-sg)))/(2*E))]))
    return out


def report(nb, kap, width=0.1):
    if nb == 1: es = np.array([E0]); ws = np.array([1.0])
    else:
        x, w = np.polynomial.legendre.leggauss(nb)
        es = (E0+0.5*width*x)[::-1]; ws = (0.5*w)[::-1]
    lo, hi = 1e-5, 0.35
    for _ in range(60):
        m = 0.5*(lo+hi); r = solve(m, es, ws)
        if r is None or r['kap'] < kap: hi = m
        else: lo = m
    r = solve(lo, es, ws)
    Y0 = np.concatenate(([2*r['lc'], 1.0], np.log(r['Hp']/4)))
    ev = lambda y, Y: Y[1]+1-1e-9
    ev.terminal = True
    s = ode(lambda y, Y: rhs2(y, Y, es), r['c'], r['c']+300, Y0, events=ev, dense=True, rtol=1e-11)
    # even cone: k + 3Q = 0
    def kq(y):
        Y = s.sol(y); A, Q = Y[:2]; h = np.exp(Y[2:]); V = (Q*Q-1)/A; d = np.sqrt(es**2-V); z = es+d
        a = z*z*A/(1+Q)**2; C = h*(1+Q)**2/d
        k = -Q+0.25*((1+Q)**2*np.sum(C*a)/A-(1-Q)**2*np.sum(C/a)/A)
        return k+3*Q
    ys = np.linspace(s.t[0]+1e-9, s.t[-1], 4001); K = np.array([kq(y) for y in ys])
    i = np.where(K[:-1]*K[1:] < 0)[0]
    res = []
    for j in i:
        yc = brentq(kq, ys[j], ys[j+1], xtol=1e-14)
        A, Q = s.sol(yc)[:2]; n = -Q*np.sqrt(A/(1-Q*Q))
        res.append((1-A, n, s_light(1-A, n*n), yc-r['c']))
    return lo, r, s.t[-1]-r['c'], res


if __name__ == '__main__':
    print('ECS3 band check: one stream, energies within sqrt 3 +- 0.05, compared at the same shift')
    for kap in (0.5, 0.2):
        ref = None
        for nb in (1, 6, 12):
            h, r, wid, res = report(nb, kap)
            print('  shift %.1f  %2d energies: amount %.8f  past cone y %.6f  l %.7f  width between p\'s cones %.6f  even cones %d:' %
                  (kap, nb, h/9, r['c'], r['lc'], wid, len(res)), '  depth %.7f  n %.7f  power %.7f' % res[0][:3])
            if nb == 1: ref = res[0]
        print('     change of the power from single energy to band: %.2f per cent, of the depth %.2f per cent' %
              (100*(res[0][2]/ref[2]-1), 100*(res[0][0]/ref[0]-1)))
