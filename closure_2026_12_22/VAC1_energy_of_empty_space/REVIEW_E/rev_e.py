"""Reviewer E. Independent test of FRE: non-Einstein terms of (E1)-(E4), QX17 + QX17D (R2), written afresh.
Metrics: Kerr in Doran free-fall coordinates (rotating, not diagonal); a strong plane wave (Rosen form), clock in free fall.
P is chosen by the leaf part of (E2) with stiffness off (P = 0 where the clock is not pushed). Stress T = T_Q+T_W+T_P.
Control: a clock at rest (Kerr: Killing time outside the ergosphere). REV_E_CONTROL=1 grades that clock instead: must fail.
Also: how an energy left at zero pull (offset s) can be hidden in a free bare Lambda. Units c = 1, K = 1/2, M = 1."""
import os, sys
import mpmath as mp
mp.mp.dps = 40
CON = os.environ.get('REV_E_CONTROL') == '1'
K = mp.mpf(1)/2; a_spin = mp.mpf(7)/10
def kerr(x):                       # Doran: -dt^2 + (rho/A dr + s(dt - a sin^2 dphi))^2 + rho^2 dth^2 + (r^2+a^2) sin^2 dphi^2
    r, th = x[1], x[2]; r2 = r*r + a_spin**2; rho2 = r*r + (a_spin*mp.cos(th))**2; S = mp.sin(th)**2
    al = mp.sqrt(rho2/r2); be = mp.sqrt(2*r/rho2)      # e = al dr + be (dt - a S dphi)
    e = [be, al, 0, -be*a_spin*S]
    g = mp.matrix(4)
    for m in range(4):
        for n in range(4): g[m, n] = e[m]*e[n]
    g[0, 0] -= 1; g[2, 2] += rho2; g[3, 3] += r2*S
    return g
def wave(x):                       # synchronous (Rosen) form: ds^2 = -dt^2+dz^2+cos^2 u dx^2 + cosh^2 u dy^2, u=t-z: Ricci flat
    u = x[0] - x[3]; g = mp.matrix(4)
    g[0, 0] = -1; g[3, 3] = 1; g[1, 1] = mp.cos(u)**2; g[2, 2] = mp.cosh(u)**2
    return g
H = mp.mpf(10)**-9
def D(f, m, x):                    # 6th-order central difference, vector valued through lists
    def at(k):
        y = list(x); y[m] += k*H; return f(y)
    v = [at(k) for k in (1, -1, 2, -2, 3, -3)]
    if not isinstance(v[0], list): v = [[q] for q in v]; one = True
    else: one = False
    o = [(45*(v[0][i]-v[1][i]) - 9*(v[2][i]-v[3][i]) + (v[4][i]-v[5][i]))/(60*H) for i in range(len(v[0]))]
    return o[0] if one else o
def gam(gf, x):
    gi = gf(x)**-1; dg = [D(lambda y: [gf(y)[i, j] for i in range(4) for j in range(4)], m, x) for m in range(4)]
    d = lambda m, i, j: dg[m][4*i+j]
    return [sum(gi[r, s]*(d(m, s, n)+d(n, s, m)-d(s, m, n)) for s in range(4))/2 for r in range(4) for m in range(4) for n in range(4)]
def ricci(gf, x):
    G = gam(gf, x); dG = [D(lambda y: gam(gf, y), m, x) for m in range(4)]; i = lambda r, m, n: 16*r+4*m+n
    return max(abs(sum(dG[r][i(r, m, n)] - dG[n][i(r, m, r)] + sum(G[i(r, r, s)]*G[i(s, m, n)] - G[i(r, n, s)]*G[i(s, m, r)] for s in range(4)) for r in range(4))) for m in range(4) for n in range(4))
def clock(gf, dt, x, a0, mu):
    """dt(x): the four components of d tau. Returns (Q, |A|, worst of E2/E3, worst of T)"""
    def base(y):
        gi = gf(y)**-1; t = dt(y); Q = mp.sqrt(-sum(gi[m, n]*t[m]*t[n] for m in range(4) for n in range(4)))
        return gi, Q, [-q/Q for q in t]
    def full(y):
        gi, Q, n = base(y); dl = [D(lambda z: mp.log(base(z)[1]), m, y) for m in range(4)]
        nu = [sum(gi[m, k]*n[k] for k in range(4)) for m in range(4)]; ndl = sum(nu[k]*dl[k] for k in range(4))
        A = [-(dl[m] + n[m]*ndl) for m in range(4)]; Au = [sum(gi[m, k]*A[k] for k in range(4)) for m in range(4)]
        Ab = mp.sqrt(abs(sum(A[m]*Au[m] for m in range(4))))
        f = a0/(K*(a0 + Ab)); return gi, Q, n, nu, dl, ndl, A, [f*q for q in A], [f*q for q in Au], Ab
    sg = lambda y: mp.sqrt(-mp.det(gf(y)))
    g = gf(x); gi, Q, n, nu, dl, ndl, A, Pd, Pu, Ab = full(x)
    div = sum(D(lambda y, m=m: sg(y)*full(y)[8][m], m, x) for m in range(4))/sg(x)
    Pn = mp.sqrt(abs(sum(Pd[m]*Pu[m] for m in range(4)))); p = K*Pn
    lam = -ndl; KWp = a0*p/(a0-p); W = a0**2/K*(-p/a0 - mp.log(1-p/a0))
    ph = [q/Pn if Pn > mp.mpf(10)**-20 else mp.mpf(0) for q in Pd]
    e2 = max(abs(-dl[m] - KWp*ph[m] + lam*n[m]) for m in range(4))
    # E3's mu part and, for P = 0, all of it
    e3 = sum(D(lambda y, m=m: sg(y)*base(y)[1]*0 + sg(y)*sum(base(y)[0][m, k]*base(y)[2][k] for k in range(4))*mu**2*(base(y)[1]-1)/K, m, x) for m in range(4))/sg(x)
    PA = sum(Pu[m]*A[m] for m in range(4)); w = 0
    for m in range(4):
        for q in range(4):
            T = g[m, q]*mu**2*(Q-1)**2/(2*K) + mu**2/K*Q*(Q-1)*n[m]*n[q] - g[m, q]*W + KWp*Pd[m]*ph[q] + g[m, q]*PA + Pd[m]*dl[q] + Pd[q]*dl[m] + div*n[m]*n[q] - lam*(n[m]*Pd[q]+n[q]*Pd[m])
            w = max(w, abs(T))
    return Q, Ab, max(e2, abs(e3) if Ab < 1e-20 else 0), w
F = 0
def say(ok, s):
    global F; print(('PASS ' if ok else 'FAIL ')+s, flush=True); F += not ok
x = [mp.mpf(1)/3, mp.mpf(6), mp.mpf(11)/10, mp.mpf(1)/5]; xw = [mp.mpf(7)/10, mp.mpf(0), mp.mpf(0), mp.mpf(1)/10]
free = lambda y: [1, 0, 0, 0]
def rest(y):                        # leaves orthogonal to nothing special: Boyer-Lindquist time, dt_BL = dt + h(r) dr
    r = y[1]; r2 = r*r+a_spin**2; De = r2-2*r
    return [1, -mp.sqrt(2*r*r2)/De, 0, 0]
for nm, gf, y in (('Kerr a = 0.7, r = 6', kerr, x), ('Kerr inside the horizon, r = 1.2', kerr, [x[0], mp.mpf(12)/10, x[2], x[3]]), ('strong plane wave', wave, xw)):
    if CON and nm != 'Kerr a = 0.7, r = 6': continue
    r = ricci(gf, y); say(r < 1e-15, '%s: Ricci flat to %s' % (nm, mp.nstr(r, 2)))
    for a0 in (mp.mpf(1)/100, mp.mpf(1)):
        for mu in (0, 30):
            Q, Ab, e, w = clock(gf, rest if CON else free, y, a0, mp.mpf(mu))
            say(max(e, w) < 1e-15, '   a0 %s mu %d: Q = %s, push %s, E2/E3 misfit %s, non-Einstein stress %s' % (mp.nstr(a0, 2), mu, mp.nstr(Q, 6), mp.nstr(Ab, 3), mp.nstr(e, 2), mp.nstr(w, 3)))
print('FAILS', F); sys.exit(1 if F else 0)
