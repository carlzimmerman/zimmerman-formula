"""FRE numerics. An exact lumpy expanding universe with Lambda (Lemaitre, Tolman, Bondi: free-falling dust), lump as large as the horizon, full strength.
Equations (E1)-(E4) of QX17 with the stiffness terms of QX17D, every tensor computed from the metric itself (no textbook curvature formulas).
Clock 1: the dust's own time (free fall), P = 0. Clock 2: a clock that is NOT in free fall, with P from the law's own equation (E2), stiffness 0.
Wanted: clock 1 solves everything for every a0, mu, gam; clock 2 does not, and its misfit depends on a0.
FRE_MUTATE=1 gives clock 2 the role of clock 1: the test must fail.
Units c = 1, H0 = 1, 8 pi G = 1, so K = 4 pi G = 1/2. a0 = kappa c sqrt(G rho) in these units: canonical kappa*sqrt(3 OL/(8 pi)), alt kappa*sqrt(3/(8 pi)).
"""
import os
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 32
MUT = os.environ.get('FRE_MUTATE') == '1'
t, r, th, ph = X = sp.symbols('t r theta phi', real=True)
K = sp.Rational(1, 2)
OL = sp.Rational(685, 1000)
LAM = 3 * OL
fails = 0


def say(ok, txt):
    global fails
    print(('PASS ' if ok else 'FAIL ') + txt)
    fails += 0 if ok else 1


# exact solution near t = 0: R(0, r) = r; R_t^2 = 2M/R + 2E + Lam R^2/3. Mass and curvature functions: free, lumpy, horizon-sized
M = sp.Rational(1, 2) * (1 - OL) * r ** 3 * (1 + 3 * sp.exp(-(r / sp.Rational(7, 10)) ** 2))
E = sp.Rational(3, 10) * r ** 2 * sp.exp(-(r / sp.Rational(9, 10)) ** 2)
R1 = sp.sqrt(2 * M / r + 2 * E + LAM * r ** 2 / 3)
R2 = -M / r ** 2 + LAM * r / 3
R3 = (2 * M / r ** 3 + LAM / 3) * R1
R4 = (2 * M / r ** 3 + LAM / 3) * R2 - 6 * M * R1 ** 2 / r ** 4
R = r + R1 * t + R2 * t ** 2 / 2 + R3 * t ** 3 / 6 + R4 * t ** 4 / 24          # exact to the order used, evaluated at t = 0
gd = [sp.Integer(-1), sp.diff(R, r) ** 2 / (1 + 2 * E), R ** 2, R ** 2 * sp.sin(th) ** 2]     # diagonal metric
gi = [1 / x for x in gd]
sg = sp.diff(R, r) / sp.sqrt(1 + 2 * E) * R ** 2 * sp.sin(th)

PT = {}


def num(e):
    return mp.mpf(str(sp.N(sp.sympify(e).subs(PT), 32)))          # mpmath: sympy numbers lose digits after an exact zero


# --- numbers with derivatives: we need metric up to second derivatives at the point
def grads(f):
    return [sp.diff(f, x) for x in X]


dg = [grads(g) for g in gd]


def Gam(a, b, c):
    s = 0
    if a == c:
        s += dg[a][b]
    if a == b:
        s += dg[a][c]
    if b == c:
        s -= dg[b][a]
    return gi[a] * s / 2


GAM = [[[Gam(a, b, c) for c in range(4)] for b in range(4)] for a in range(4)]


def ricci(b, d):
    s = 0
    for a in range(4):
        s += num(sp.diff(GAM[a][b][d], X[a])) - num(sp.diff(GAM[a][b][a], X[d]))
        for e in range(4):
            s += num(GAM[a][a][e]) * num(GAM[e][b][d]) - num(GAM[a][d][e]) * num(GAM[e][b][a])
    return s


def tensors(g, Q, nd, dl, nl, Pd, A, div, KWp, a0, mu):
    """T^Q + T^W + T^P of (E4) from numbers; the stiffness part is left out: it vanishes with P = 0 (clock 1) and has gam = 0 (clock 2)"""
    k = num(K)
    Pn = mp.sqrt(sum(Pd[m] ** 2 / g[m] for m in range(4)))
    p = k * Pn
    W = a0 ** 2 / k * (-p / a0 - mp.log(1 - p / a0))
    PA = sum(Pd[m] * A[m] / g[m] for m in range(4))

    def T(m, n):
        gm = g[m] if m == n else 0
        q = gm * mu ** 2 * (Q - 1) ** 2 / (2 * k) + mu ** 2 / k * Q * (Q - 1) * nd[m] * nd[n]
        w = -gm * W + (KWp * Pd[m] * Pd[n] / Pn if Pn else 0)
        return q + w + gm * PA + Pd[m] * dl[n] + Pd[n] * dl[m] + div * nd[m] * nd[n] - nl * (nd[m] * Pd[n] + nd[n] * Pd[m])
    return T


def clock_free(tau, a0, mu):
    """P = 0: residuals of E1, E2, E3 by exact derivatives"""
    dt = grads(tau)
    Q = sp.sqrt(-sum(gi[m] * dt[m] ** 2 for m in range(4)))
    nd = [-x / Q for x in dt]
    dl = grads(sp.log(Q))
    ndl = sum(gi[k] * nd[k] * dl[k] for k in range(4))
    e2 = [num(-dl[m] - ndl * nd[m]) for m in range(4)]                                    # lambda = -n.dl, the normal part of E2
    e3 = num(sum(sp.diff(sg * gi[m] * nd[m] * mu ** 2 * (Q - 1) / K, X[m]) for m in range(4)) / sg)
    zero = [mp.mpf(0)] * 4
    return mp.mpf(0), e2, e3, tensors([num(x) for x in gd], num(Q), [num(x) for x in nd], [num(x) for x in dl], num(-ndl), zero, zero, mp.mpf(0), mp.mpf(0), num(a0), num(mu))


def clock_tilted(tau, a0, mu):
    """a clock that is pushed, P from the law's own equation (E2) at gam = 0; numerical derivatives at 32 digits"""
    at = [mp.mpf(sp.Rational(PT[x]).p) / sp.Rational(PT[x]).q for x in X]
    fg = [sp.lambdify((t, r, th), x, 'mpmath', cse=True) for x in gd]
    fs = sp.lambdify((t, r, th), sg, 'mpmath', cse=True)
    ft = [sp.lambdify((t, r), x, 'mpmath') for x in grads(tau)[:2]]
    a0, mu, k = num(a0), num(mu), num(K)

    def parts(y, x):
        g = [fg[m](y, x, at[2]) for m in range(4)]
        rate = lambda b, c: mp.sqrt(-(ft[0](b, c) ** 2 / fg[0](b, c, at[2]) + ft[1](b, c) ** 2 / fg[1](b, c, at[2])))
        Q = rate(y, x)
        nd = [-ft[0](y, x) / Q, -ft[1](y, x) / Q, mp.mpf(0), mp.mpf(0)]
        dl = [mp.diff(lambda b: mp.log(rate(b, x)), y), mp.diff(lambda c: mp.log(rate(y, c)), x), mp.mpf(0), mp.mpf(0)]
        ndl = sum(nd[m] * dl[m] / g[m] for m in range(4))
        A = [-(dl[m] + nd[m] * ndl) for m in range(4)]
        Ab = mp.sqrt(sum(A[m] ** 2 / g[m] for m in range(4)))
        Pd = [A[m] / (Ab + a0) * a0 / k for m in range(4)]                                # K|P| = a0 x/(1 + x)
        return g, Q, nd, dl, ndl, A, Ab, Pd

    g, Q, nd, dl, ndl, A, Ab, Pd = parts(at[0], at[1])
    flux = lambda m: (lambda b, c: fs(b, c, at[2]) * parts(b, c)[7][m] / fg[m](b, c, at[2]))
    div = (mp.diff(lambda b: flux(0)(b, at[1]), at[0]) + mp.diff(lambda c: flux(1)(at[0], c), at[1])) / fs(at[0], at[1], at[2])
    Pn = a0 / k * Ab / (Ab + a0)
    KWp = a0 * k * Pn / (a0 - k * Pn)
    e1 = sum(nd[m] * Pd[m] / g[m] for m in range(4))
    e2 = [-dl[m] - KWp * Pd[m] / Pn - ndl * nd[m] for m in range(4)]
    print('   clock 2: rate Q = %s, its push = %s a0, E1 and E2 met to %s' % (mp.nstr(Q, 4), mp.nstr(Ab / a0, 3), mp.nstr(max([abs(e1)] + [abs(x) for x in e2]), 2)), flush=True)
    return e1, e2, mp.mpf(0), tensors(g, Q, nd, dl, -ndl, Pd, A, div, KWp, a0, mu)


rho8 = 2 * sp.diff(M, r) / (R ** 2 * sp.diff(R, r))                   # 8 pi G rho of the dust
points = [('its steep side', sp.Rational(95, 100))] if MUT else [('inside the lump', sp.Rational(45, 100)), ('its steep side', sp.Rational(95, 100)), ('outside', sp.Rational(19, 10))]
free, tilt = t, t + sp.Rational(1, 5) * t * r ** 2 + sp.Rational(1, 10) * r ** 2
used = tilt if MUT else free
print('control run' if MUT else 'main run')
for name, r0 in points:
    PT = {t: 0, r: r0, th: sp.Rational(11, 10), ph: sp.Rational(1, 3)}
    ric = {(m, n): ricci(m, n) for m in range(4) for n in range(m, 4) if (m, n) in ((0, 0), (0, 1), (1, 1), (2, 2), (3, 3), (0, 2), (1, 2))}
    ng, ngi = [num(x) for x in gd], [num(x) for x in gi]
    Rs = sum(ngi[m] * ric[(m, m)] for m in range(4))
    nr = num(rho8)
    # Einstein minus dust, components in the frame of the dust
    ein = {k: (ric[k] - (Rs * ng[k[0]] / 2 if k[0] == k[1] else 0) + (num(LAM) * ng[k[0]] if k[0] == k[1] else 0) - (nr if k == (0, 0) else 0)) / mp.sqrt(abs(ng[k[0]] * ng[k[1]])) for k in ric}
    big = max(abs(x) for x in ein.values())
    say(big < 1e-20, '%s: Einstein with the lumpy matter and Lambda, 7 components, worst %s. Mean density x %s, 2GM/(Rc^2) = %s, size %s c/H0'
        % (name, mp.nstr(big, 2), mp.nstr(nr / num(3 * (1 - OL)), 3), mp.nstr(num(2 * M / R), 3), mp.nstr(num(R), 3)))
    worst, spread = 0, []
    for foot, s8 in (('canonical', sp.sqrt(3 * OL / (8 * sp.pi))), ('alt', sp.sqrt(3 / (8 * sp.pi))))[:1 if MUT else 2]:
        for kap in (sp.Rational(1, 100), sp.Rational(1, 2), sp.Integer(5)):
            for mu in ((sp.Integer(0),) if MUT else (sp.Integer(0), sp.Integer(30))):
                a0 = sp.N(kap * s8, 30)
                e1, e2, e3, T = (clock_tilted if MUT else clock_free)(used, a0, mu)
                res = {k: T(*k) / mp.sqrt(abs(ng[k[0]] * ng[k[1]])) for k in ric}
                w = max([abs(e1)] + [abs(x) for x in e2] + [abs(e3)] + [abs(ein[k] - res[k]) for k in ric])
                worst = max(worst, w)
                if mu == 0:
                    spread.append(ein[(0, 0)] - res[(0, 0)])
    say(worst < 1e-20, '%s: E1 to E4 for kappa 0.01, 0.5, 5, both footings, mu 0 and 30 H0/c: worst misfit %s' % (name, mp.nstr(worst, 3)))
    say(max(spread) - min(spread) < 1e-20, '%s: misfit moves with kappa by %s' % (name, mp.nstr(max(spread) - min(spread), 3)))

if not MUT:
    # a lumpy cold part carried by the clock itself: Q - 1 = 4 pi G rho_c/(mu c)^2, so the clock is pushed by A = D(4 pi G rho_c)/mu^2
    pc, H = 3.0857e16, 2.18e-18
    for inv, tag in ((5050., '1/mu_K = 5050 pc'), (1e6, '1 Mpc'), (1e7, '10 Mpc')):
        for size in (1e6, 1e8, 4e9):
            A = 1.5 * 0.26 * H ** 2 * (inv * pc) ** 2 / (size * pc)
            print('   lumpy cold part in the clock, %s, contrast 1 over %.0e pc: push/a0 = %.1e canonical, %.1e alt; extra density/cold density about %.1e' % (tag, size, A / 9.36e-11, A / 1.131e-10, (inv / size) ** 2))
print('FAILS', fails)
sys.exit(1 if fails else 0)
