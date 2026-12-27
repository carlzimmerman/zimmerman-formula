#!/usr/bin/env python3
"""LCC16: numbers for LCC16_Statement.lean, got before any proof. The forms moving, holding are LCC14's, taken from lcc14_known.py, where they were held against the whole action.
(a) the round galaxy: its conditions on 200,001 radii. (b) its own equations for clock, push and flux against the first order of the whole action, on an uneven periodic world. (c) the turning halo put into the action against 12 changes of all fields.
(d) the count of ripples in LCC14's box: with the changes that keep the names (LCC16's Kept), and with all changes (LCC14's Around). The first runs of (d) were wrong in three ways and are mended here: a pass line set by a guess ("fewer than 30 left at 1e-7", 66 were left), the tides on moved matter left out (as in LCC14's part (c)), and a box taken for a galaxy whose fields solve none of their own equations; the last two were found by the independent reader.
python3 -B lcc16_known.py -> lcc16_known.out | MUTATE (wrong formulas) -> lcc16_known_MUTATE.out, exit 1. Information only."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../LCC14_ripples_of_any_length_around_a_galaxy"))
if "MUTATE" in sys.argv: os.environ["LCC16_MUTATE"] = "1"   # by the environment, so that the worker processes see it too
MUT = "LCC16_MUTATE" in os.environ; sys.argv = sys.argv[:1]   # LCC14's own forms stay right
import numpy as np, itertools
from lcc14_known import rule, twist, swell, moving, still_part, bent, strain, metric, theta, e_, one_, inv, det, r3, r4, I3, pi
from concurrent.futures import ProcessPoolExecutor
# ---------- the galaxy: c = G = 1, a0 = 1/(2 10^6), D0, eps on record; pull g0 = a0/4 from r = 1 to 4
A0, D0, EPS = 1 / 2e6, .0741, .003; g0 = A0 / 4
door, pe, slope, W, rise = rule(1., A0, D0, EPS); carry = lambda s: A0 / (4 * pi) * (np.maximum(D0, s / A0 / (1 + s / A0)) + EPS * s / A0)
phi = lambda r: g0 * np.where(r < 1, r * r / 2 - 7.5, np.where(r < 4, r - 8, -16 / np.maximum(r, 1e-9))); dphi = lambda r: g0 * np.where(r < 1, r, np.where(r < 4, 1, 16 / np.maximum(r, 1e-9) ** 2)); lphi = lambda r: g0 * np.where(r < 1, 3, np.where(r < 4, 2 / np.maximum(r, 1e-9), 0))
n = lambda r: 1 + phi(r) / 2; f = lambda r: 1 - phi(r) / 2; ramp = lambda r: np.clip((r - .4) / .6, 0, 1)
def load(r):
    s = g0 / np.where(r < 1, n(1.) * f(1.) ** 3, n(r) * f(r) ** 3) * ramp(r); s2 = g0 / (n(2.) * f(2.) ** 3); Q2 = 4 * f(2.) ** 4 * carry(s2); return np.where(r < .4, door * r / .4, np.where(r < 2, carry(s), Q2 / (np.maximum(r, 1e-9) ** 2 * f(r) ** 4)))
flux = lambda r: load(r) * f(r) ** 4                 # P = - flux x/r
def charge(r, h=1e-6): r = np.maximum(r, 1e-3); q = lambda r: r * r * flux(r); return (q(r + h) - q(r - h)) / (2 * h) / r ** 2
total = lambda r: f(r) * (lphi(r) / (4 * pi) - f(r) ** 5 * W(load(r)))
def part_a(_):
    r = np.linspace(.002, 12, 200001); r = r[np.min(np.abs(r[:, None] - np.array([.4, .592, 1, 2, 4])), 1) > 1e-4]; L = load(r); s = slope(L); c = charge(r); T = total(r); M0 = T - c; w = 1 / np.sqrt(1 + r * r); sh = (r > 1) & (r < 2); ins = r < 4
    ep = max(np.max(x) for x in (abs(n(r) - 1), abs(f(r) - 1), dphi(r) / 2 / w, 4 * pi * flux(r) / w, s / w, 4 * pi * T / w ** 2)); dN = dphi(r) / f(r) ** 2; dY = -n(r) * f(r) * s
    kpc = 299792458. ** 2 / 1.13e-10 * A0 / 3.0857e19
    return [(c.min() > -1e-14 and M0[ins].min() > 0 and abs(T[~ins]).max() == 0, "the galaxy: least calm density %.1e, least ordinary density %.2e of the greatest, nothing beyond r = 4" % (max(c.min(), 0), M0[ins].min() / T.max())),
            (s[sh].min() > A0 * D0 / (1 - D0) and abs(dN + dY)[sh].max() < 1e-12 * g0, "from r = 1 to 2 the push is %.4f a0, above the edge at %.4f, and holds the calm charge up to %.0e of its weight; calm share of the mass there %.2f" % (s[sh].mean() / A0, D0 / (1 - D0), abs(dN + dY)[sh].max() / g0, (c / T)[sh].mean())),
            (ep < 1e-3 and 1000 * ep ** 2 < EPS and s[~ins].max() == 0, "weak: ep = %.1e, against 1e-3 allowed; the push ends inside r = 4 (flux there %.2f of the threshold)" % (ep, load(np.array([4.]))[0] / door)),
            (4e11 < 16 * g0 * kpc * 3.0857e19 / 1476.6 < 7e11, "with a0 = 1.13e-10 m/s^2 the unit of length is %.1f kpc, the mass %.1e suns, the speed at r = 1, 2, 4: %.0f, %.0f, %.0f km/s" % ((kpc, 16 * g0 * kpc * 3.0857e19 / 1476.6) + tuple(299792 * np.sqrt(g0 * x) for x in (1, 2, 4))))]
def part_b(which):
    rs = np.random.default_rng(150 + which); G, a0, d0, eps = .02, .7, .2, .05; door, pe, slope, W, rise = rule(G, a0, d0, eps); n_ = 9; ax = np.arange(n_) * 2 * pi / n_; X = np.stack(np.meshgrid(*[ax] * 3, indexing="ij")); X = np.concatenate([0 * X[:1], X]); one = np.ones(X.shape[1:])
    def trig(shape=(), K=3, sz=1.):
        w = [np.array((0,) + q) for q in itertools.product((-1, 0, 1), repeat=3) if any(q)]; w = [w[i] for i in rs.permutation(len(w))[:K]]; A = sz * rs.normal(size=(K,) + shape); ph = rs.uniform(0, 6, (K,) + shape); f = 0; d = [0] * 4
        for k in range(K):
            z = np.multiply.outer(np.ones(shape), np.tensordot(w[k], X, 1)) + np.multiply.outer(ph[k], one); AA = np.multiply.outer(A[k], one); f = f + AA * np.cos(z)
            for c in r4: d[c] = d[c] - w[k][c] * AA * np.sin(z)
        return f, np.stack(d)
    n0, f0 = trig(sz=.05), trig(sz=.05); n0, f0 = (n0[0] + 1.1, n0[1]), (f0[0] + .95, f0[1]); Y = trig(sz=.3); lev = [1.5 * pe, (door + pe) / 2, .4 * door][which]; dr = np.array([2, -3, 6]) / 7
    P0 = trig((3,), sz=.03 * lev if which != 1 else .001 * lev); P0 = (P0[0] + np.multiply.outer(dr * lev, f0[0] ** 4), P0[1]); a, u = trig(), trig(); p = trig((3,)); ld = np.sqrt((P0[0] ** 2).sum(0)) / f0[0] ** 4
    def dens(r):   # the whole action, all from the metric
        nn, dn = n0[0] + r * a[0], n0[1] + r * a[1]; ch, dc = f0; N = nn / ch; dN = dn / ch - nn * dc / ch ** 2; h = one_(ch ** 4); dh = np.stack([one_(4 * ch ** 3 * dc[c]) for c in r4]); zz = np.zeros((3,) + ch.shape)
        g, k = metric(N, zz, h, dN, np.zeros((4, 3) + ch.shape), dh); I = inv(g); Gm = .5 * (e_("cd...,adb...->cab...", I, k) + e_("cd...,bda...->cab...", I, k) - e_("cd...,dab...->cab...", I, k)); vol = np.sqrt(-det(g)); tr = e_("ccd...->d...", Gm)
        lag = vol * (e_("ab...,cad...,dbc...->...", I, Gm, Gm) - e_("ab...,cab...,c...->...", I, Gm, tr)); rt = np.sqrt(det(h)); P = (P0[0] + r * p[0]) / rt; Yy = Y[0] + r * u[0]; dy = (Y[1] + r * u[1]) / N - Yy * dN / N ** 2
        return np.mean(lag / (16 * pi * G) + vol * ((P * dy[1:]).sum(0) - W(np.sqrt(e_("ij...,i...,j...->...", h, P, P))) + Yy / N * (P * dN[1:]).sum(0) / N))
    q = lambda r: (dens(r) - dens(-r)) / (2 * r); T = (4 * q(1e-3) - q(2e-3)) / 3; v = P0[0] / np.sqrt((P0[0] ** 2).sum(0))
    F = np.mean(8 * (a[1] * f0[1]).sum(0) / (16 * pi * G) - (6 if MUT else 5) / 5 * a[0] * f0[0] ** 5 * W(ld) + (P0[0] * u[1][1:]).sum(0) + (p[0] * (Y[1][1:] - n0[0] * f0[0] * slope(ld) * v)).sum(0))
    return [(abs(T / F - 1) < 1e-7 , "its own equations, push %s: first order of the whole action %.8f, clock's + push's + flux's equation %.8f" % (["above its edge", "between door and edge", "off"][which], T, F))]
# ---------- (c) the halo turns
def om(q): y = (q - 2.25) / 1.2; z = np.where(abs(y) < 1, 1 - y * y, 1.); b = np.where(abs(y) < 1, z ** 6, 0.); return b, np.where(abs(y) < 1, -12 * y / 1.2 * z ** 5, 0.), np.where(abs(y) < 1, (-12 * z ** 5 + 120 * y * y * z ** 4) / 1.44, 0.)
def turn(q):
    r = np.sqrt(q); w, w1, w2 = om(q); h = lambda q: f(np.sqrt(q)) ** 7 / n(np.sqrt(q)); e = 1e-5; H, H1 = h(q), (h(q + e) - h(q - e)) / (2 * e); c = charge(r); MO = total(r) - c
    k, k1 = -2 * w1 * H, -2 * w2 * H - 2 * w1 * H1; T = (6 if MUT else 5) * k + 2 * q * k1; return w, w1, np.where((q > 1) & (q < 4), -w - MO / c * w - n(r) * T / (16 * pi * f(r) ** 5 * c), 0.)
def part_c(seed):
    rs = np.random.default_rng(seed); N = 72; g = (np.arange(N) + .5) / N * 4.2 - 2.1; X = np.stack(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1); q = (X ** 2).sum(0); X = X[:, (q > 1.02) & (q < 3.6)]; q = (X ** 2).sum(0); r = np.sqrt(q); dv = (4.2 / N) ** 3
    S = dict(n=n(r), f=f(r), dn=dphi(r) / 2 * X / r, df=-dphi(r) / 2 * X / r, P=-flux(r) * X / r, G=1., W=W, slope=slope, rise=rise); w, w1, th = turn(q); e = np.stack([-X[1], X[0], 0 * q]); de = np.zeros((3, 3, 1)); de[0, 1] = 1; de[1, 0] = -1
    c = charge(r); MO = total(r) - c; bu, bu1, _ = om(q); eta = lambda: (lambda A, k, p: (bu * (A[0] + A[1:] @ X), np.stack([2 * X[i] * bu1 * (A[0] + A[1:] @ X) + bu * A[1 + i] for i in r3])))(rs.normal(size=4), 0, 0); vec = lambda m: (lambda L: (np.stack([x[0] for x in L]), np.stack([x[1] for x in L], 1)))([eta() for _ in range(m)])
    a, d, u = eta(), eta(), eta(); b, l, p, xo, xc = (vec(3) for _ in range(5)); s = [[eta() for _ in r3] for _ in r3]; sv = np.array([[(s[i][j][0] + s[j][i][0]) / 2 for j in r3] for i in r3]); sd = np.array([[(s[i][j][1] + s[j][i][1]) / 2 for j in r3] for i in r3]); tr = e_("ii...->...", sv) / 3; trd = e_("iik...->k...", sd) / 3
    sv = sv - one_(tr); sd = np.moveaxis(sd - np.stack([one_(trd[k]) for k in r3], 2), 2, 0); z1, z3 = 0 * q, 0 * X; z33 = np.zeros((3, 3, len(q)))
    hN = lambda v: None
    G = lambda t: (dict(a=z1, da=z3, d=z1, dd=z3, dt=z1, s=z33, ds=np.zeros((3, 3, 3, len(q))), st=z33, b=w * e, db=np.einsum("iq,jq->ijq", 2 * X * w1, e) + de * w, sp=z1, du=z3, p=z3), z3, z3, t * th * e, th * e)
    tm = lambda t: (1 - t * t) ** 4 * (1 + .7 * t); tm1 = lambda t: -8 * t * (1 - t * t) ** 3 * (1 + .7 * t) + .7 * (1 - t * t) ** 4
    XX = lambda t: (dict(a=tm(t) * a[0], da=tm(t) * a[1], d=tm(t) * d[0], dd=tm(t) * d[1], dt=tm1(t) * d[0], s=tm(t) * sv, ds=tm(t) * sd, st=tm1(t) * sv, b=tm(t) * b[0], db=tm(t) * b[1], sp=tm(t) * e_("ii...->...", l[1]), du=tm(t) * u[1], p=tm(t) * p[0]), tm(t) * xo[0], tm1(t) * xo[0], tm(t) * xc[0], tm1(t) * xc[0])
    def act(Q):
        R, x0, v0, x1, v1 = Q; nn, ff = S["n"], S["f"]; o = moving(S, R) - still_part(S, R); be = R["a"] / ff - nn * R["d"] / ff ** 2; dbe = R["da"] / ff - R["a"] * S["df"] / ff ** 2 - (S["dn"] * R["d"] + nn * R["dd"]) / ff ** 2 + 2 * nn * R["d"] * S["df"] / ff ** 3
        # tides: N along v twice; for the calm charge N + Y is even, so none
        d1 = dphi(r) / ff ** 2; d2 = dphi(r) ** 2 / ff ** 3; vr = (x0 * X).sum(0) / r; tN = d2 * vr ** 2 + d1 / r * ((x0 ** 2).sum(0) - vr ** 2)
        for M, x, v, m, T in ((MO, x0, v0, 0, tN), (c, x1, v1, 1, z1)): o = o + M * ff ** 5 / (2 * nn) * ((v + R["b"]) ** 2).sum(0) - M * (T / 2 + (x * dbe).sum(0) - R["d"] / ff * be) - m * M * (x * R["du"]).sum(0)
        return o
    add = lambda A, B: ({k: A[0][k] + B[0][k] for k in A[0]},) + tuple(i + j for i, j in zip(A[1:], B[1:])); tn, tw = np.polynomial.legendre.leggauss(8); out = 0; size = 0
    # the forms are quadratic: make both of like size so that rounding does not count
    k = 1e-9 / max(abs(b[0]).max(), 1)
    for t, W_ in zip(tn, tw): two = act(add(G(t), XX(t))) - act(G(t)) - act(XX(t)); out += W_ * two.sum() * dv; size += W_ * abs(two).sum() * dv
    return [(out, size)]
# ---------- (d) how many ripples: LCC14's box (its part (c)), with the shape changed in all ways, and with the tides on matter that is moved, which that part left out. case 0: LCC14's box, its fields drawn at random, so they solve none of their own equations. case 1, 2: fields that solve the clock's own equation (no push; matter of both signs, a box allows nothing else), of one depth and of twice that
def part_d(case):
    import scipy.linalg as sl
    rs = np.random.default_rng(5); G, a0, D0, eps = 1 / (16 * pi), .004, .2, .05; door, pe, slope, W, rise = rule(G, a0, D0, eps); n_ = 8; ax = np.arange(n_) * 2 * pi / n_; X = np.stack(np.meshgrid(*[ax] * 3, indexing="ij")).reshape(3, -1); Q = X.shape[1]
    ks = [np.array(k) for k in itertools.product((-1, 0, 1), repeat=3) if any(k) and k > (0, 0, 0)]; wv = [(k, t) for k in ks for t in (0, 1)]
    B = np.array([np.sqrt(2) * np.cos(k @ X - t * pi / 2) for k, t in wv]); dB = np.array([[-np.sqrt(2) * k[i] * np.sin(k @ X - t * pi / 2) for i in r3] for k, t in wv]); nb = len(wv)
    def bg(sz): A = sz * rs.normal(size=nb) / 5; return A @ B, np.einsum("k,kiq->iq", A, dB)
    sz = (.02, .002, .004)[case]; HB = np.array([[[-k[i] * k[j] * b for j in r3] for i in r3] for (k, t), b in zip(wv, B)]); n0, f0 = bg(sz), bg(sz); cn, cf = n0[0] @ B.T / Q, f0[0] @ B.T / Q; M = .01 * (1 + .5 * np.cos(X[0]) * np.cos(X[1] + 1)); mf = .6 * M; P0 = np.outer(np.array([2, -3, 6]) / 7 * 1.5 * pe, np.ones(Q)) + .1 * pe * np.stack([bg(1.)[0] for _ in r3]); 
    if case: cf = -cn; f0 = -n0[0], -n0[1]; P0 = np.outer(np.array([2, -3, 6]) / 7 * .3 * door, np.ones(Q)); M = -(1 + f0[0]) * np.einsum("k,kiiq->q", cf, HB) / (2 * pi * G); mf = 0 * M
    Hn, Hf = (np.einsum("k,kijq->ijq", z, HB) for z in (cn, cf)); oo = lambda a, b: np.einsum("iq,jq->ijq", a, b); n, f = 1 + n0[0], 1 + f0[0]; HN = Hn / f - (oo(n0[1], f0[1]) + oo(f0[1], n0[1])) / f ** 2 - n * Hf / f ** 2 + 2 * n * oo(f0[1], f0[1]) / f ** 3; S = dict(n=n, f=f, dn=n0[1], df=f0[1], P=P0, G=G, W=W, slope=slope, rise=rise)
    A4 = np.concatenate([B, np.ones((1, Q))]); TT, LO = [], []
    for j, (k, t) in enumerate(wv): k = k.astype(float); u, v = np.linalg.svd(np.outer(k, k))[2][1:]; kk = k / np.linalg.norm(k); TT += [(j, np.outer(u, u) - np.outer(v, v)), (j, np.outer(u, v) + np.outer(v, u))]; LO += [(j, np.outer(kk, u) + np.outer(u, kk)), (j, np.outer(kk, v) + np.outer(v, kk)), (j, np.outer(kk, kk) - I3 / 3)]
    z0 = lambda *s: np.zeros(s + (Q,)); names = [("a", j) for j in range(nb)] + [("d", j) for j in range(nb)] + [("b", j, i) for j in range(nb) for i in r3] + [("u", j) for j in range(nb)] + [("p", j, i) for j in range(nb + 1) for i in r3] + [("s", j) for j in range(len(TT))] + [("x", j, i) for j in range(nb + 1) for i in r3]; nn = len(names); allnames = names + [("L", j) for j in range(len(LO))]
    def reading(c, tm):
        R = dict(a=z0(), da=z0(3), d=z0(), dd=z0(3), dt=z0(), s=z0(3, 3), ds=z0(3, 3, 3), st=z0(3, 3), b=z0(3), db=z0(3, 3), sp=z0(), du=z0(3), p=z0(3), x=z0(3), xt=z0(3)); q = c[0]; j = c[1]; TL = LO if q == "L" else TT
        if tm:
            if q == "d": R["dt"] = B[j]
            if q in "sL": R["st"] = np.multiply.outer(TL[j][1], B[TL[j][0]])
            if q == "x": R["xt"][c[2]] = A4[j]
            return R
        if q in "ad": R[q], R["d" + q] = B[j], dB[j]
        if q == "b": R["b"][c[2]] = B[j]; R["db"][:, c[2]] = dB[j]
        if q == "u": R["du"] = dB[j]
        if q == "p": R["p"][c[2]] = A4[j]
        if q in "sL": R["s"] = np.multiply.outer(TL[j][1], B[TL[j][0]]); R["ds"] = np.einsum("ij,mq->mijq", TL[j][1], dB[TL[j][0]])
        if q == "x": R["x"][c[2]] = A4[j]
        return R
    keys = [("a", ()), ("da", (3,)), ("d", ()), ("dd", (3,)), ("dt", ()), ("s", (3, 3)), ("ds", (3, 3, 3)), ("st", (3, 3)), ("b", (3,)), ("db", (3, 3)), ("sp", ()), ("du", (3,)), ("p", (3,)), ("x", (3,)), ("xt", (3,))]; ix = [(k, i) for k, s in keys for i in np.ndindex(*s)]; J = len(ix)
    def full(R):
        be = lambda R: R["a"] / f - n * R["d"] / f ** 2; dbe = R["da"] / f - R["a"] * S["df"] / f ** 2 - (S["dn"] * R["d"] + n * R["dd"]) / f ** 2 + 2 * n * R["d"] * S["df"] / f ** 3
        return moving(S, R, None) + M * f ** 5 / (2 * n) * ((R["xt"] + R["b"]) ** 2).sum(0), still_part(S, R) + M * ((R["x"] * dbe).sum(0) - R["d"] / f * be(R)) + mf * (R["x"] * R["du"]).sum(0) + M / 2 * np.einsum("iq,ijq,jq->q", R["x"], HN, R["x"])
    def unit(*ii):
        R = {k: z0(*s) for k, s in keys}
        for k, i in ii: R[k][i] = R[k][i] + 1.
        return R
    dg = [full(unit(i)) for i in ix]; LQ = np.zeros((J, J, Q))
    for i in range(J):
        LQ[i, i] = dg[i][0] - dg[i][1]
        for j in range(i): t = full(unit(ix[i], ix[j])); LQ[i, j] = LQ[j, i] = (t[0] - t[1] - LQ[i, i] - LQ[j, j]) / 2
    rd = lambda tm: np.stack([np.stack([np.broadcast_to(r[k][i], (Q,)) for k, i in ix]) for r in (reading(c, tm) for c in allnames)]); V, T = rd(False), rd(True); mm = len(allnames)
    LV, LT = np.einsum("ijq,njq->niq", LQ, V, optimize=True), np.einsum("ijq,njq->niq", LQ, T, optimize=True); fl = lambda A: A.reshape(mm, -1); vv, tv, tt = fl(V) @ fl(LV).T / Q, fl(T) @ fl(LV).T / Q, fl(T) @ fl(LT).T / Q
    # row a (a change), column q (the ripple): d/dt(tt q' + tv q) - tv^T q' - vv q = 0
    A_, B_, C_ = tt[:, :nn], (tv - tv.T)[:, :nn], -vv[:, :nn]; A, Bm, C = A_[:nn], B_[:nn], C_[:nn]; Z = np.zeros((nn, nn)); I = np.eye(nn)
    be_al = sl.eig(np.block([[-Bm, -C], [I, Z]]), np.block([[A, Z], [Z, I]]), homogeneous_eigvals=True); (al, be), vec = be_al; fin = np.abs(al) < 3 * np.abs(be); s = al[fin] / be[fin]; q = vec[nn:, fin]; q = q / np.linalg.norm(q, axis=0)
    res = (A_[nn:] @ q) * s ** 2 + (B_[nn:] @ q) * s + C_[nn:] @ q; small = np.abs((A @ q) * s ** 2 + (Bm @ q) * s + C @ q).max()   # what the three equations more leave over, mode by mode; modes of one frequency may be mixed
    if MUT: res = (A @ q) * s ** 2 + (Bm @ q) * s + C @ q
    like = (np.abs(s.real) < 1e-3) & (np.min(np.abs(np.abs(s.imag)[:, None] - np.sqrt([1, 2, 3])), 1) < (.1, .02, .02)[case]); used = np.zeros(len(s), bool); least = []   # like: runs like light. In cases 1 and 2 the waves lie within .006 of light's and the next ripple .066 away   # ripples of one frequency may be mixed: the least of any mixture
    for i in range(len(s)):
        if used[i]: continue
        g = np.abs(s - s[i]) < 1e-6; used |= g; Qb = np.linalg.qr(q[:, g])[0]; R1 = (A_[nn:] @ Qb) * s[i] ** 2 + (B_[nn:] @ Qb) * s[i] + C_[nn:] @ Qb
        if MUT: R1 = (A @ Qb) * s[i] ** 2 + (Bm @ Qb) * s[i] + C @ Qb
        least.append((np.linalg.svd(R1, compute_uv=False).min(), like[i]))
    want = 2 * (len(TT) + 3 * (nb + 1)); fast = like.sum(); lw, lm = min(x for x, y in least if y), min(x for x, y in least if not y)
    return dict(n=len(s), want=want, small=small, fast=int(fast), lw=lw, lm=lm)
def tell_d(d):
    z, one, two = d
    return [(z["n"] == z["want"] and z["small"] < 1e-8, "LCC14's box, with the names kept: %d ripples, as many as two waves and matter need (%d)" % (z["n"], z["want"])),
            (min(z["lw"], z["lm"]) > 1e-6, "that box, all changes of the shape allowed, as LCC14's Around asks: none of the %d is left; they miss the three equations more by at least %.0e (the %d that run like light: %.0e). Its fields are drawn at random and solve none of their own equations" % (z["n"], min(z["lw"], z["lm"]), z["fast"], z["lw"])),
            (all(o["n"] == o["want"] and o["fast"] == 104 for o in (one, two)) and one["lw"] > 1e-6 and 3 < two["lw"] / one["lw"] < 5, "boxes whose fields solve the clock's own equation: the %d ripples that run like light still miss, by at least %.1e, and %.1e at twice the depth: by second order in the depth. The others miss by at least %.0e and %.0e" % (one["fast"], one["lw"], two["lw"], one["lm"], two["lm"]))]
def part_e(_):
    import sympy as sp, random
    random.seed(15); X = sp.symbols("t x y z"); d = sp.diff
    def poly(deg=3): return sum(random.randint(-3, 3) * sp.Mul(*[random.choice(X) for _ in range(random.randint(0, deg))]) for _ in range(6))
    M = 5 + sum(random.randint(-2, 2) * sp.Mul(*[random.choice(X[1:]) for _ in range(random.randint(1, 3))]) for _ in range(4)); kap = sp.Symbol("k"); fld = {"a": poly(), "d": poly()}; fld.update({"b%d" % i: poly() for i in r3}); fld.update({"x%d" % i: poly() for i in r3})
    h = [poly(4) for _ in r3]; C = lambda v: [d(v[2], X[2]) - d(v[1], X[3]), d(v[0], X[3]) - d(v[2], X[1]), d(v[1], X[1]) - d(v[0], X[2])]   # a shape with no slopes that add up: curl of a traceless symmetric one, made symmetric twice over
    p = [[None] * 3 for _ in r3]; g = {(i, j): poly(5) for i in r3 for j in r3 if i <= j}; g[2, 2] = -g[0, 0] - g[1, 1]; H = sp.Matrix(3, 3, lambda i, j: g[min(i, j), max(i, j)]); eps = sp.LeviCivita
    s = sp.Matrix(3, 3, lambda i, j: sp.expand(sum(eps(i, a, b) * eps(j, c, e) * d(H[b, e], X[1 + a], X[1 + c]) for a in r3 for b in r3 for c in r3 for e in r3 if eps(i, a, b) != 0 and eps(j, c, e) != 0)))   # symmetric, no slopes that add up
    # its trace away, keeping both: subtract the like piece of a function psi with lap psi = trace: choose H so instead
    J = {}; names = ["a", "d"] + ["b%d" % i for i in r3] + ["x%d" % i for i in r3] + ["s%d%d" % (i, j) for i in r3 for j in r3]
    for q in names: J[q] = [sp.Symbol(q)] + [sp.Symbol(q + "_%d" % c) for c in r4]
    a, dd = J["a"], J["d"]; b = [J["b%d" % i] for i in r3]; x = [J["x%d" % i] for i in r3]; S = [[J["s%d%d" % (i, j)] for j in r3] for i in r3]; m = sp.Symbol("M"); del1 = lambda i, j: 1 if i == j else 0; db = sum(b[i][2 + i] for i in r3); tw = lambda i, j: S[i][j][1] - b[j][2 + i] - b[i][2 + j] + sp.Rational(2, 3) * del1(i, j) * db; beat = [a[c] - dd[c] for c in range(5)]
    be = 8 * sum(dd[2 + i] * a[2 + i] for i in r3) + sum(-S[i][j][2 + q] ** 2 / 4 + S[i][j][2 + q] * S[q][j][2 + i] / 2 for i in r3 for j in r3 for q in r3) - sum((dd[2 + q] + a[2 + q]) * S[i][q][2 + i] for i in r3 for q in r3)
    L = sum(tw(i, j) ** 2 for i in r3 for j in r3) / (4 * kap) + be / kap + m / 2 * sum((x[i][1] + b[i][0]) ** 2 for i in r3) - m * (sum(x[i][0] * beat[2 + i] for i in r3) - dd[0] * beat[0])
    # a test shape without trace and without slopes that add up: two waves' sum of polynomials in crests
    V = sp.zeros(3)
    for k, u, v in ((1, (0, 1, 0), (0, 0, 1)), (2, (1, 0, 0), (0, 0, 1)), (3, (1, 0, 0), (0, 1, 0))):
        F1, F2 = poly(3).subs({X[i]: 0 for i in (1, 2, 3) if i != k}), poly(3).subs({X[i]: 0 for i in (1, 2, 3) if i != k}); U, W_ = sp.Matrix(u), sp.Matrix(v); V += F1 * (U * U.T - W_ * W_.T) + F2 * (U * W_.T + W_ * U.T)
    val = dict(fld); val.update({"s%d%d" % (i, j): V[i, j] for i in r3 for j in r3}); sub = {m: M}
    for q in names:
        sub[J[q][0]] = val[q]
        for c in r4: sub[J[q][1 + c]] = d(val[q], X[c])
    EL = lambda q: sp.expand(d(L, J[q][0]).subs(sub, simultaneous=True) - sum(d(d(L, J[q][1 + c]).subs(sub, simultaneous=True), X[c]) for c in r4)); Ea, Ed = EL("a"), EL("d"); Eb, Ex = [EL("b%d" % i) for i in r3], [EL("x%d" % i) for i in r3]; Es = sp.Matrix(3, 3, lambda i, j: EL("s%d%d" % (i, j))); Es = (Es + Es.T) / 2; Es = Es - sp.eye(3) * Es.trace() / 3
    B = val["a"] - val["d"]; c5 = 6 if MUT else 5; bad = [sp.expand(12 * (sum(d(Es[i, j], X[1 + i]) for i in r3) + (d(Eb[j], X[0]) + Ex[j]) / 2 + d(Ea + Ed, X[1 + j]) / 12) - (B * d(M, X[1 + j]) - c5 * M * d(B, X[1 + j]))) for j in r3]
    return [(all(v == 0 for v in bad), "a cloud in flat space: the equations of LCC14's Around, put together, leave B dM = 5 M dB for B, the ripple of the clock's rate: where the cloud is even B is even too, so matter does not gather there")]
if __name__ == "__main__":
    jobs = [(part_a, 0)] + [(part_b, i) for i in r3] + [(part_c, 1500 + i) for i in range(12)] + [(part_d, i) for i in r3] + [(part_e, 0)]
    with ProcessPoolExecutor(8) as ex: got = [x.result() for x in [ex.submit(g, i) for g, i in jobs]]
    turned = [g[0] for g in got[4:16]]; worst = max(abs(o) / s for o, s in turned); got[16:19] = [tell_d(got[16:19])]; got[4:16] = [[(worst < 1e-4, "the halo turns: against 12 changes of all fields the action's change is at most %.0e of what its parts add up to" % worst)]]
    LG = [("PASS " if c else "FAIL ") + s for g in got for c, s in g]; bad = sum(x.startswith("FAIL") for x in LG); LG.append("\n%d of %d pass%s" % (len(LG) - bad, len(LG), ", with wrong formulas in (b), (c), (d, the misses) and (e)" * MUT)); print("\n".join(LG))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lcc16_known%s.out" % ("_MUTATE" * MUT)), "w").write("\n".join(LG) + "\nTermination line: LCC16; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.\n"); sys.exit(bad > 0)
