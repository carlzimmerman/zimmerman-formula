#!/usr/bin/env python3
"""LCC14: known answers for the definitions in LCC14_Statement.lean, copied here line by line (world, moving, holding, bent, strain, bulk).
(a) S1, no matter: the second order of the whole action (all ten parts of the metric from their definition, helper, push), over a periodic world with an uneven galaxy, against moving - holding, with the push above its edge, between door and edge, and off. (b) S1 for matter, one bit at a time.
(c) S4, S5 by another road: every ripple of an uneven weak galaxy in a box is put into the action at once, with 26 waves in each field, and the frequencies are counted: twice (two waves + matter) and no more, none growing faster than 2 la.
(d) S2: weights. (e) how weak galaxies are. (f) S6's packet and F5's swirl put into the equations.
python3 -B lcc14_known.py -> lcc14_known.out, about a minute, parts side by side | MUTATE -> lcc14_known_MUTATE.out, exit 1. Information only."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "2")
import numpy as np, itertools, sys
from concurrent.futures import ProcessPoolExecutor
MUT = "MUTATE" in sys.argv; pi = np.pi; r3 = range(3); r4 = range(4); I3 = np.eye(3); e_ = lambda s, *a: np.einsum(s, *a, optimize=True)
# ---------- the push's rule, LCC1
def rule(G, a0, D0, eps):
    k = 4 * pi * G / a0; edge = D0 / (1 - D0); xg, wg = np.polynomial.legendre.leggauss(30)
    def E(p):
        D = k * np.asarray(p, float); lo = (D - D0) / eps; B = 1 + eps - D; hi = (-B + np.sqrt(B * B + 4 * eps * D)) / (2 * eps); return np.where(D <= D0, 0., np.where(lo <= edge, lo, hi))
    door, pe = D0 / k, (D0 + eps * edge) / k; slope = lambda p: a0 * E(p); I = lambda a, b: sum(w / 2 * (b - a) * slope(a + (b - a) * (1 + x) / 2) for x, w in zip(xg, wg))
    W = lambda p: np.where(p <= door, 0., np.where(p <= pe, I(door, np.minimum(p, pe)), I(door, pe) + I(pe, np.maximum(p, pe))))
    rise = lambda p: np.where(slope(p) == 0, 0., 4 * pi * G / ((slope(p) > a0 * edge) * (a0 / (a0 + slope(p))) ** 2 + eps))
    return door, pe, slope, W, rise
np.seterr(all="ignore")   # Accelerate's products raise false alarms
mv = lambda M: np.moveaxis(M, (0, 1), (-2, -1)); bk = lambda M: np.moveaxis(M, (-2, -1), (0, 1)); inv = lambda M: bk(np.linalg.inv(mv(M))); det = lambda M: np.linalg.det(mv(M)); one_ = lambda v: np.multiply.outer(I3, v)
# ---------- the statement's formulas. S: dict n, f, dn, df, P, G and the rule; R: dict of the ripple's values and slopes: a, da, d, dd, dt (rate of d), s, ds, st, b, db[i, j] = slope i of b_j, sp (spread of l), du, p
def twist(R): return R["st"] - R["db"] - np.swapaxes(R["db"], 0, 1) + 2 / 3 * one_(e_("ii...->...", R["db"]))
def swell(S, R): f, n = S["f"], S["n"]; return f / n * (6 * R["dt"] / f - e_("ii...->...", R["db"]) - 6 * (R["b"] * S["df"]).sum(0) / f - 3 * R["sp"] / f ** 6)
def moving(S, R, old=0.):   # old, only in part (c): None = the helper's own equation put in (swell = 0); a number = no helper, and that number times theta^2: the clock before 26 December
    f, n = S["f"], S["n"]; R = {**R, "sp": 0 * R["sp"]} if old else R; return (f ** 7 / (4 * n) * (twist(R) ** 2).sum((0, 1)) - (0 if old is None else 2 / 3 + old) * n * f ** 5 * swell(S, R) ** 2) / (16 * pi * S["G"])
def bent(S, R):
    n, f, dn, df, s, ds, da, dd = S["n"], S["f"], S["dn"], S["df"], R["s"], R["ds"], R["da"], R["dd"]; s2 = e_("im...,mj...->ij...", s, s); w = dn * f + n * df
    return 8 * (dd * da).sum(0) - (6 if MUT else 8) * (e_("ij...,i...,j...->...", s, dn, dd) + e_("ij...,i...,j...->...", s, da, df)) + 8 * (e_("ij...,i...,j...->...", s2, dn, df) - e_("ii...->...", s2) / 4 * (dn * df).sum(0)) \
        + n * f * (-(ds ** 2).sum((0, 1, 2)) / 4 + e_("mij...,imj...->...", ds, ds) / 2) - e_("m...,iim...->...", dn * R["d"] + n * dd + df * R["a"] + f * da, ds) \
        + e_("m...,ij...,imj...->...", w, s, ds) - e_("m...,ij...,mij...->...", w, s, ds) + e_("m...,mi...,jji...->...", w, s, ds)
def pull_veer(S, R):
    A = np.sqrt((S["P"] ** 2).sum(0)); v = S["P"] / np.where(A == 0, 1, A); f = S["f"]; ld = A / f ** 4; s1 = e_("ij...,i...,j...->...", R["s"], v, v); vp = (v * R["p"]).sum(0)
    return v, ld, s1, vp / f ** 4 + ld * (s1 / 2 - 4 * R["d"] / f), (R["p"] - vp * v) / f ** 4
def strain(S, R):
    v, P, s1, z, y = pull_veer(S, R); n, f = S["n"], S["f"]; q = R["d"] / f; s2 = (R["s"] ** 2).sum((0, 1)); W, W1, W2 = S["W"](P), S["slope"](P), S["rise"](P); PP = np.where(P == 0, 1, P)
    return f ** 5 * (R["a"] * (5 * W * q + W1 * z) + n * (10 * W * q ** 2 - W * s2 / 4 + W2 * z ** 2 / 2 + W1 * ((y ** 2).sum(0) / (2 * PP) + e_("ij...,i...,j...->...", R["s"], v, y) + s1 * z / 2 + q * z + P * (2 * q * s1 - (1 / 4 if MUT else 3 / 8) * s1 ** 2 + s2 / 4 - 6 * q ** 2))))
def still_part(S, R): return -bent(S, R) / (16 * pi * S["G"]) - (R["p"] * R["du"]).sum(0) + strain(S, R)
# ---------- the whole action by definition
def metric(N, V, h, dN, dV, dh):
    lo = e_("ij...,j...->i...", h, V); g = np.zeros((4, 4) + N.shape); k = np.zeros((4, 4, 4) + N.shape); g[0, 0] = -N ** 2 + e_("i...,i...->...", lo, V); g[0, 1:] = g[1:, 0] = lo; g[1:, 1:] = h
    for c in r4:
        dl = e_("ij...,j...->i...", dh[c], V) + e_("ij...,j...->i...", h, dV[c]); k[c, 0, 0] = -2 * N * dN[c] + e_("i...,i...->...", dl, V) + e_("i...,i...->...", lo, dV[c]); k[c, 0, 1:] = k[c, 1:, 0] = dl; k[c, 1:, 1:] = dh[c]
    return g, k
def theta(g, k, I, Gm):
    lap = 1 / np.sqrt(-I[0, 0]); dI = -e_("ad...,cde...,eb...->cab...", I, k, I); tr = e_("ccd...->d...", Gm); return e_("a...,a...->...", -(lap ** 3 / 2) * dI[:, 0, 0], I[:, 0]) - lap * e_("aa...->...", dI[:, :, 0]) - lap * e_("b...,b...->...", tr, I[:, 0])
def part_a(which):
    rs = np.random.default_rng(140 + which); G, a0, D0, eps = .02, .7, .2, .05; door, pe, slope, W, rise = rule(G, a0, D0, eps); n_ = 7; ax = np.arange(n_) * 2 * pi / n_; X = np.stack(np.meshgrid(*[ax] * 4, indexing="ij")); one = np.ones(X.shape[1:])
    def trig(shape=(), K=3, sz=1., static=False):
        w = [np.array(q) for q in itertools.product((-1, 0, 1), repeat=4) if any(q[1:]) and (q[0] == 0 or not static)]; w = [w[i] for i in rs.permutation(len(w))[:K]]; A = sz * rs.normal(size=(K,) + shape); ph = rs.uniform(0, 6, (K,) + shape); f = 0; d = [0] * 4
        for k in range(K):
            z = np.multiply.outer(np.ones(shape), np.tensordot(w[k], X, 1)) + np.multiply.outer(ph[k], one); AA = np.multiply.outer(A[k], one); f = f + AA * np.cos(z)
            for c in r4: d[c] = d[c] - w[k][c] * AA * np.sin(z)
        return f, np.stack(d)
    def tf(t): S = lambda m: (m + np.swapaxes(m, 0, 1)) / 2 - np.multiply.outer(I3, np.trace(m)) / 3; return S(t[0]), np.stack([S(x) for x in t[1]])
    n0, f0 = trig(sz=.05, static=True), trig(sz=.05, static=True); n0, f0 = (n0[0] + 1.1, n0[1]), (f0[0] + .95, f0[1]); Y = trig(sz=.3, static=True); lev = [1.5 * pe, (door + pe) / 2, .4 * door][which]; dr = np.array([2, -3, 6]) / 7
    P0 = trig((3,), sz=.03 * lev if which != 1 else .001 * lev, static=True)[0] + np.multiply.outer(dr * lev, f0[0] ** 4); a, d, u = trig(), trig(), trig(); s = tf(trig((3, 3))); b, l, p = trig((3,)), trig((3,)), trig((3,), sz=(.02 if which == 1 else 1.))
    ld = np.sqrt((P0 ** 2).sum(0)) / f0[0] ** 4; assert [(ld > 1.2 * pe).all(), ((ld > 1.0005 * door) & (ld < .9995 * pe)).all(), (ld < .8 * door).all()][which]
    def dens(r):
        nn, dn, ch, dc = n0[0] + r * a[0], n0[1] + r * a[1], f0[0] + r * d[0], f0[1] + r * d[1]; N = nn / ch; dN = dn / ch - nn * dc / ch ** 2; hh = one_(one) + r * s[0]; h = ch ** 4 * hh; dh = np.stack([4 * ch ** 3 * dc[c] * hh + ch ** 4 * r * s[1][c] for c in r4])
        g, k = metric(N, r * b[0], h, dN, r * b[1], dh); I = inv(g); Gm = .5 * (e_("cd...,adb...->cab...", I, k) + e_("cd...,bda...->cab...", I, k) - e_("cd...,dab...->cab...", I, k)); vol = np.sqrt(-det(g)); th = theta(g, k, I, Gm); tr = e_("ccd...->d...", Gm)
        lag = vol * (e_("ab...,cad...,dbc...->...", I, Gm, Gm) - e_("ab...,cab...,c...->...", I, Gm, tr)); rt = np.sqrt(det(h)); sp = r * sum(l[1][i + 1][i] for i in r3) / rt / N; P = (P0 + r * p[0]) / rt; Yy = Y[0] + r * u[0]; dy = (Y[1] + r * u[1]) / N - Yy * dN / N ** 2
        return np.mean((lag + vol * (4 * th * sp - 6 * sp * sp)) / (16 * pi * G) + vol * ((P * dy[1:]).sum(0) - W(np.sqrt(e_("ij...,i...,j...->...", h, P, P))) + Yy / N * (P * dN[1:]).sum(0) / N))
    r = 1e-3 if which != 1 else 5e-4; D = dens(0); q = lambda r: (dens(r) + dens(-r) - 2 * D) / (2 * r * r); T = (4 * q(r) - q(2 * r)) / 3
    S = dict(n=n0[0], f=f0[0], dn=n0[1][1:], df=f0[1][1:], P=P0, G=G, W=W, slope=slope, rise=rise); R = dict(a=a[0], da=a[1][1:], d=d[0], dd=d[1][1:], dt=d[1][0], s=s[0], ds=s[1][1:], st=s[1][0], b=b[0], db=b[1][1:], sp=sum(l[1][i + 1][i] for i in r3), du=u[1][1:], p=p[0])
    Q = np.mean(moving(S, R) - still_part(S, R)); return [(abs(T / Q - 1) < 1e-6, "S1, no matter, push %s: second order of the whole action %.7f, moving - holding %.7f, of it the push's strain %.3f" % (["above its edge", "between door and edge", "off"][which], T, Q, np.mean(strain(S, R))))]
def part_b(_):
    rs = np.random.default_rng(142); e = []
    for case in range(200):
        M, m, F = rs.uniform(.2, 1, 3); c = {q: rs.normal(size=4) * .2 for q in "nfYadu"}; H = {q: (lambda A: (A + A.T) / 2)(rs.normal(size=(3, 3))) * .2 for q in "nfYadu"}; s = rs.normal(size=(3, 3)); s = s + s.T; s -= I3 * np.trace(s) / 3; b, x, xt = rs.normal(size=(3, 3)); val = lambda q, X: c[q][0] + c[q][1:] @ X + X @ H[q] @ X / 2
        n, f = lambda X: 1 + val("n", X), lambda X: 1 + val("f", X)
        def L(r): X = r * x; ch = f(X) + r * val("d", X); N = (n(X) + r * val("a", X)) / ch; V = r * (xt + b); return -M * np.sqrt(N ** 2 - ch ** 4 * V @ (I3 + r * s) @ V) - m * F * (val("Y", X) + r * val("u", X))
        q = lambda r: (L(r) + L(-r) - 2 * L(0)) / (2 * r * r); T = (4 * q(1e-3) - q(2e-3)) / 3; n0, f0, dn, df = n(0 * x), f(0 * x), c["n"][1:], c["f"][1:]; a, d, da, dd = c["a"][0], c["d"][0], c["a"][1:], c["d"][1:]
        tN = x @ (H["n"] / f0 - (np.outer(dn, df) + np.outer(df, dn)) / f0 ** 2 - n0 * H["f"] / f0 ** 2 + 2 * n0 * np.outer(df, df) / f0 ** 3) @ x; be = a / f0 - n0 * d / f0 ** 2; dbe = da / f0 - a * df / f0 ** 2 - (dn * d + n0 * dd) / f0 ** 2 + 2 * n0 * d * df / f0 ** 3; g = xt + b
        e.append(abs(T - (M * f0 ** 5 / (2 * n0) * g @ g - M * (tN / 2 + x @ dbe - (-1 if MUT else 1) * d / f0 * be) - m * F * (x @ H["Y"] @ x / 2 + x @ c["u"][1:]))))
    return [(max(e) < 1e-6, "S1, matter, 200 bits: worst difference %.0e" % max(e))]
# ---------- (c) all ripples of a weak uneven galaxy in a box at once
def part_c(_):
    import scipy.linalg as sl
    rs = np.random.default_rng(5); G, a0, D0, eps = 1 / (16 * pi), .004, .2, .05; door, pe, slope, W, rise = rule(G, a0, D0, eps); n_ = 8; ax = np.arange(n_) * 2 * pi / n_; X = np.stack(np.meshgrid(*[ax] * 3, indexing="ij")).reshape(3, -1); Q = X.shape[1]
    ks = [np.array(k) for k in itertools.product((-1, 0, 1), repeat=3) if any(k) and k > (0, 0, 0)]; wv = [(k, t) for k in ks for t in (0, 1)]                     # 13 directions, cos and sin: 26 waves
    B = np.array([np.sqrt(2) * np.cos(k @ X - t * pi / 2) for k, t in wv]); dB = np.array([[-np.sqrt(2) * k[i] * np.sin(k @ X - t * pi / 2) for i in r3] for k, t in wv]); nb = len(wv)
    def bg(sz): A = sz * rs.normal(size=nb) / 5; return A @ B, np.einsum("k,kiq->iq", A, dB)
    n0, f0 = bg(.02), bg(.02); M = .01 * (1 + .5 * np.cos(X[0]) * np.cos(X[1] + 1)); mf = .6 * M; P0 = np.outer(np.array([2, -3, 6]) / 7 * 1.5 * pe, np.ones(Q)) + .1 * pe * np.stack([bg(1.)[0] for _ in r3]); n, f = 1 + n0[0], 1 + f0[0]; S = dict(n=n, f=f, dn=n0[1], df=f0[1], P=P0, G=G, W=W, slope=slope, rise=rise)
    A4 = np.concatenate([B, np.ones((1, Q))]); TT = []
    for j, (k, t) in enumerate(wv): u, v = np.linalg.svd(np.outer(k, k).astype(float))[2][1:]; TT += [(j, np.outer(u, u) - np.outer(v, v)), (j, np.outer(u, v) + np.outer(v, u))]
    z0 = lambda *s: np.zeros(s + (Q,)); names = [("a", j) for j in range(nb)] + [("d", j) for j in range(nb)] + [("b", j, i) for j in range(nb) for i in r3] + [("u", j) for j in range(nb)] + [("p", j, i) for j in range(nb + 1) for i in r3] + [("s", j) for j in range(len(TT))] + [("x", j, i) for j in range(nb + 1) for i in r3]; nn = len(names)
    # every form is a sum of products of linear readings; polarise by rows: value and rate of each unknown
    def reading(c, tm):
        R = dict(a=z0(), da=z0(3), d=z0(), dd=z0(3), dt=z0(), s=z0(3, 3), ds=z0(3, 3, 3), st=z0(3, 3), b=z0(3), db=z0(3, 3), sp=z0(), du=z0(3), p=z0(3), x=z0(3), xt=z0(3)); q = c[0]; j = c[1]
        if tm:
            if q == "d": R["dt"] = B[j]
            if q == "s": R["st"] = np.multiply.outer(TT[j][1], B[TT[j][0]])
            if q == "x": R["xt"][c[2]] = A4[j]
            return R
        if q in "ad": R[q], R["d" + q] = B[j], dB[j]
        if q == "b": R["b"][c[2]] = B[j]; R["db"][:, c[2]] = dB[j]
        if q == "u": R["du"] = dB[j]
        if q == "p": R["p"][c[2]] = A4[j]
        if q == "s": R["s"] = np.multiply.outer(TT[j][1], B[TT[j][0]]); R["ds"] = np.einsum("ij,mq->mijq", TT[j][1], dB[TT[j][0]])
        if q == "x": R["x"][c[2]] = A4[j]
        return R
    # quadratic forms by their matrices at each place: probe the pointwise forms on a basis of the jet
    keys = [("a", ()), ("da", (3,)), ("d", ()), ("dd", (3,)), ("dt", ()), ("s", (3, 3)), ("ds", (3, 3, 3)), ("st", (3, 3)), ("b", (3,)), ("db", (3, 3)), ("sp", ()), ("du", (3,)), ("p", (3,)), ("x", (3,)), ("xt", (3,))]; ix = [(k, i) for k, s in keys for i in np.ndindex(*s)]; J = len(ix)
    def full(R):
        be = lambda R: R["a"] / f - n * R["d"] / f ** 2; dbe = R["da"] / f - R["a"] * S["df"] / f ** 2 - (S["dn"] * R["d"] + n * R["dd"]) / f ** 2 + 2 * n * R["d"] * S["df"] / f ** 3
        mo = moving(S, R, .1 if MUT else None) + M * f ** 5 / (2 * n) * ((R["xt"] + R["b"]) ** 2).sum(0); return mo, still_part(S, R) + M * ((R["x"] * dbe).sum(0) - R["d"] / f * be(R)) + mf * (R["x"] * R["du"]).sum(0)
    def unit(*ii):
        R = {k: z0(*s) for k, s in keys}
        for k, i in ii: R[k][i] = R[k][i] + 1.
        return R
    dg = [full(unit(i)) for i in ix]; LQ = np.zeros((J, J, Q))
    for i in range(J):
        LQ[i, i] = dg[i][0] - dg[i][1]
        for j in range(i): t = full(unit(ix[i], ix[j])); LQ[i, j] = LQ[j, i] = (t[0] - t[1] - LQ[i, i] - LQ[j, j]) / 2
    rd = lambda tm: np.stack([np.stack([np.broadcast_to(r[k][i], (Q,)) for k, i in ix]) for r in (reading(c, tm) for c in names)]); V, T = rd(False), rd(True)
    LV, LT = np.einsum("ijq,njq->niq", LQ, V, optimize=True), np.einsum("ijq,njq->niq", LQ, T, optimize=True); fl = lambda A: A.reshape(nn, -1); vv, tv, tt = fl(V) @ fl(LV).T / Q, fl(T) @ fl(LV).T / Q, fl(T) @ fl(LT).T / Q
    # d/dt(tt q' + tv q) = tv^T q' + vv q; q ~ e^{s t}
    A, Bm, C = tt, tv - tv.T, -vv; Z = np.zeros((nn, nn)); I = np.eye(nn); al, be = sl.eig(np.block([[-Bm, -C], [I, Z]]), np.block([[A, Z], [Z, I]]), right=False, homogeneous_eigvals=True); big = np.sort(np.abs(al) / np.maximum(np.abs(be), 1e-300)); gap = big[big > 3].min(); fin = np.abs(al) < 3 * np.abs(be); s = al[fin] / be[fin]; want = 2 * (len(TT) + 3 * (nb + 1))
    fast = np.abs(s) > .5; wk = sorted(np.abs(k @ k) ** .5 for k in ks); lim = np.array(sorted(2 * 2 * [w for w in wk])); mu = np.sqrt(max((4 * pi * G * M).max(), 1e-12)); near = np.sort(np.abs(s[fast].imag)); off = np.abs(near - np.sort(np.concatenate([lim, lim]))[:len(near)]).max() if len(near) == 2 * len(lim) else 9
    return [(len(s) == want and gap > 1e5, "S4 by counting: %d unknowns, %d frequencies below 3 and none from there to %.0e (what is above is infinite, to rounding: fields that follow at once; the helper's own equation is put in by hand); two waves and matter would have %d" % (nn, len(s), gap, want)), (fast.sum() == 2 * len(TT) and off < .1 and abs(s[fast].real).max() < 1e-6, "of them %d within %.3f of light's, growing by less than %.0e" % (fast.sum(), off, abs(s[fast].real).max())),
            (s[~fast].real.max() < 2 * mu and s[~fast].real.max() > .1 * mu, "the other %d are matter's: fastest growth %.4f = %.2f la, S5's bound is 2 la" % ((~fast).sum(), s[~fast].real.max(), s[~fast].real.max() / mu))]
def part_d(_):
    r = np.geomspace(1e-6, 1e6, 400001); T = lambda y: np.sum((y[1:] + y[:-1]) / 2 * np.diff(r)); o = 0
    for q in (1e-3, 1., 30.):
        for p in (.3, .5, .501, .6, 1., 3.):
            for R in (1., 1e3): F = (1 + r ** 2) ** (-p / 2) * np.exp(-r / R); dF = F * (-p * r / (1 + r ** 2) - 1 / R); o = max(o, T(F ** 2 / (q ** 2 + r ** 2) * r ** 2) / (4 * T(dF ** 2 * r ** 2)))
    return [(.5 < o * (1.3 if MUT else 1) < 1, "S2: the largest share of four times the slopes that a round function reaches is %.3f, below 1" % (o * (1.3 if MUT else 1)))]
def part_e(_):
    c, G, eps, D0 = 299792.458, 4.30091e-3, .003, .0741; out = []; top = 0
    for a0 in (.94e-10, 1.13e-10):
        a = a0 * 3.0857e10
        for Mb, Re in ((1e7, 480), (1e8, 720), (1e9, 1200), (1e10, 2100), (1e11, 3600), (3e11, 5400), (1e12, 9000)):
            r = np.geomspace(10, 1e8, 100001); m = Mb * r ** 3 / (r ** 2 + Re ** 2) ** 1.5; gN = G * m / r ** 2; A, B = 1 - eps, -(gN + eps * a); g = (-B + np.sqrt(B * B + 4 * A * gN * a)) / (2 * A); i = np.argmax((g < a * D0 / (1 - D0)) & (r > Re)); Mt = g[i] * r[i] ** 2 / G; far = r > r[i]
            g = np.where(far, G * Mt / r ** 2, g); gc = np.where(far, G * (Mt - m[i]) / r ** 2, g - gN); ps = np.where(far, np.minimum(np.maximum(0, (gc / a - D0) / eps * a), g), g); rho = np.gradient(g * r ** 2, r) / r ** 2 * ~far; ph = np.append(np.cumsum(((g[1:] + g[:-1]) / 2 * np.diff(r))[::-1])[::-1], 0) + G * Mt / r[-1]
            top = max(top, *(np.max(x) / c ** 2 for x in (ph / 2, g * r / 2 * 1.01, gc * r * 1.01, ps * r, rho * r ** 2)))
    return [(top < 1e-5, "S5's 'weak': over 14 round galaxies of 10^7 to 10^12 suns on both footings (never pooled), outside the innermost 10 pc, the largest of depth, pull, push, flux and density in the statement's units is ep = %.1e, against 1e-3 allowed and sqrt(eps/1000) = %.1e" % (top, (eps / 1000) ** .5))]
def part_f(_):
    import sympy as sp
    t, x, y, z = sp.symbols("t x y z", real=True); X = (x, y, z); q = x * x + y * y + z * z - (t - sp.I) ** 2; F = 1 / q; d = sp.diff; u = (d(F, y), -d(F, x), 0); L2 = lambda f: d(f, x, 2) + d(f, y, 2)
    A = sp.zeros(3); A[0, 0] = 2 * d(F, x, y, z); A[1, 1] = -A[0, 0]; A[0, 1] = A[1, 0] = d(F, y, y, z) - d(F, x, x, z); A[0, 2] = A[2, 0] = -L2(d(F, y)); A[1, 2] = A[2, 1] = L2(d(F, x)); num = {t: sp.Rational(3, 7), x: sp.Rational(2, 5), y: -sp.Rational(5, 3), z: sp.Rational(7, 4)}; ev = lambda f: complex(f.subs(num).evalf(30))
    w = max(abs(ev(d(A[i, j], t, 2) - (2 if MUT else 1) * sum(d(A[i, j], c, 2) for c in X))) for i in r3 for j in r3); dv = max(abs(ev(sum(d(A[i, j], X[i]) for i in r3))) for j in r3); sz = abs(ev(A[0, 0]).real)
    ph = sp.Function("ph")(x, y, z); b = (d(ph, y), -d(ph, x), 0); tw = lambda i, j: -d(b[j], X[i]) - d(b[i], X[j]); div = [sp.simplify(sum(d(tw(i, j), X[i]) for i in r3) + sum(d(b[j], c, 2) for c in X)) for j in r3]
    return [(w < 1e-20 and dv < 1e-20 and sz > 1e-3, "S6's packet at one event: wave equation off by %.0e, along its crests %.0e, size %.3f" % (w, dv, sz)), (all(v == 0 for v in div), "F5's swirl: the drift b = curl of a bump has slopes of its shear that add up to -lap b, so matter moving with (lap b)/(32 pi G M) - b drags it")]
if __name__ == "__main__":
    jobs = [(part_c, 0), (part_a, 0), (part_a, 1), (part_a, 2), (part_b, 0), (part_d, 0), (part_e, 0), (part_f, 0)]
    with ProcessPoolExecutor(4) as ex: got = [f.result() for f in [ex.submit(g, i) for g, i in jobs]]
    LG = [("PASS " if c else "FAIL ") + s for g in got[1:] + got[:1] for c, s in g]; bad = sum(x.startswith("FAIL") for x in LG); LG.append("\n%d of %d pass" % (len(LG) - bad, len(LG))); print("\n".join(LG))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lcc14_known%s.out" % ("_MUTATE" * MUT)), "w").write("\n".join(LG) + "\nTermination line: LCC14; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.\n"); sys.exit(bad > 0)
