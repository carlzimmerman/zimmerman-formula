#!/usr/bin/env python3
"""LCC11: known answers for the definitions in LCC11_Statement.lean, copied here line by line (dens, bowk, R3, world, short, soft, Obeys, heft, thrust, Forced).
(a) S1 on a periodic world. (b) S2: the second order of the whole action (all ten parts of the metric from their definition, helper, push), over a box, against soft, at three paces, on a state whose slices bend and whose helper is not zero. (c) S2 for streams, bit by bit.
(d) soft's own first order against Obeys, field by field. (e) counting waves: every frequency at which the equations have a plane wave more than names. (f) S6's waves and F2's ripple put into the equations.
python3 -B lcc11_known.py -> lcc11_known.out, under a minute | MUTATE -> lcc11_known_MUTATE.out, exit 1. Information only."""
import numpy as np, itertools, os, sys
MUT = "MUTATE" in sys.argv; rs = np.random.default_rng(11); LG = []; bad = 0; pi = np.pi; r3 = range(3); r4 = range(4); I3 = np.eye(3)
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
G, a0, D0, eps, Lam = .02, .7, .2, .05, .3; g16 = 16 * pi * G
s0 = .9; n_ = np.array([2, 3, 6]) / 7; b0 = s0 * n_
flux = lambda E: max(D0, E / (1 + E)) + eps * E
def push(D): B = 1 + eps - D; return (-B + np.sqrt(B * B + 4 * eps * D)) / (2 * eps)
slope = lambda p: a0 * push(4 * pi * G * p / a0)
carry = a0 / (4 * pi * G) * flux(s0 / a0); stiff = 4 * pi * G / ((a0 / (a0 + s0)) ** 2 + eps); assert abs(slope(carry) - s0) < 1e-13
xg, wg = np.polynomial.legendre.leggauss(12)
def W(p): d = p - carry; return sum(w / 2 * d * slope(carry + d * (1 + x) / 2) for x, w in zip(xg, wg))
# ---------- waves on a grid of glass coordinates
def grid(n): ax = np.arange(n) * 2 * pi / n; return np.stack(np.meshgrid(*[ax] * 4, indexing="ij"))
COM = [(1, 1, 0, -1), (0, 1, 0, -1), (1, -1, 1, 0), (0, -1, 1, 0)]
def trig(shape=(), K=2, sz=1., com=None):
    """sum of K waves with random amplitudes (com: of these waves, so that products of fields do not average out); returns f(X, d) with d the list of slopes taken"""
    w = [np.array(q) for q in (com or rs.permutation([q for q in itertools.product((-1, 0, 1), repeat=4) if any(q)])[:K])]; K = len(w); A = sz * rs.normal(size=(K,) + shape); ph = rs.uniform(0, 6, (K,) + shape)
    def f(X, d=()):
        o = 0
        for k in range(K):
            m = np.prod([w[k][c] for c in d]) if d else 1.; z = np.tensordot(w[k], X, 1); o = o + m * np.multiply.outer(A[k], np.ones_like(z)) * np.cos(np.multiply.outer(np.ones(shape), z) + np.multiply.outer(ph[k] + len(d) * pi / 2, np.ones_like(z)))
        return o
    f.A, f.ph, f.w = A, ph, w; return f
def sym(f): return lambda X, d=(): (f(X, d) + np.swapaxes(f(X, d), 0, 1)) / 2
mv = lambda M: np.moveaxis(M, (0, 1), (-2, -1)); bk = lambda M: np.moveaxis(M, (-2, -1), (0, 1))
inv = lambda M: bk(np.linalg.inv(mv(M))); det = lambda M: np.linalg.det(mv(M)); e_ = lambda s, *a: np.einsum(s, *a, optimize=True)
def metric(N, V, h, dN, dV, dh):
    """mix and its slopes: g[a,b,...], k[c,a,b,...]"""
    lo = e_("ij...,j...->i...", h, V); sh = N.shape; g = np.zeros((4, 4) + sh); k = np.zeros((4, 4, 4) + sh)
    g[0, 0] = -N ** 2 + e_("i...,i...->...", lo, V); g[0, 1:] = g[1:, 0] = lo; g[1:, 1:] = h
    for c in r4:
        dl = e_("ij...,j...->i...", dh[c], V) + e_("ij...,j...->i...", h, dV[c]); k[c, 0, 0] = -2 * N * dN[c] + e_("i...,i...->...", dl, V) + e_("i...,i...->...", lo, dV[c]); k[c, 0, 1:] = k[c, 1:, 0] = dl; k[c, 1:, 1:] = dh[c]
    return g, k
def chris(g, k): I = inv(g); return I, .5 * (e_("cd...,adb...->cab...", I, k) + e_("cd...,bda...->cab...", I, k) - e_("cd...,dab...->cab...", I, k))
def theta(g, k, I, Gm):
    lap = 1 / np.sqrt(-I[0, 0]); dI = -e_("ad...,cde...,eb...->cab...", I, k, I); tr = e_("ccd...->d...", Gm)
    return e_("a...,a...->...", -(lap ** 3 / 2) * dI[:, 0, 0], I[:, 0]) - lap * e_("aa...->...", dI[:, :, 0]) - lap * e_("b...,b...->...", tr, I[:, 0])
def pairs(q, k): m = e_("il...,lj...->ij...", q, k); return e_("ij...,ji...->...", m, m) - e_("ii...->...", m) ** 2
# ---------- (a)
def one():
    n = 12; X = grid(n); fr = np.fft.fftfreq(n, 1 / n); kk = np.stack(np.meshgrid(*[fr] * 4, indexing="ij")); D = lambda f: np.stack([np.fft.ifftn(1j * kk[c] * np.fft.fftn(f, axes=(-4, -3, -2, -1)), axes=(-4, -3, -2, -1)).real for c in r4])
    N = 1.2 + trig(sz=.05)(X); V = trig((3,), sz=.05)(X); h = np.multiply.outer(I3, np.ones_like(N)) + sym(trig((3, 3), sz=.05))(X); L = trig((3,), sz=.05)(X)
    def scal(g, slopes4=True):
        k = D(g); I, Gm = chris(g, k); dG = D(Gm); R = e_("ccab...->ab...", dG) - e_("bcac...->ab...", dG) + e_("ccd...,dab...->ab...", Gm, Gm) - e_("cbd...,dac...->ab...", Gm, Gm); return e_("ab...,ab...->...", I, R), k, I, Gm
    z = np.zeros_like; g, _ = metric(N, V, h, z(D(N)), z(D(V)), z(D(h))); S, k, I, Gm = scal(g); th = theta(g, k, I, Gm); q = inv(h); rt = np.sqrt(det(h)); s = e_("ii...->...", D(L)[1:]) / rt / N
    dh, dV = D(h), D(V); bow = (dh[0] - e_("l...,lij...->ij...", V, dh[1:]) - e_("lj...,il...->ij...", h, dV[1:]) - e_("il...,jl...->ij...", h, dV[1:])) / (2 * N); K = bow - h * s
    k3 = D(h)[1:]; Gm3 = .5 * (e_("cd...,adb...->cab...", q, k3) + e_("cd...,bda...->cab...", q, k3) - e_("cd...,dab...->cab...", q, k3)); dG = D(Gm3)[1:]
    R3 = e_("ab...,ab...->...", q, e_("ccab...->ab...", dG) - e_("bcac...->ab...", dG) + e_("ccd...,dab...->ab...", Gm3, Gm3) - e_("cbd...,dac...->ab...", Gm3, Gm3))
    tr = e_("ccd...->d...", Gm); vl = np.sqrt(-det(g)); lag = vl * (e_("ab...,cad...,dbc...->...", I, Gm, Gm) - e_("ab...,cab...,c...->...", I, Gm, tr)); hm = np.mean(vl * (4 * th * s - (5 if MUT else 6) * s ** 2)); A = np.mean(lag) + hm; H = np.mean(vl * S) + hm; B = np.mean(N * rt * (R3 + pairs(q, K))); e2 = abs(th - e_("ij...,ij...->...", q, bow)).max()
    ok(abs(A / B - 1) < 1e-6 and abs(H / B - 1) < 1e-6 and e2 < 1e-6, "S1 on a world that repeats in all four directions: first slopes and the helper's two terms %.9f, with Hilbert's R for the first slopes %.9f, N sqrt(h) (R3 + k_ij k^ij - k^2) %.9f; theta is the trace of K_ij to %.0e" % (A, H, B, e2))
# ---------- soft and Obeys on fields told by jets
bar = lambda A, B: e_("ij...,ij...->...", A, B) - e_("ii...->...", A) * e_("ii...->...", B)
def jets(R, X):
    """all that soft and Obeys read of a ripple R = dict of functions"""
    return {(f, d): R[f](X, d) for f in "absulp" for d in [()] + [(c,) for c in r4] + [(c, e) for c in r4 for e in r4]}
T3 = lambda j, f, m=1: np.stack([j[f, (c + 1,)] for c in r3])
def rate(j, *d): return .5 * (j["s", (0,) + d] - (B := np.stack([j["b", (i + 1,) + d] for i in r3])) - np.swapaxes(B, 0, 1))
def spr(j, f, *d): return sum(j[f, (i + 1,) + d][i] for i in r3)
one_ = lambda v: np.multiply.outer(I3, v)
def tied(j, f, k0, *d): return rate(j, *d) - one_(spr(j, "l", *d)) - (f * j["a", d] * k0 if np.ndim(k0) > 2 else f * np.multiply.outer(k0, j["a", d]))
def toll(p): pn = np.tensordot(n_, p, 1); return stiff / 2 * pn ** 2 + s0 / carry / 2 * ((p ** 2).sum(0) - pn ** 2)
def tilt(j): return -sum(j["a", (n + 1,)] * sum(j["s", (i + 1,)][n, i] - j["s", (n + 1,)][i, i] for i in r3) for n in r3)
def warp(j):
    d = np.stack([j["s", (c + 1,)] for c in r3]); t = e_("nii...->n...", d); v = e_("iin...->n...", d)
    return e_("nij...,nij...->...", d, d) / -4 + e_("nij...,inj...->...", d, d) / 2 + ((t ** 2).sum(0) * (.5 if MUT else .25) - (t * v).sum(0) / 2)
def soft(j, o, f, k0):
    T = tied(j, f, k0); gu = np.stack([j["u", (i + 1,)] for i in r3]); return (bar(T, T) + tilt(j) + o ** 2 * warp(j)) / g16 + (j["p", ()] * gu).sum(0) - f * j["a", ()] * np.tensordot(b0, j["p", ()], 1) - toll(j["p", ()])
def heft(v, u): w = 1 - v @ v; return (w * (u ** 2).sum(0) + np.tensordot(v, u, 1) ** 2) / (2 * np.sqrt(w) ** 3)
def thrust(v, u): w = 1 - v @ v; return (w * u + (0 if MUT else 1) * np.multiply.outer(v, np.tensordot(v, u, 1))) / np.sqrt(w) ** 3
def ripple(): return dict(a=trig(com=COM), b=trig((3,), com=COM), s=sym(trig((3, 3), com=COM)), l=trig((3,), com=COM), u=trig(com=COM), p=trig((3,), com=COM))
# ---------- (b)
def two():
    n = 5; X = grid(n); H = dict(N=trig(sz=.2), h=sym(trig((3, 3), sz=.6, com=[(1, 0, 0, 0), (0, 1, 1, 0), (0, 0, 1, -1)])), L=trig((3,), sz=.6, com=[(0, 1, 1, 0), (0, 2, -1, -1)]), Y=trig(sz=.2), P=trig((3,), sz=.2)); R = ripple(); j = jets(R, X); nu, kap, mu = .3, .2, .4; Rt = lambda v: np.multiply.outer(v, np.ones(X.shape[1:]))
    def total(o, f, r):
        l, t = o * f, o * o * f; z = [t, l, l, l]                       # one step in the glass is so much in time and space; the state itself has slopes of order one in both
        def st(k, d=()):                                                 # the state: l times a wave in space, t times one in time; its slopes in true coordinates
            q = H[k]; XX = X; tm = X * np.array([1, 0, 0, 0]).reshape(4, 1, 1, 1, 1); sp = X - tm; s = lambda Y, u: u * q(Y, d) if not d else u * q(Y, d) / z[d[0]]
            return (s(tm, t) if d in ((), (0,)) else 0) + (s(sp, l) if d == () or d[0] > 0 else 0)
        def dens(r):
            rp = lambda k, u, d=(): r * u * j[k, d] / (z[d[0]] if d else 1.)
            N = 1 + st("N") + rp("a", f); V = rp("b", l); h = Rt(I3) + st("h") + rp("s", t); dN = np.stack([st("N", (c,)) + rp("a", f, (c,)) for c in r4]); dV = np.stack([rp("b", l, (c,)) for c in r4]); dh = np.stack([st("h", (c,)) + rp("s", t, (c,)) for c in r4])
            sl = sum((st("L", (i + 1,)) + rp("l", l, (i + 1,)))[i] for i in r3); Y = st("Y") + rp("u", l); dY = np.stack([st("Y", (i + 1,)) + rp("u", l, (i + 1,)) for i in r3]); P = Rt(carry * n_) + st("P") + rp("p", 1.)
            g, k = metric(N, V, h, dN, dV, dh); I, Gm = chris(g, k); vol = np.sqrt(-det(g)); th = theta(g, k, I, Gm); tr = e_("ccd...->d...", Gm); lag = vol * (e_("ab...,cad...,dbc...->...", I, Gm, Gm) - e_("ab...,cab...,c...->...", I, Gm, tr)); s = sl / np.sqrt(det(g[1:, 1:])) * np.sqrt(-I[0, 0])
            y = Y / N; dy = dY / N - Y * dN[1:] / N ** 2; ln = np.sqrt(e_("ij...,i...,j...->...", h, P, P))
            return (lag - 2 * Lam * vol + vol * (4 * th * s - 6 * s * s)) / g16 + vol * ((P * dy).sum(0) - W(ln) + y * nu + kap / N * mu + y * (P * dN[1:]).sum(0) / N)
        k0 = st("h", (0,)) / 2 - one_(sum(st("L", (i + 1,))[i] for i in r3)); return np.mean((dens(r) + dens(-r) - 2 * dens(0)) / (2 * r * r)), k0
    for name, lim, a, c, r, tol in (("light's", (1., 0.), (1., 2e-4), (1., 1e-4), 1e-4, 1e-4), ("2.5 times light's", (.4, 0.), (.4, 2e-4), (.4, 1e-4), 1e-4, 1e-4), ("the old ripple's", (0., 1.), (.01, 1.), (.005, 1.), 5e-5, 2e-4), ("one between", (0., 0.), (.02, .02), (.01, .01), 1e-4, 1e-3)):
        (T1, _), (T2, k0) = total(*a, r), total(*c, r); T = 2 * T2 - T1; S = np.mean(soft(j, *lim, k0)); S0 = np.mean(soft(j, *lim, 0 * k0)); ok(abs(T / S - 1) < tol, "S2, no matter, at %s pace, from lengths l and l/2: second order of the whole action %.5f, soft %.5f, off by %.0e (without the state's own bending soft is %.5f)" % (name, T, S, abs(T / S - 1), S0))
# ---------- (c) one bit of a stream, at one label, all fields polynomials near the event
def three():
    e = []
    for case in range(6):
        v = rs.normal(size=3); v *= rs.uniform(.2, .8) / np.linalg.norm(v); M, m, F, kap = rs.uniform(.2, 1, 4); c = {k: rs.normal(size=s) * .3 for k, s in dict(N=4, Y=4, h=(3, 3, 4), acc=3, a=(5, 5), u=5, b=(3, 5), s=(3, 3, 5), x=(3, 5), dv=(3, 3)).items()}; xi = rs.uniform(-1, 1, 4)
        q = lambda A, E: A[..., 0] + A[..., 1:] @ E + (A[..., 1:] @ E) ** 2
        for o, f, lim in ((1., 1e-6, (1., 0.)), (1e-6, 1., (0., 1.)), (1e-4, 1e-3, (0., 0.))):
            l, t = o * f, o * o * f; a_ = lambda E: q(c["a"][0], E)
            def L(r):
                x = l * xi[1:]; tt = t * xi[0]; disp = v * tt + c["acc"] * tt ** 2 + tt * c["dv"] @ x; vel = v + 2 * c["acc"] * tt + c["dv"] @ x; X = q(c["x"], xi); X0 = c["x"][:, 1] + 2 * (c["x"][:, 1:] @ xi) * c["x"][:, 1]; pl = x + disp + r * t * X; E = np.concatenate([[xi[0]], pl / l]); Z = np.concatenate([[tt], pl])
                N = 1 + c["N"] @ Z + r * f * a_(E); h = I3 + (c["h"] + c["h"].swapaxes(0, 1)) @ Z + r * t * (q(c["s"], E) + q(c["s"], E).T); u = vel + r * X0 + r * l * q(c["b"], E); return M * np.sqrt(N ** 2 - u @ h @ u) + m * (F * (c["Y"] @ Z + r * l * q(c["u"], E)) + kap)
            r = 1e-4; T = -(L(r) + L(-r) - 2 * L(0)) / (2 * r * r); at = np.concatenate([[xi[0]], xi[1:] + lim[0] * xi[0] * v]); X0 = c["x"][:, 1] + 2 * (c["x"][:, 1:] @ xi) * c["x"][:, 1]; S = M * heft(v, X0 - lim[1] * a_(at) * v); e.append(abs(T / S - 1))
    ok(max(e) < 2e-2 and np.median(e) < 1e-3, "S2 for streams of 0.2 to 0.8 c, one bit at a time, six states at three paces: worst off by %.0e, middle %.0e" % (max(e), np.median(e)))
# ---------- (d)
def curved(j): return .5 * np.stack([np.stack([sum(j["s", (n + 1, i + 1)][l, n] + j["s", (n + 1, l + 1)][i, n] - j["s", (n + 1, n + 1)][i, l] - j["s", (i + 1, l + 1)][n, n] for n in r3) for l in r3]) for i in r3])
def bent(j): return sum(j["s", (i + 1, l + 1)][i, l] - j["s", (i + 1, i + 1)][l, l] for i in r3 for l in r3)
def pull(p): pn = np.tensordot(n_, p, 1); return stiff * np.multiply.outer(n_, pn) + s0 / carry * (p - np.multiply.outer(n_, pn))
def firm(T): return T - one_(e_("ii...->...", T))
def lhs(j, o, f, k0, x=None, m=(), v=()):
    """Obeys as left side minus right side; x[j]: slopes D 0 of the places, xt: those of D 0 of them; matter adds drag"""
    T = tied(j, f, k0); lap = sum(j["a", (i + 1, i + 1)] for i in r3); out = {}
    out["l"] = np.stack([e_("ii...->...", tied(j, f, k0, i + 1)) for i in r3]); Bk = e_("ij,ij...->...", k0, T) - np.trace(k0) * e_("ii...->...", T)
    ex = sum(mj * np.tensordot(vj, thrust(vj, x[q][0] - np.multiply.outer(vj, f * j["a", ()])), 1) for q, (mj, vj) in enumerate(zip(m, v))) if x else 0
    out["a"] = bent(j) - f * (2 * Bk + g16 * (np.tensordot(b0, j["p", ()], 1) + ex)); F = [firm(tied(j, f, k0, c)) for c in r4]; out["b"] = sum(F[i + 1][i] for i in r3)
    out["s"] = F[0] - np.stack([np.stack([j["a", (i + 1, l + 1)] - (i == l) * lap for l in r3]) for i in r3]) + o ** 2 * (curved(j) - one_(bent(j) / 2)); out["u"] = spr(j, "p"); out["p"] = np.stack([j["u", (i + 1,)] for i in r3]) - np.multiply.outer(b0, f * j["a", ()]) - pull(j["p", ()])
    if x: out["x"] = [mj * thrust(vj, x[q][1] - np.multiply.outer(vj, f * j["a", (0,)])) for q, (mj, vj) in enumerate(zip(m, v))]
    return out
def four():
    X = grid(5); j = jets(ripple(), X); k0 = rs.normal(size=(3, 3)); k0 = k0 + k0.T; o, f = .7, .6; L = lhs(j, o, f, k0); e = []
    for q in "abslup":                                                   # vary one field: first order of soft, over the box, against the equation of that field
        Z = ripple(); j2 = jets(Z, X); zero = {k: (j2[k] if k[0] == q else 0 * j2[k]) for k in j2}; h = 1e-3; S = lambda t: np.mean(soft({k: j[k] + t * zero[k] for k in j}, o, f, k0)); d = (S(h) - S(-h)) / (2 * h); z = zero[q, ()]
        want = {"a": lambda: np.mean(z * L["a"]) / g16, "b": lambda: np.mean((z * L["b"]).sum(0)) * 2 / g16, "s": lambda: -np.mean((z * L["s"]).sum((0, 1))) / g16, "l": lambda: -np.mean((z * L["l"]).sum(0)) * 4 / g16, "u": lambda: -np.mean(z * L["u"]), "p": lambda: np.mean((z * L["p"]).sum(0))}[q](); e.append(abs(d - want) / abs(want))
    v = np.array([.3, -.5, .2]); u, w = rs.normal(size=(2, 3)); e.append(abs((heft(v, u + 1e-4 * w) - heft(v, u - 1e-4 * w)) / 2e-4 - w @ thrust(v, u)))
    ok(max(e) < 1e-7, "soft does not change to first order exactly where Obeys holds: clock, drift, shape, helper, potential, flux, stream: worst %.0e" % max(e))
# ---------- (e)
def wavejets(A, w):
    """fields A[f] e^{i(w0 t + w.x)}"""
    return {(f, d): np.asarray(A[f], complex) * np.prod([1j * w[c] for c in d]) if d else np.asarray(A[f], complex) for f in A for d in [()] + [(c,) for c in r4] + [(c, e) for c in r4 for e in r4]}
def matrix(om, q, o, f, k0, m, v):
    w = [om, *q]; cols = []; ix = [(i, l) for i in r3 for l in range(i, 3)]; n = 1 + 3 + 6 + 3 + 1 + 3 + 3 * len(m)
    for c in range(n):
        z = np.zeros(n); z[c] = 1; s = np.zeros((3, 3)); 
        for (i, l), x in zip(ix, z[4:10]): s[i, l] = s[l, i] = x
        j = wavejets(dict(a=z[0], b=z[1:4], s=s, l=z[10:13], u=z[13], p=z[14:17]), w); xs = [(1j * om * z[17 + 3 * a:20 + 3 * a], -om * om * z[17 + 3 * a:20 + 3 * a]) for a in range(len(m))]; L = lhs(j, o, f, k0, xs, m, v); cols.append(np.concatenate([np.ravel(L[k]) for k in "abslup"] + [np.ravel(x) for x in L["x"]]))
    return np.array(cols).T
def five():
    e = []; q = np.array([1.1, -.7, .4]); k0 = rs.normal(size=(3, 3)); k0 = k0 + k0.T; m, v = (.8, .5), (np.array([.3, -.5, .2]), np.array([0., .1, .6]))
    for o, f in ((1., 0.), (.4, 0.), (0., 1.), (0., .3), (0., 0.)):
        w0 = o * np.linalg.norm(q); sv = lambda om: np.linalg.svd(matrix(om, q, o, f, k0, m, v), compute_uv=False); free = lambda om: int((sv(om) < 1e-9 * sv(om)[0]).sum()); gen = free(.37 + .21j)
        # roots of a random minor of full size, twice; what both have is a frequency of the equations
        rk = 23 - gen; roots = []
        for _ in range(2):
            U, Vv = rs.normal(size=(rk, matrix(1., q, o, f, k0, m, v).shape[0])), rs.normal(size=(23, rk)); K = 48; z = 1.3 * np.exp(2j * pi * np.arange(K) / K); co = np.fft.fft([np.linalg.det(U @ matrix(x, q, o, f, k0, m, v) @ Vv) for x in z]) / K / 1.3 ** np.arange(K); co = co[:1 + max(i for i in range(K) if abs(co[i]) * 1.3 ** i > 1e-9 * abs(co * 1.3 ** np.arange(K)).max())]; roots.append(np.roots(co[::-1]))
        both = sorted((x for x in roots[0] if min(abs(roots[1] - x)) < 1e-3 and abs(x) > .02), key=abs); at = (free(w0), free(-w0)) if o else ()
        e.append((gen == 5 and (at == (7, 7) if o else True) and all(min(abs(x - w0), abs(x + w0)) < 1e-2 for x in both) and len(both) == (4 if o else 0), o, f, gen, at, [complex(round(x.real, 4), round(x.imag, 4)) for x in both], round(w0, 4)))
    for good, o, f, gen, at, both, w0 in e: ok(good, "plane waves at pace (%g, %g), state's bending, push and two streams at random: names %d; at omega = +-%s two more %s; other frequencies than 0: %s" % (o, f, gen, w0, at, [x for x in both if min(abs(x - w0), abs(x + w0)) > 1e-2]))
# ---------- (f)
def six():
    q = np.array([1., -2., 2.]); w = np.linalg.svd(np.outer(q, q))[2]; u1, u2 = w[1], w[2]; e = []; o = .8; om = o * 3; k0 = I3 * .3
    for pol in (np.outer(u1, u1) - np.outer(u2, u2), np.outer(u1, u2) + np.outer(u2, u1)):
        for sg in (1, -1):
            A = dict(a=0, b=np.zeros(3), s=2 * pol / (1j * sg * om), l=np.zeros(3), u=0, p=np.zeros(3)); L = lhs(wavejets(A, [sg * om, *q]), o, 0., k0); e.append(max(abs(np.ravel(L[k])).max() for k in "abslup"))
    q2 = q @ q; qn = q @ n_; sd = q2 - qn ** 2; x = -s0 / (stiff * sd + s0 / carry * qn ** 2) * (sd * n_ - qn * (q - qn * n_)); gm = -x @ b0; al = 1.; oo = 4 / 3 * q2 ** 2 / (g16 * gm); om = np.sqrt(oo); a = oo / 2 * al; al1 = 1j * om * al
    A = dict(a=a, b=np.zeros(3), s=al * (np.outer(q, q) - q2 / 3 * I3), l=-1j * q * al1 / 3, u=0, p=a * x); d = a * b0 + pull(a * x); A["u"] = (d @ q) / (1j * q2); j = wavejets(A, [om, *q]); r = rate(j); sw = np.trace(r); sp = spr(j, "l"); r0, sp0 = rate(j, 0), spr(j, "l", 0)
    F = [abs(sw), abs(bent(j) - g16 * (b0 @ j["p", ()])), abs(q @ (r - I3 * (sw + sp))).max(), abs(r0 - I3 * (np.trace(r0) + sp0) + a * np.outer(q, q) - I3 * q2 * a).max(), abs(spr(j, "p")), abs(np.array([j["u", (i + 1,)] for i in r3]) - d).max()]; e += F
    ok(max(e) < 1e-12 and gm > 0, "S6: four waves, two shapes each way, obey the equations; F2: with the expansion merely forced the clock's rate rings at omega^2 = %.4f; all to %.0e" % (oo, max(e)))
if __name__ == "__main__":
    np.seterr(all="ignore"); one(); two(); three(); four(); five(); six(); LG.append("\n%d of %d pass" % (sum(x.startswith("PASS") for x in LG), len(LG))); print(LG[-1])
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lcc11_known%s.out" % ("_MUTATE" * MUT)), "w").write("\n".join(LG) + "\nTermination line: LCC11; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.\n"); sys.exit(bad > 0)
