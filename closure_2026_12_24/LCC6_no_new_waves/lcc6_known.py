"""LCC6: do the frozen equations for ANY small ripple give what is known, by routes other than the one the proof takes? Computer algebra; no data.
  python3 -B lcc6_known.py          -> lcc6_known.out, exit 0
  python3 -B lcc6_known.py MUTATE   -> lcc6_known_MUTATE.out, exit 1: two wrong numbers, 1/2 for 1/4 in the clock's equation and 1 for 1/2 before the swirl of the shift
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], 0
def ok(c, s):
    global bad; c = bool(c); bad += not c; LG.append(("PASS  " if c else "FAIL  ") + s); print(LG[-1], flush=True)
R = sp.Rational; t, x, y, z, e = sp.symbols("t x y z e", real=True); Y = (x, y, z); X4 = [t, x, y, z]; pi = sp.pi; Q4, Q2 = (R(1, 2), 1) if MUT else (R(1, 4), R(1, 2))
lap = lambda f: sum(sp.diff(f, q, 2) for q in Y); div = lambda V: sum(sp.diff(V[i], Y[i]) for i in range(3)); dl = lambda i, j: int(i == j)
def frozen(a, lam, G, M, A, w, C, gm, v):
    """the frozen equations, left less right: clock, shift (3), space (3x3), bits (k x 3). M: list of rest masses, v: their displacements. y = kap = 0"""
    d0 = lambda f: sp.diff(f, t); H = d0(a) / a; k = len(M); mm = sum(M); dg = [sum(sp.diff(gm[l, i], Y[l]) for l in range(3)) for i in range(3)]; ddg = div(dg)
    turn = (2 + 3 * lam) * (d0(C) - H * A) - lam * div(w) / a ** 2; u = [[w[i] + a ** 2 * d0(v[j][i]) for i in range(3)] for j in range(k)]
    W = [d0(w[i]) + H * w[i] for i in range(3)]; bulk = d0(turn) + 3 * H * turn + 8 * pi * G * mm / a ** 3 * A; ring = lambda i, j: d0(d0(gm[i, j])) + 3 * H * d0(gm[i, j]) - lap(gm[i, j]) / a ** 2
    clock = (1 + 3 * lam / 2) * H * (3 * (d0(C) - H * A) - div(w) / a ** 2) - lap(C) / a ** 2 + Q4 * ddg / a ** 2 + 4 * pi * G * sum(M[j] * (div(v[j]) + 3 * C) for j in range(k)) / a ** 3
    shift = [sp.diff(turn, Y[i]) + Q2 * (lap(w[i]) - sp.diff(div(w), Y[i])) / a ** 2 - d0(dg[i]) / 2 - 8 * pi * G * sum(M[j] * u[j][i] for j in range(k)) / a ** 3 for i in range(3)]
    space = [[sp.diff(A + C, Y[i], Y[j]) + (sp.diff(W[j], Y[i]) + sp.diff(W[i], Y[j])) / 2 - a ** 2 * ring(i, j) / 2 - (sp.diff(dg[j], Y[i]) + sp.diff(dg[i], Y[j])) / 2 + dl(i, j) * (a ** 2 * bulk - lap(A + C) - div(W) + ddg / 2) for j in range(3)] for i in range(3)]
    return clock, shift, space, [[d0(u[j][i]) + sp.diff(A, Y[i]) for i in range(3)] for j in range(k)]
at = {t: R(7, 5), x: R(1, 3), y: R(-2, 7), z: R(3, 8)}
def part1():
    # 1. curvature. A free ripple in all ten parts of the metric and two streams, no symmetry; a universe of matter with lam and Lambda; exact Einstein tensor cut at first order; lam's part from the clock's own expansion
    lam0, G0, Lam0 = R(3, 10), R(1, 5), R(2, 5); Ms = [R(7, 10), R(2, 5)]; F1 = 1 + 3 * lam0 / 2; al = sp.Function("al")(t); f = lambda a1, a2, a3, a4, a5: sp.sin(a1 * t + a2 * x + a3 * y + a4 * z + a5) * (1 + a3 * x * t / 5 - a1 * y * z / 7)
    A = f(R(1, 2), R(1, 3), R(-1, 4), R(2, 5), R(1, 7)); w = [f(R(1, 3), R(i + 1, 4), R(2 - i, 5), R(1, 2), R(i, 3)) for i in range(3)]; h = sp.zeros(3)
    for n, (i, j) in enumerate(((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))): h[i, j] = h[j, i] = f(R(n + 1, 6), R(3 - n, 7), R(1, 3), R(n, 5), R(n, 2))
    v = [[f(R(1, 4 + j), R(i, 3), R(1, 2 + i), R(j + 1, 4), R(i + j, 2)) for i in range(3)] for j in range(2)]
    C = (h[0, 0] + h[1, 1] + h[2, 2]) / 6; gm = h - 2 * C * sp.eye(3)                                                                   # g_ij = a^2 (delta_ij + h_ij)
    cut = lambda q: (lambda s: s.coeff(e, 0) + e * s.coeff(e, 1))(sp.expand(q)); one = lambda q: sp.expand(q).coeff(e, 1)
    sy = {}                                                                                                                               # every value and slope at the point a number: a, a', a'' by the equations of the expansion
    rho = sum(Ms); a0 = R(6, 5); H0 = sp.sqrt((8 * pi * G0 * rho / a0 ** 3 + Lam0) / 3 / F1); Hd = -4 * pi * G0 * rho / a0 ** 3 / F1; a1, a2 = a0 * H0, a0 * (Hd + H0 ** 2)
    a_loc = a0 + a1 * (t - at[t]) + a2 * (t - at[t]) ** 2 / 2; num = lambda q: float(sp.N(q.subs(at), 30))
    def einstein(a, A, w, h):
        g = sp.zeros(4); g[0, 0] = -1 - 2 * e * A
        for i in range(3):
            g[0, i + 1] = g[i + 1, 0] = e * w[i]
            for j in range(3): g[i + 1, j + 1] = a ** 2 * (dl(i, j) + e * h[i, j])
        g0i = sp.diag(-1, a ** -2, a ** -2, a ** -2); h4 = sp.Matrix(4, 4, lambda i, j: g[i, j].coeff(e, 1) if g[i, j].has(e) else 0); h4 = sp.Matrix(4, 4, lambda i, j: sp.diff(g[i, j], e)); gi = g0i - e * g0i * h4 * g0i; rg = range(4)
        P0 = [[[None] * 4 for _ in rg] for _ in rg]
        for c in rg:
            for i in rg:
                for j in rg:
                    q = [(g[d, i].diff(X4[j]) + g[d, j].diff(X4[i]) - g[i, j].diff(X4[d])) / 2 for d in rg]; q0 = [s.subs(e, 0) for s in q]; q1 = [s.diff(e) for s in q]
                    P0[c][i][j] = (sum(g0i[c, d] * q0[d] for d in rg), sum(g0i[c, d] * q1[d] for d in rg) + sum(gi[c, d].diff(e) * q0[d] for d in rg))
        def ric(i, j):
            o0 = sum(P0[c][i][j][0].diff(X4[c]) - P0[c][i][c][0].diff(X4[j]) + sum(P0[c][c][d][0] * P0[d][i][j][0] - P0[c][j][d][0] * P0[d][i][c][0] for d in rg) for c in rg)
            o1 = sum(P0[c][i][j][1].diff(X4[c]) - P0[c][i][c][1].diff(X4[j]) + sum(P0[c][c][d][0] * P0[d][i][j][1] + P0[c][c][d][1] * P0[d][i][j][0] - P0[c][j][d][0] * P0[d][i][c][1] - P0[c][j][d][1] * P0[d][i][c][0] for d in rg) for c in rg)
            return num(o0), num(o1)
        r = [[ric(i, j) for j in rg] for i in rg]; r0 = np.array([[q[0] for q in s] for s in r]); r1 = np.array([[q[1] for q in s] for s in r]); G0i = np.array([[num(g0i[i, j]) for j in rg] for i in rg]); H4 = np.array([[num(h4[i, j]) for j in rg] for i in rg]); G1i = -G0i @ H4 @ G0i
        m0, m1 = G0i @ r0, G0i @ r1 + G1i @ r0; return m0 - np.eye(4) * np.trace(m0) / 2, m1 - np.eye(4) * np.trace(m1) / 2                 # G^m_n, order 0 and 1
    E0, E1 = einstein(a_loc, A, w, h); aN, HN, lamN, GN, piN = float(a0), float(H0), float(lam0), float(G0), np.pi
    H = sp.diff(a_loc, t) / a_loc; K1s = 3 * (sp.diff(C, t) - H * A) - div(w) / a_loc ** 2; K1, K1t = num(K1s), num(sp.diff(K1s, t)); K0, K0t = 3 * HN, 3 * float(Hd)       # the clock's theta = K, first order
    # E_N: 2 (G^0_0 + Lam) - lam K^2 + 16 pi G rho = 0;  space: G^i_j + Lam d - (lam/2)(2 K'/N + K^2) d = 0 (K' along the clock; all at first order)
    cl, sh, spc, bt = frozen(a_loc, lam0, G0, Ms, A, w, C, gm, v); rho1 = -sum(float(Ms[j]) * num(div(v[j]) + 3 * C) for j in range(2)) / aN ** 3
    ok(abs(E0[0, 0] + float(Lam0) - lamN * K0 ** 2 / 2 + 8 * piN * GN * float(rho) / aN ** 3) < 1e-10 and abs(E0[1, 1] + float(Lam0) - lamN / 2 * (2 * K0t + K0 ** 2)) < 1e-10, "curvature, uniform part: the equations of the expansion, lam's part from the clock's own expansion")
    nN = lambda q: num(sp.sympify(q)); l = nN(cl); r = -(E1[0, 0] - lamN * K0 * K1 + 8 * piN * GN * rho1) / 2; ok(abs(l - r) < 1e-9 and abs(l) > 1e-3, "curvature: the clock's equation for a free ripple in all ten parts of the metric (%.6f)" % l)
    u1 = np.array([[num(w[i] + a_loc ** 2 * sp.diff(v[j][i], t)) for i in range(3)] for j in range(2)]); flow = np.array([float(m) for m in Ms]) @ u1 / aN ** 3          # rho u_i
    Ki = [num(sp.diff(K1s, Y[i])) for i in range(3)]; rr = [E1[0, i + 1] + lamN * Ki[i] - 8 * piN * GN * flow[i] for i in range(3)]; ll = [nN(q) for q in sh]
    ok(max(abs(ll[i] - rr[i]) for i in range(3)) < 1e-9 and max(map(abs, ll)) > 1e-3, "curvature: the three equations of the shift, swirls among them (%.6f, %.6f, %.6f)" % tuple(ll))
    A1 = num(A); tr = (2 * (K1t - K0t * A1) + 2 * K0 * K1); ss = max(abs(nN(spc[i][j]) + aN ** 2 * (E1[i + 1, j + 1] - lamN / 2 * tr * dl(i, j))) for i in range(3) for j in range(3))
    ok(ss < 1e-9, "curvature: the six equations of space (largest difference %.0e)" % ss)
    # geodesics: a bit at x + e v in the metric: d/dt (g_0i + a^2 v_i') = d_i g_00/2
    L = lambda V, P: -sp.sqrt(1 + 2 * e * A.subs(dict(zip(Y, P)), simultaneous=True) - 2 * e ** 2 * 0 - 2 * e * sum(w[i].subs(dict(zip(Y, P)), simultaneous=True) * V[i] for i in range(3)) - a_loc ** 2 * sum((dl(i, j)) * V[i] * V[j] for i in range(3) for j in range(3)))
    V = sp.symbols("V1:4"); P = sp.symbols("P1:4"); Lg = L(V, P); path = [Y[i] + e * v[0][i] for i in range(3)]; vel = [e * sp.diff(v[0][i], t) for i in range(3)]; put = lambda q: q.subs(dict(zip(V, vel)), simultaneous=True).subs(dict(zip(P, path)), simultaneous=True)
    geo = [sp.diff(put(sp.diff(Lg, V[i])), t) - put(sp.diff(Lg, P[i])) for i in range(3)]; ok(max(abs(num(sp.diff(geo[i], e).subs(e, 0)) - nN(bt[0][i])) for i in range(3)) < 1e-9, "a bit's own path: the equation of the bits")
def part2():
    # 2. a change of names (coordinates) is no ripple: the frozen equations hold for every xi(t,x), and for every ze(t,x) if lam = 0
    a = sp.Function("a", positive=True)(t); lam, G, Mj = sp.symbols("lam G M", positive=True); a2t = lambda lam: sp.solve((1 + 3 * lam / 2) * sp.diff(sp.diff(a, t) / a, t) + 4 * pi * G * Mj / a ** 3, sp.diff(a, t, 2))[0]
    def names(lam, ze, xi):
        H = sp.diff(a, t) / a; hh = sp.Matrix(3, 3, lambda i, j: sp.diff(xi[j], Y[i]) + sp.diff(xi[i], Y[j]) + 2 * H * ze * dl(i, j)); C = (hh[0, 0] + hh[1, 1] + hh[2, 2]) / 6
        q = frozen(a, lam, G, [Mj], sp.diff(ze, t), [a ** 2 * sp.diff(xi[i], t) - sp.diff(ze, Y[i]) for i in range(3)], C, hh - 2 * C * sp.eye(3), [[-s for s in xi]]); s2 = a2t(lam); s3 = sp.diff(s2, t).subs(sp.diff(a, t, 2), s2)
        red = lambda q: sp.simplify(sp.expand(sp.sympify(q).doit()).subs(sp.diff(a, t, 3), s3).subs(sp.diff(a, t, 2), s2)); return [red(s) for s in [q[0]] + q[1] + [q[2][i][j] for i, j in ((0, 0), (0, 1), (1, 1), (1, 2), (2, 2))] + q[3][0]]
    xi = [sp.Function("xi%d" % i)(t, x, y, z) for i in range(3)]; ze = sp.Function("ze")(t, x, y, z)
    ok(all(q == 0 for q in names(lam, 0, xi)), "a change of the places' names obeys all equations, any shape, any lam, matter riding along"); ok(all(q == 0 for q in names(sp.Integer(0), ze, [0, 0, 0])), "with lam = 0 a change of the clock's reading, different from place to place, obeys them too")
    b = names(lam, ze, [0, 0, 0]); ok(b[1] != 0 and sp.simplify(b[1].subs(lam, 0)) == 0, "with lam it does not: the shift's equation holds lam d_i lap ze: the clock is a real thing"); ok(all(q == 0 for q in names(lam, sp.Function("s")(t), [0, 0, 0])), "the same change everywhere is allowed for any lam")
def part3():
    G = sp.Symbol("G", positive=True)
    # 3. still empty space, a wave exp(i(q x - om t)) with free amplitudes in all ten parts: how many answers are there?
    om, q = sp.symbols("om q", positive=True); amp = sp.symbols("h0:10"); ph = sp.exp(sp.I * (q * x - om * t)); hx = sp.Matrix([[amp[4], amp[5], amp[6]], [amp[5], amp[7], amp[8]], [amp[6], amp[8], amp[9]]]) * ph; Cx = (hx[0, 0] + hx[1, 1] + hx[2, 2]) / 6
    def mat(lam):
        c = frozen(sp.Integer(1), lam, G, [], amp[0] * ph, [amp[i + 1] * ph for i in range(3)], Cx, hx - 2 * Cx * sp.eye(3), []); eq = [c[0]] + c[1] + [c[2][i][j] for i in range(3) for j in range(i, 3)]
        return sp.Matrix([[sp.expand(sp.simplify(s / ph)).coeff(m) for m in amp] for s in eq])
    for lv, nm, free in ((R(3, 10), "lam = 0.3", 3), (sp.Integer(0), "lam = 0", 4)):
        m = mat(lv).subs(q, 2); gen, on = 10 - m.subs(om, R(5, 7)).rank(), 10 - m.subs(om, 2).rank()
        N = m.subs(om, sp.Symbol("W")); W = sp.Symbol("W"); piv = 10 - free; sub = N.rref()[1]; dets = sp.gcd_list([sp.factor(N.extract(list(r_), list(sub)).det()) for r_ in __import__("itertools").combinations(range(10), len(sub))]); ro = sp.roots(sp.Poly(sp.expand(sp.numer(sp.together(dets))), W))
        ok(gen == free and on == free + 2 and set(ro) <= {0, 2, -2} and ro.get(2, 0) == 2, "still empty space, %s: %d answers at any frequency (changes of names), 2 more at frequency = |q| (gravity waves), at no other but 0 (roots %s)" % (nm, gen, dict(ro)))
def part5():
    # 5. what the proof will use: the density and speed of each stream, read free of names, obey closed first-order equations
    H_, a_, K_, q2, m_, sg, lm, g_ = sp.symbols("H a K q2 m sigma lam g", positive=True); k = 2; Mv = sp.symbols("M0:2", positive=True); de = sp.symbols("d0:2"); Uu = sp.symbols("U0:2"); K_ = 1 + 3 * lm / 2; tot = sum(Mv); Us = sum(Mv[j] * Uu[j] for j in range(2)); Ns = sum(Mv[j] * de[j] for j in range(2))
    X_ = (8 * pi * g_ * Us / a_ ** 3 - lm * q2 * sg / a_ ** 2) / (2 * K_); psi = (4 * pi * g_ * Ns / a_ ** 3 - K_ * H_ * (3 * X_ + q2 * sg / a_ ** 2)) * a_ ** 2 / q2; D_ = [de[j] - 3 * H_ * Uu[j] for j in range(2)]; Y_ = [Uu[j] - sg for j in range(2)]
    ok(sp.simplify(psi + H_ * sg - 4 * pi * g_ * sum(Mv[j] * D_[j] for j in range(2)) / (q2 * a_)) == 0, "psi + H sigma = 4 pi G (sum M D)/(q^2 a): Poisson's law, lam gone"); Hdot = -4 * pi * g_ * tot / a_ ** 3 / K_
    dD = [q2 * Y_[j] / a_ ** 2 - 3 * X_ - 3 * Hdot * Uu[j] for j in range(2)]; want = [q2 * Y_[j] / a_ ** 2 + 12 * pi * g_ / (K_ * a_ ** 3) * sum(Mv[l_] * (Y_[j] - Y_[l_]) for l_ in range(2)) + 3 * lm / (2 * K_) * q2 * sg / a_ ** 2 for j in range(2)]
    ok(all(sp.simplify(dD[j] - want[j]) == 0 for j in range(2)), "the density D_j is driven by the speeds Y and by lam sigma alone")
# 4. counting the starting numbers: matter with k streams in a universe of matter (a = t^(2/3)), one wave number, names of the places fixed; power series in time about t = 1
def count(k, lamv, n=8):
    F1 = 1 + 3 * lamv / 2; s = sp.Symbol("s"); aa = (1 + s) ** R(2, 3); Gv = 1 / (6 * pi) * F1; ms = [R(j + 1, sum(range(1, k + 1))) for j in range(k)]; qv = R(3, 2)      # a(1) = 1, H = 2/3, sum M = 1
    if k == 0: aa = sp.Integer(1)
    names_ = ["A", "B", "w2", "w3", "C", "g22", "g23"] + ["%s%d" % (p, j) for j in range(k) for p in ("v1", "v2", "v3")]; U = {nm: sum(sp.Symbol("%s_%d" % (nm, i)) * s ** i for i in range(n)) for nm in names_}; var = [sp.Symbol("%s_%d" % (nm, i)) for nm in names_ for i in range(n)]
    c_, s_ = sp.cos(qv * x), sp.sin(qv * x); T_ = lambda f: f.subs(s, t - 1); g3 = sp.Matrix([[0, 0, 0], [0, U["g22"], U["g23"]], [0, U["g23"], -U["g22"]]]) * c_                     # E = 0 and F = 0: names of the places fixed
    ft = frozen(T_(aa), lamv, Gv, ms, T_(U["A"]) * c_, [T_(U["B"]) * s_, T_(U["w2"]) * c_, T_(U["w3"]) * c_], T_(U["C"]) * c_, T_(g3), [[T_(U["v1%d" % j]) * s_, T_(U["v2%d" % j]) * c_, T_(U["v3%d" % j]) * c_] for j in range(k)])
    eqs = [(ft[0], 0), (ft[1][0], 1), (ft[1][1], 0), (ft[1][2], 0)] + [(ft[2][i][j], 1 if (i == 0) != (j == 0) else 0) for i in range(3) for j in range(i, 3)] + [(ft[3][j][i], 1 if i == 0 else 0) for j in range(k) for i in range(3)]; rows = []
    for q_, par in eqs:
        q_ = sp.sympify(q_); 
        if q_ == 0: continue
        qq = sp.expand(sp.expand(q_).subs(t, 1 + s)); amp_ = sp.expand(qq.subs(x, 0) if par == 0 else qq.subs(x, pi / 2 / qv)); ser = sp.Poly(sp.series(sp.expand(sp.powsimp(amp_ * aa ** 3)), s, 0, n - 2).removeO(), s) if k else sp.Poly(amp_, s)
        for (p,), co in ser.terms():
            if p < n - 2: rows.append([float(co.coeff(v_)) for v_ in var])
    Mx = np.array(rows); _, sv, vt = np.linalg.svd(Mx); rk = int(np.sum(sv > 1e-9 * sv[0])); null = vt[rk:]; low = lambda c: int(np.sum(np.linalg.svd(null[:, [i for i, v_ in enumerate(var) if int(v_.name.split("_")[1]) < c]], compute_uv=False) > 1e-7)); return low(3), low(4)
def counts(k, zero):
    lamv = sp.Integer(0) if zero else R(3, 10); c3, c4 = count(k, lamv)
    if zero: ok(c4 - c3 == 1 and c3 == 6 * k + 4 + 4, "%d streams, lam = 0: the same, and beside it the free reading of the clock, one number at each order in time (orders 0 to 3: %d; 0 to 4: %d)" % (k, c3, c4))
    else: ok(c3 == c4 == 6 * k + 4, "%d streams, lam = 0.3: %d starting numbers = 4 for the gravity waves + 6 for each stream (its place and speed); no field has one of its own" % (k, c3))
def job(q):
    global LG, bad; LG, bad = [], 0
    {1: part1, 2: part2, 3: part3, 5: part5}[q[0]]() if q[0] != 4 else counts(*q[1:]); return LG, bad
if __name__ == "__main__":
    import multiprocessing as mp
    jobs = [(1,), (2,), (3,), (4, 0, False), (4, 1, False), (4, 2, False), (4, 1, True), (4, 2, True), (5,)]
    with mp.get_context("fork").Pool(4) as p: res = p.map(job, jobs, chunksize=1)
    LG = [s for r in res for s in r[0]]; bad = sum(r[1] for r in res)
    n = sum(s.startswith("PASS") for s in LG); LG.append("%d of %d pass" % (n, len(LG))); print(LG[-1]); open(os.path.join(HERE, "lcc6_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
