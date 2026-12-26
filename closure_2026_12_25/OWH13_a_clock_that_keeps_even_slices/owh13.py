#!/usr/bin/env python3
"""OWH13: OWH12's action with the clock's own part changed, k_ij = K_ij - h_ij D_m Lam^m/N in the place of K_ij, no lam (FROZEN_CRITERIA.md 30c3347f40).
  python3 -B owh13.py count rest | count freq | count 35 | count 513 | count two | patches | wall | box | size   -> owh13_<which>.out
count: C2, C4, known answers, sabotages, exact fractions; patches: C1 on gate G8's and the two-kind patches; wall: C1 in the wall; box: C3; size: C5.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B by hand; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "OWH12_one_action_for_many_halos"))
LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))


def algebra():
    """the action's pieces, by computer algebra; only for the sets that need it"""
    global T, O, E, Q, sp, mp, KIND, f, ep, tr, psi
    import owh12_patch as T; from owh12_action import E, Q, sp, mp, KIND; O = T.O; f, ep = E.f, E.ep
    for n in ("v", "q"): E.NAMES.append(n); f[n] = sp.Function(n)(E.t, E.z)
    tr = (sp.diff(f["a"], E.t) + sp.diff(f["d"], E.t)) / 2 - sp.diff(f["Bz"], E.z); psi = sp.diff(f["v"], E.z)


def clock(w):
    """what is added to OWH12's second-order action (its lam is set to 0 for all but 'lam')"""
    if w == "lam": return 0
    if w == "even": return (4 * psi * tr - 6 * psi ** 2) / (16 * sp.pi * E.G)                                   # k_ij k^ij - k^2 with k_ij = K_ij - psi h_ij
    if w == "half": return (-2 * psi * tr + 3 * psi ** 2) / (16 * sp.pi * E.G)                                  # sabotage: the helper in k_ij k^ij alone
    if w == "forced": return f["q"] * sp.diff(tr, E.z) / (16 * sp.pi * E.G)                                     # point 2 of section 3: a multiplier times D theta


def stream(i, V):
    """dust i flowing through the clock's frame with velocity V, in the place of the same dust at rest"""
    H = sp.Matrix([[f["a"], f["b"], 0], [f["b"], f["d"], 0], [0, 0, 0]]); xi = [f["%s%d" % (c, i)] for c in "XYZ"]; B = [f[n] for n in ("Bx", "By", "Bz")]; at = lambda g: ep * g + ep ** 2 * sp.diff(g, E.z) * xi[2]
    u = [V[a] + ep * (sp.diff(xi[a], E.t) + V[2] * sp.diff(xi[a], E.z)) + at(B[a]) - ep ** 2 * sum(H[a, b] * B[b] for b in range(3)) for a in range(3)]; n = 1 + at(f["al"]); s2 = 1 - sum(v * v for v in V); s = sp.sqrt(s2)
    X = E.cut(n ** 2 - sum(((1 if a == b else 0) + at(H[a, b])) * u[a] * u[b] for a in range(3) for b in range(3))) - s2; r = E.cut(s * (1 + X / s2 / 2 - X ** 2 / s2 ** 2 / 8)); return sp.expand(-E.rho[i] * r).coeff(ep, 2)


def names(dusts, kinds, w, free=False): return [n for n in E.NAMES if n in ("a", "b", "d", "al", "Bx", "By", "Bz") or (n == "u" and free) or (n[0] in "XYZ" and int(n[1]) < dusts) or (n[0] in "ux" and len(n) == 2 and not free and int(n[1]) < kinds) or (n == "v" and w in ("even", "half")) or (n == "q" and w == "forced")]


def matrix(w, dusts, kinds, V=None, free=False, push=True):
    L = O.STA1 if free else O.bare()
    if V: L = sp.expand(L.subs({E.rho[i]: 0 for i in V})) + sum(stream(i, v) for i, v in V.items())
    return E.matrix(sp.expand(L + (sum(O.kind(i) for i in range(kinds)) if push and not free else 0) + clock(w)), names(dusts, kinds if push else 0, w, free))


def count(part):
    say("OWH13, counts in exact fractions. Motions beyond two gravity waves and three per dust. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); D4 = ((0, 0, 1), (Q(3, 13), 0, Q(4, 13) * 3), (Q(6, 7), Q(2, 7), Q(3, 7)), (1, 0, 0)); D4 = (D4[0], (Q(5, 13), 0, Q(12, 13)), D4[2], D4[3])
    rnd = {E.G: 1, sp.pi: E.PI, E.ca: 0, E.k: Q(7, 3), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: Q(5, 29), E.s0: Q(2, 7), E.p0: Q(3, 11), E.K: Q(5, 13), E.F0: Q(1, 17), E.nu: Q(2, 19)}
    for i, q in enumerate(KIND): rnd.update({q["p"]: Q(3, 11 + i), q["s"]: Q(2, 7 + 2 * i), q["J"]: Q(13, 5 + i), q["W"]: Q(1, 9 + i), q["nu"]: rnd[E.rho[i]]})
    def val(w, e, j=0): v = {**rnd, E.lam: Q(1, 1000) if w == "lam" else 0, E.sn: e[0], E.cs: e[2]}; o = D4[(D4.index(e) + 2) % 4]; v.update({KIND[0][n]: x for n, x in zip(("e1", "e2", "e3"), e)}); v.update({KIND[1][n]: x for n, x in zip(("e1", "e2", "e3"), o)}); return v
    def cnt(M, w, dusts, dirs=D4, more={}): return [E.count(M, {**val(w, e), **{E.rho[i]: 0 for i in range(dusts, 3)}, **more})[0] - 2 - 3 * dusts for e in dirs]     # D3: a dust that is not in the count has no mass
    show = lambda c: ", ".join("0" if x == 0 else str(x) for x in c); Z = [0] * 4
    sq = lambda v: sp.sqrt(1 - v * v); v1, v2 = Q(3, 5), Q(5, 13); dirs = ((Q(2, 3), Q(1, 3), Q(2, 3)), (Q(6, 7), Q(2, 7), Q(3, 7)))
    if part == "freq": return freq()
    if part in ("35", "513", "two"): return streams(part, cnt, show, Z, dirs)
    say("\nmatter at rest"); R = {}
    for w in ("lam", "even", "forced", "half"):
        off = cnt(matrix(w, 2, 0, push=False), w, 2); one = cnt(matrix(w, 2, 1), w, 2); two = cnt(matrix(w, 3, 2), w, 3) if w in ("lam", "even") else None; R[w] = (off, one, two); say("  clock '%s': push off %s; one kind %s%s" % (w, show(off), show(one), "; two kinds " + show(two) if two else ""))
    ok("C4, count with the push off", R["even"][0] == Z, "ordinary gravity's"); ok("C1, count at rest", R["even"][1] == Z and R["even"][2] == Z, "no extra motion, one kind and two")
    r2 = rnd[E.rho[0]] * v1 / sq(v1) * sq(v2) / v2; u = dirs[0]; B = {0: tuple(v1 * x for x in u), 1: tuple(-v2 * x for x in u)}; b = cnt(matrix("lam", 2, 1, V=B), "lam", 2, more={E.rho[1]: r2}); ok("KNOWN ANSWER, balanced streams, OWH12's clock", b == Z, "momentum balanced: %s" % show(b))
    fr = cnt(matrix("even", 2, 0, free=True), "even", 2, dirs=D4[:2] + D4[3:]); ok("SABOTAGE, free flux with the new clock", fr[0] == 0 and fr[1:] == [1, 1], "along, between, across the flux: %s; the whole extra motion is still there" % show(fr))
    M = matrix("half", 2, 1, V={0: tuple(Q(3, 5) * x for x in dirs[0])}); h = cnt(M, "half", 2); ok("SABOTAGE, half the helper", h != Z or R["half"][0] != Z, "at rest %s, streaming %s" % (show(R["half"][0]), show(h)))
    a, N, r0, G, L, lam, t = sp.Function("a")(E.t), sp.Symbol("N", positive=True), sp.Symbol("rho0", positive=True), sp.Symbol("G", positive=True), sp.Symbol("Lambda"), sp.Symbol("lam"), E.t; ad = sp.diff(a, t); th = 3 * ad / a / N; S = N * a ** 3 * ((th ** 2 / 3 - th ** 2 - lam * th ** 2 - 2 * L) / (16 * sp.pi * G)) - N * r0; e = sp.solve(sp.diff(S, N).subs(ad, sp.Symbol("h") * a * N), sp.Symbol("h") ** 2) if False else sp.simplify(sp.diff(S, N).subs(N, 1)); H2 = sp.Symbol("H2"); s = sp.solve(sp.expand(e.subs(ad, sp.sqrt(H2) * a)), H2)[0]
    ok("C4, even universe", sp.simplify(s.subs(lam, 0) - (8 * sp.pi * G * r0 / a ** 3 + L) / 3) == 0 and sp.simplify(s * (1 + 3 * lam / 2) - (8 * sp.pi * G * r0 / a ** 3 + L) / 3) == 0, "H^2 = (8 pi G rho + Lambda)/3; with lam it was that over 1 + 3 lam/2. Lam^m = 0 there")


def streams(part, cnt, show, Z, dirs):
    say("\ncalm charge streams through the clock's frame, ordinary matter at rest: momentum not balanced"); H = [Q(1, 2)] * 4; words = (("lam", H, "OWH12's clock", "half a motion, as the second way said"), ("forced", H, "theta merely forced to be even", "half a motion too"), ("even", Z, "the new clock", "none"))
    if part == "two": V2 = {0: tuple(Q(3, 5) * x for x in dirs[0]), 1: tuple(-Q(5, 13) * x for x in dirs[1])}; F = {w: cnt(matrix(w, 3, 2, V=V2), w, 3) for w in ("lam", "even")}; nm = "two kinds, both stream"
    else: v, u = (Q(3, 5), dirs[0]) if part == "35" else (Q(5, 13), dirs[1]); F = {w: cnt(matrix(w, 2, 1, V={0: tuple(v * x for x in u)}), w, 2) for w in ("lam", "forced", "even")}; nm = "one kind, speed %s" % v
    for w, want, a, b in words:
        if w in F: ok("C2, %s, %s" % (a, nm), F[w] == want, "%s   (wanted %s)" % (show(F[w]), b))


def freq():
    """push off, matter at rest. x = omega^2: two gravity waves at k^2, matter at -4 pi G rho, the rest still, as G rho/k^2 goes to nothing (D5: the patch is flat by hand, so ordinary gravity itself is off by that much)"""
    say("\npush off, matter at rest: how far the frequencies are from two gravity waves at k^2, one falling motion at -4 pi G rho and still motions; G rho/k^2 made 1e4, 1e6, 1e8 times smaller"); D = {}
    for w, lam, nm in (("lam", 0, "ordinary gravity itself"), ("lam", Q(1, 1000), "OWH12's clock, lam 0.001"), ("even", 0, "the new clock"), ("half", 0, "sabotage, half the helper")):
        M = matrix(w, 2, 0, push=False); d = []
        for e in (4, 6, 8):
            c = Q(1, 10 ** e); k = Q(7, 3); r1, r2 = Q(2, 19) * c, Q(3, 23) * c; p = sp.Poly(E.polynomial(M, {E.G: 1, sp.pi: E.PI, E.ca: 0, E.lam: lam, E.k: k, E.rho[0]: r1, E.rho[1]: r2, E.rho[2]: 0, E.sn: 0, E.cs: 1}).as_expr(), E.w); a = lambda n: sp.Rational(p.coeff_monomial(E.w ** n)); g = 4 * E.PI * (r1 + r2); n = p.degree()
            if n != 16: d.append(None); continue
            z = [abs(a(14) / a(16) / (2 * k ** 2) + 1), abs(a(12) / a(16) / k ** 4 - 1), abs(a(10) / a(12) / g - 1)] + [abs(a(10 - 2 * m) / a(10)) / g ** m for m in range(1, 6)] + [abs(a(m) / a(16)) for m in range(1, 16, 2)]; d.append(float(max(z)))
        D[w, lam] = d; say("  %-28s %s" % (nm, ", ".join("another count" if x is None else "%.1e" % x for x in d)))
    g = lambda d: all(x is not None for x in d) and d[2] < 1e-6 and d[1] < d[0] / 20 and d[2] < d[1] / 20
    ok("C4, frequencies", g(D["even", 0]), "ordinary gravity's, in the limit where these have a meaning; the same limit for ordinary gravity itself: %s" % ("yes" if g(D["lam", 0]) else "NO")); say("  no vote: half the helper gives ordinary gravity's frequencies too: %s" % ("yes" if g(D["half", 0]) else "no"))


def patches(which):
    say("OWH13, OWH12's patches with the new clock, %s. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled" % which); H = (3e6, 1e6, 0); T.MM["own"] = matrix("even", 2, 1); T.MM["lam"] = matrix("lam", 2, 1); import random
    if which == "patches":
        T.MM["two"] = matrix("even", 3, 2); J = [T.job("own", ft, float(O.flux(x)), an, wl, H, 0, " pull %g" % x) for ft in T.FT for x in T.PULLS for an in (0, 45, 80) for wl in (10, 1)]; g = random.Random(12)
        for ft in T.FT:                                                                                 # OWH12's own two-kind patches, same draws
            for i in range(24):
                D = [float(O.flux(10 ** g.uniform(-1.09, 1))), g.uniform(.55, .95) * O.D0 if i % 2 else float(O.flux(10 ** g.uniform(-1.09, 1)))]; e = []
                for _ in range(2): x = [mp.mpf(g.gauss(0, 1)) for _ in range(3)]; n = mp.sqrt(sum(y * y for y in x)); e.append(tuple(y / n for y in x))
                rho = (10 ** g.uniform(5, 7), 3e3 if i % 2 else 10 ** g.uniform(5, 7), 10 ** g.uniform(5, 6.5)); wl = 10 ** g.uniform(0, 1.5); J.append(("two", "%s two kinds, D %.4f and %.4f, wave %.1f" % (ft, *D, wl), O.patch(ft, D, rho, 0, e, wl), 2, 3))
    else: J = [T.job("own", ft, q * O.D0, an, wl, (3e3, 1e4, 0), 0, " at %.2f of the threshold" % q) for ft in T.FT for q in (.55, .65, .75, .85, .95) for an in (0, 45, 80) for wl in (10, 1)]
    k = T.run([T.job("lam", "canonical", float(O.flux(.3)), 45, 10, H)])[0]; ok("KNOWN ANSWER, OWH12's first patch with OWH12's clock", abs(k["mat"][0] / -.4733459 - 1) < 1e-6 and abs(k["mat"][1] / .5895051 - 1) < 1e-6 and k["extra"] == 0, "matter %.7f, %.7f" % tuple(k["mat"])); R = T.run(J)
    for r in R: say("  %-70s extra %d, gravity waves %d; matter %s, slow limit %s" % (r["tag"], r["extra"], r["gw"], ", ".join("%.6g" % x for x in r["mat"]), ", ".join("%.6g" % x for x in r["slow"])))
    for ft in T.FT: q = [r for r in R if r["tag"].startswith(ft)]; ok("C1, %s, %s" % (which, ft), all(r["extra"] == 0 and r["gw"] == 2 and not r["ex"] and T.off(r) < 1e-3 for r in q), "%d patches: %d with an extra motion; matter as in the slow limit to %.1e" % (len(q), sum(r["extra"] != 0 or bool(r["ex"]) for r in q), max(T.off(r) for r in q)))


def push(D, inv, BG, D0): import numpy as np; t = 2 * D / D0 - 1; return np.where(D > D0, inv(D), np.where(t > 0, -BG * 12 * t * (1 - t) / D0, 0))


def box():
    """C3, in round numbers: 4 pi G = a0 = 1, box of side 2 pi, lumps of calm charge in two dimensions, one speed for each lump"""
    import numpy as np, owh12_slow as S; say("OWH13, lumps that move in a flat box. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled (a0 = 1)")
    for n, seed in ((12, 1), (12, 2), (16, 3)):
        g = 4 * n; x = np.arange(g) * 2 * np.pi / g; X, Y = np.meshgrid(x, x, indexing="ij"); r = np.random.default_rng(seed); rho = np.full((g, g), .02); J = np.zeros((2, g, g)); w = lambda d: (d + np.pi) % (2 * np.pi) - np.pi
        for _ in range(6): c, s, v = r.uniform(0, 2 * np.pi, 2), r.uniform(.5, .9), r.normal(size=2) * .2; b = r.uniform(.2, .8) * np.exp(-(w(X - c[0]) ** 2 + w(Y - c[1]) ** 2) / 2 / s ** 2); rho += b; J += v[:, None, None] * b
        q = np.fft.fftfreq(g, 1 / g); KX, KY = np.meshgrid(q, q, indexing="ij"); K2 = KX ** 2 + KY ** 2; K2[0, 0] = 1; F, I = np.fft.fft2, lambda a: np.real(np.fft.ifft2(a)); inv2 = lambda a: np.where((KX == 0) & (KY == 0), 0, -a / K2); grad = lambda a: np.stack([I(1j * KX * a), I(1j * KY * a)])
        P = grad(inv2(-F(rho))); D = np.sqrt((P ** 2).sum(0)) + 1e-300; V = P * (push(D, S.inv, S.BG, S.D0) / D); W = S.energy(D)
        m = [(a, b) for a in range(-(n // 2), n // 2 + 1) for b in range(-(n // 2), n // 2 + 1) if (a, b) > (0, 0)]; Ba = [np.ones((g, g)) / g] + [np.sqrt(2) / g * h(a * X + b * Y) for a, b in m for h in (np.cos, np.sin)]; Ba = np.array(Ba); dB = np.array([grad(F(b)) for b in Ba]); GY = np.array([grad(inv2(1j * KX * F(b * V[0]) + 1j * KY * F(b * V[1]))) for b in Ba]); z = len(Ba)
        A = np.einsum("iab,ab,cab,jcab->ij", Ba, np.ones((g, g)), J, GY, optimize=True); B = A - A.T                                      # B(M, N) = Int J.(M grad Y_N - N grad Y_M)
        pr = W - 3 * W + (V * P).sum(0) * 0; L = np.einsum("icab,jcab->ij", dB, dB, optimize=True) + np.einsum("iab,ab,jab->ij", Ba, rho + W - 3 * W + push(D, S.inv, S.BG, S.D0) * D, Ba, optimize=True) + np.einsum("iab,cab,jcab->ij", Ba, P, GY, optimize=True); Lp = L[1:]                          # 'even' does not ask for the mean
        def all_(b): return np.block([[b, -Lp.T], [Lp, np.zeros((z - 1, z - 1))]])
        s1, s0, sb = (np.linalg.svd(a, compute_uv=False) for a in (all_(B), all_(0 * B), B)); say("  %d x %d waves, seed %d: own pull %.3f to %.2f a0, largest of B %.3g; B alone: smallest singular values %.2g, %.2g of the largest" % (n, n, seed, D.min(), D.max(), np.abs(B).max(), sb[-1] / sb[0], sb[-2] / sb[0])); u = np.linalg.svd(Lp)[2][-1]
        N = (u[:, None, None] * Ba).sum(0); N /= N.mean(); say("    all conditions: smallest %.2e (the clock's pace, one direction), next %.4g; with B = 0: %.2e, %.4g. The rate N it leaves: %.3f to %.3f" % (s1[-1], s1[-2], s0[-1], s0[-2], N.min(), N.max()))
        big = [np.linalg.svd(all_(B * k), compute_uv=False) for k in (10, 100, 1000)]; say("    B made 10, 100, 1000 times larger: next %s, still one zero (%s)" % (", ".join("%.3g" % b[-2] for b in big), ", ".join("%.0e" % (b[-1] / b[0]) for b in big)))
        ok("C3, %d waves, seed %d" % (n, seed), np.abs(B).max() > 1e-6 and s1[-1] < 1e-9 * s1[0] and s1[-2] > 1e-3 * s0[-2] and N.min() > 0, "one zero, the clock's own pace; the rest is fixed once, %.2f of its size without B; N is positive" % (s1[-2] / s0[-2]))


def size():
    """C5: a round halo moves with V. D^2 psi = -4 pi G S, S = -V.(grad W_B + rho grad Y), psi = D_m Lam^m. While it crosses its own size the metric gets 2 psi R/V"""
    import numpy as np; sys.path.insert(0, os.path.join(HERE, "..", "OWH12_one_action_for_many_halos")); import owh12_round as R; H = R.H; say("OWH13, the size of the helper. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    for ft in R.FT:
        z = []
        for M in (1e10, 1e11, 3e11, 5e14 / 5.41):
            h = H.Halo(M, ft); r = np.geomspace(1e-3 * h.re, 30 * h.rt, 300001); f = h.at(r); D = np.where(r < h.rt, 4 * np.pi * f["P"] / h.a, h.q / h.a / r ** 2); E_ = np.where(r < h.rt, f["s"] / h.a, 0); dg = np.geomspace(h.D0, D.max() * 1.001, 100001); eg = np.array(R.inv(dg)); U = np.concatenate([[0], np.cumsum((eg[1:] + eg[:-1]) / 2 * np.diff(dg))]); t = np.clip(2 * D / h.D0 - 1, 0, 1)
            W = h.a ** 2 / (4 * np.pi) * (np.where(D > h.D0, np.interp(D, dg, U), 0) - R.BG * t * t * (3 - 2 * t)); dW = np.gradient(W, r); s = -(dW - f["rho"] * h.a * (E_ + R.wall(D, h.D0, R.BG)[0]))          # Y falls outward where the push points out
            c = lambda q: np.concatenate([[0], np.cumsum((q[1:] + q[:-1]) / 2 * np.diff(r))]); i1 = c(s * r ** 3); i2 = c(s); psi = 4 * np.pi * (i1 / r ** 2 + r * (i2[-1] - i2)) / 3; dep = h.a * (h.D0 * h.rt ** 2 / h.rt + c(np.where(r < h.rt, f["s"] / h.a, 0))[-1]); z.append((h.q / H.GM, 2 * np.abs(psi).max() * h.re / dep, np.abs(psi).max()))
        for q in z: say("  %s calm charge %.1e Msun: 2 psi R/V over the depth of its pull %.2e, whatever V is; psi at 3000 km/s is %.1e of the Hubble rate" % (ft, q[0], q[1], q[2] * .01 / (70 / 2.998e5 / 1e3)))
        ok("C5, " + ft, max(q[1] for q in z) < 1e-4, "largest %.1e (allowed 1e-4)" % max(q[1] for q in z))


if __name__ == "__main__":
    w = sys.argv[1]; (algebra() if w in ("count", "patches", "wall") else None); {"count": lambda: count(sys.argv[2]), "box": box, "size": size}.get(w, lambda: patches(w))()
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: OWH13; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "owh13_%s.out" % "_".join(sys.argv[1:])), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
