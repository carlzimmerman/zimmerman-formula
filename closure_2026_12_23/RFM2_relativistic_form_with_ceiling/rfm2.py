"""RFM2 checks of the relativistic form with a ceiling (FROZEN_CRITERIA.md 988a59a382).
  python3 -W ignore -B rfm2.py            -> rfm2.out
  python3 -W ignore -B rfm2.py MUTATE     -> rfm2_MUTATE.out, exit 1: the push's potential with the wrong sign in the stream action
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from sympy.calculus.euler import euler_equations
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG, bad = [], []; SGN = -1 if MUT else 1
END = "RFM2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def ok(name, c, s):
    if not c and name not in bad: bad.append(name)
    LG.append("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); print(LG[-1], flush=True)
def note(s): LG.append("      " + s); print(LG[-1], flush=True)
zero = lambda e: sp.simplify(e) == 0


def c1():
    """round, static, weak field. Functions of r: flux P, potential y, gravity phi, cold charge inside M_c (varying it moves the streams' places); ordinary matter M_b given"""
    r, G, a0, D0 = sp.symbols("r G a_0 D0", positive=True); P, y, ph, Mc, Mb = (sp.Function(k)(r) for k in ("P", "y", "phi", "M_c", "M_b")); p = sp.Symbol("p", positive=True); Wp = a0 * p / (a0 - p)   # W' above the threshold, p = 4 pi G |P|
    Wint = sp.integrate(sp.simplify(Wp), (p, D0 * a0, p)) / (4 * sp.pi * G); fl = -SGN * P                                # |P|: the sign of P is the opposite of the coupling's
    for K, name in ((y, "calm"), (sp.Symbol("y_c", positive=True), "free")):
        L = -r ** 2 * ph.diff(r) ** 2 / (2 * G) - ph * (Mb.diff(r) + Mc.diff(r)) + 4 * sp.pi * r ** 2 * (P * y.diff(r) - Wint.subs(p, 4 * sp.pi * G * fl)) - SGN * K * Mc.diff(r); E = dict(zip("Pyfm", [q.lhs for q in euler_equations(L, [P, y, ph, Mc], r)])); g = ph.diff(r)
        ok("C1", zero(E["f"].subs(ph.diff(r), G * (Mb + Mc) / r ** 2).subs(sp.Derivative(ph, (r, 2)), sp.diff(G * (Mb + Mc) / r ** 2, r)).doit()), "%s: vary gravity: g = G (M_b + M_c)/r^2, ordinary matter and cold charge alike" % name)
        if name == "calm":
            sol = -SGN * Mc / (4 * sp.pi * r ** 2); ok("C1", zero(E["y"].subs(P, sol).doit()), "calm: vary y: the flux is the calm charge inside over 4 pi r^2")
            yp = sp.solve(E["P"], y.diff(r))[0].subs(P, sol); q = G * Mc / r ** 2; ok("C1", zero(yp + SGN * Wp.subs(p, q)), "calm: vary P: |dy/dr| = a0 p/(a0 - p), p the pull of the calm charge"); up = sp.simplify(yp.subs({Mc: 1, G: 1, r: 1, a0: 3}))
            ok("C1", up < 0, "calm: the potential y rises inward from zero, so a deep body meets the ceiling")
            stream = E["m"]; ok("C1", zero(stream - (g + SGN * y.diff(r))), "calm: vary a stream's place: at rest dy/dr = -g, push equal to pull, not typed in"); gN, gg = sp.symbols("g_N g", positive=True); rest = sp.together((stream.subs(y.diff(r), yp).subs(ph.diff(r), gg)).subs(Mc, (gg - gN) * r ** 2 / G)); s = sp.solve(sp.numer(rest), gN); ok("C1", len(s) == 1 and zero(s[0] - gg ** 2 / (a0 + gg)), "calm: so g_N = g^2/(a0 + g), g_N the pull of the ordinary matter alone")
            pp = gg - gg ** 2 / (a0 + gg); ok("C1", zero(pp.subs(gg, D0 / (1 - D0) * a0) - D0 * a0), "calm: the push ends where g = a0 D0/(1 - D0) = %.4f a0 for D0 = %.4f" % (.08, .08 / 1.08))
        else: ok("C1", zero(E["y"] + sp.diff(4 * sp.pi * r ** 2 * P, r)) and zero(E["m"] - g), "free (y at the ceiling): it feeds no flux and feels gravity alone, as ordinary cold matter does")


def c2():
    p, a0, D0 = sp.symbols("p a_0 D0", positive=True); Wp = a0 * p / (a0 - p); ok("C2", zero(sp.diff(Wp, p) - a0 ** 2 / (a0 - p) ** 2), "above the threshold W'' = a0^2/(a0 - p)^2 > 0; W and W' are zero below it and W' jumps up there: W is convex and not negative")
    sys.path.insert(0, os.path.join(HERE, "..", "GWP11_ceiling_on_the_push")); keep, sys.argv = sys.argv, ["x"]; import gwp11_check as K; sys.argv = keep; Q = K.Q; z = np.random.default_rng(5); w, n = -1e9, 400
    A = 2888.; d0 = .08 / 1.08; r = np.geomspace(1, 3000, n); dr, rc = np.diff(r), .5 * (r[1:] + r[:-1])
    def star(s): E = s / A; y0 = d0 / (1 - d0); return A * A * np.where(E <= y0, d0 * E, d0 * y0 + (E - np.log1p(E)) - (y0 - math.log1p(y0)))          # the function of the slope that belongs to W, 4 pi G times
    J = lambda y, M: float((rc ** 2 * star(np.abs(np.diff(y) / dr)) * dr).sum()) / Q.G - float((M * np.minimum(y, 3.35e5)).sum())
    for _ in range(300):
        M = 10 ** z.uniform(9, 13) * z.dirichlet(np.ones(n)); f = [np.interp(np.log(r), np.linspace(0, 8.1, 9), 10 ** z.uniform(3, 6.3) * z.uniform(0, 1, 9)) for _ in range(2)]; a, b, c = J(f[0], M), J(f[1], M), J(.5 * (f[0] + f[1]), M); w = max(w, (c - .5 * (a + b)) / (abs(a) + abs(b) + 1e-30))
    ok("C2", w <= 1e-12, "K = min(y, y_c) is concave, so the field functional is convex: at the mean of two potentials never above the mean of the two values, 300 random pairs, worst %+.1e of the sum" % w)
    def body(R, m, sc):
        o = np.argsort(R); R, m, n = R[o].copy(), m[o].copy(), len(R); K.take(); x = K.NEW[1]; HB = math.log(1.05); s = Q.Run("canonical", 1e10, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.1); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1; s.L2 = np.zeros(n) + 1e-9; s.met, s.gone = np.zeros(n), np.zeros(1); K.W7.put(x, QZ=0., HN=HB, ALLPUSH=0.); K.W7.start(x, 1., 1)
        x.slow(K.C.byref(s.p), 0., 1e-10, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e12, .05, s.met, s.gone); N = x.node_count(); A_, S = K.arr(x.node_all, N), K.arr(x.node_calm, N); k = N - 1; r1 = .01 * np.exp(HB * np.arange(k)); gh = .5 * r1 * (math.exp(HB) - 1); gx = r1[:, None] + gh[:, None] * (1 + np.array([-1, 0, 1]) * .7745966692414834); return float(K.cell(gx, gh, np.cumsum(S)[:k], s.p.a0, s.D0, s.p.eps, True).sum()) + 1.5 * sc * sc * float((A_ - S).sum()), float(S.sum() / A_.sum())
    w, fr = -1e9, []
    for _ in range(12):
        sc = 10 ** z.uniform(1.7, 2.6); B = [(10 ** z.normal(z.uniform(.8, 2.8), z.uniform(.2, .7), 1500).clip(-1, 4), np.full(1500, 10 ** z.uniform(10.5, 14) / 1500)) for _ in range(2)]; e = [body(*b, sc) for b in B]; m = body(np.concatenate([B[0][0], B[1][0]]), np.concatenate([.5 * B[0][1], .5 * B[1][1]]), sc); fr += [e[0][1], e[1][1]]; w = max(w, (m[0] - .5 * (e[0][0] + e[1][0])) / (1.5 * sc * sc * (B[0][1].sum() + B[1][1].sum())))
    ok("C2", w <= 1e-9, "energy of field and free charge is convex in the charge: 12 pairs of random bodies in GWP11's program, calm shares %.2f to %.2f, worst %+.1e of y_c times the charge (above zero would fail)" % (min(fr), max(fr), w))
    t = open(os.path.join(HERE, "..", "GWP11_ceiling_on_the_push", "gwp11_check.out")).read(); l = [q for q in t.split("\n") if "(b)" in q]; ok("C2", len(l) == 1 and l[0].startswith("PASS"), "GWP11's known answer (b), least energy by a separate minimiser: " + l[0][:60] + " ...")


def c3():
    N, m, K, t0 = sp.symbols("N m K e", positive=True); b1, b2, p0, p1, p2, h11, h12, h22 = sp.symbols("N1 N2 p0 p1 p2 h11 h12 h22", real=True); h = sp.Matrix([[h11, h12], [h12, h22]]); b = sp.Matrix([b1, b2]); bl = h * b      # two directions on the slice are enough for general h and shift
    g = sp.zeros(3); g[0, 0] = -N ** 2 + (b.T * bl)[0]; g[0, 1] = g[1, 0] = bl[0]; g[0, 2] = g[2, 0] = bl[1]; g[1:, 1:] = h; gi = g.inv().applyfunc(sp.simplify); pv = sp.Matrix([p0, p1, p2]); shell = sp.simplify((pv.T * gi * pv)[0] + m ** 2); p2_ = sp.simplify((sp.Matrix([p1, p2]).T * h.inv() * sp.Matrix([p1, p2]))[0]); E = sp.sqrt(m ** 2 + p2_)
    root = b1 * p1 + b2 * p2 - N * E; ok("C3", zero(shell.subs(p0, root)), "on the mass shell p_0 = N^i p_i - N sqrt(m^2 + p^2)"); n0 = -N                             # n_m = (-N, 0, 0): it has no part along the slice and does not touch p_i
    H = -(root + SGN * m * K * n0); ok("C3", zero(H - (N * E - b1 * p1 - b2 * p2 + SGN * N * m * K)), "energy of a stream: N sqrt(m^2 + p^2) - N^i p_i + N m K(y): the push is a potential, no force on the motion")
    v = sp.Matrix([sp.diff(H, p1) + b1, sp.diff(H, p2) + b2]) / N; v2 = sp.simplify((v.T * h * v)[0]); ok("C3", zero(v2 - p2_ / (m ** 2 + p2_)) and not v2.has(K), "speed against the clock squared = p^2/(m^2 + p^2): below 1 whatever y is, and y is not in it")
    x, r, L, pr = sp.symbols("x r L p", positive=True); ph, y, Y = sp.Function("phi")(r), sp.Function("y")(r), sp.Function("Kf"); Hs = (1 + x ** 2 * ph) * (sp.sqrt(1 + x ** 2 * (pr ** 2 + L ** 2 / r ** 2)) / x ** 2 + Y(y)) - 1 / x ** 2; s = sp.simplify(sp.series(Hs, x, 0, 2).removeO().subs(x, 0) if not sp.series(Hs, x, 0, 2).removeO().has(1 / x) else sp.nan); ok("C3", zero(s - (ph + (pr ** 2 + L ** 2 / r ** 2) / 2 + Y(y))), "slow limit, per mass, x = 1/c: phi + (p^2 + L^2/r^2)/2 + K(y), the next terms (v/c)^2 smaller")
    ok("C3", zero(sp.diff(s, pr) - pr) and zero(-sp.diff(s, r) - (L ** 2 / r ** 3 - ph.diff(r) - sp.diff(Y(y), r))), "dr/dt = p, dp/dt = L^2/r^3 - dphi/dr - dK(y)/dr: the equations GWP11 runs")


def c4():
    """uniform space per unit of comoving space: n streams of mass m at rest, ordinary mass m_b; the slice's volume a^3 is the only place where a enters the charge"""
    t = sp.Symbol("t"); G, lam, Lam, m, n, mb = sp.symbols("G lam Lambda m n m_b", positive=True); a, N, y, nu = (sp.Function(k)(t) for k in ("a", "N", "y", "nu")); H = a.diff(t) / (a * N)
    L = N * a ** 3 * ((3 * H ** 2 - (1 + lam) * 9 * H ** 2 - 2 * Lam) / (16 * sp.pi * G) + y * nu) - n * (N * m + N * m * y) - N * mb; e = lambda f: sp.simplify((sp.diff(L, f) - sp.diff(sp.diff(L, f.diff(t)), t)).doit())
    s = sp.solve(e(y), nu); ok("C4", len(s) == 1 and zero(s[0] - m * n / a ** 3), "vary y: nu = m n/a^3: the cold charge thins with the slice's volume"); ok("C4", zero(e(nu) - N * a ** 3 * y), "vary nu: y = 0, no push in uniform space; W, D0 and y_c do not enter at y = 0, P = 0")
    h2 = sp.Symbol("h2"); s = sp.solve(e(N).subs(y, 0).subs(a.diff(t), sp.sqrt(h2) * a * N), h2); rho = (m * n + mb) / a ** 3; ok("C4", len(s) == 1 and zero(s[0] * (1 + sp.Rational(3, 2) * lam) - (8 * sp.pi * G * rho + Lam) / 3), "vary N: H^2 (1 + 3 lam/2) = (8 pi G rho + Lambda)/3")
    ea = e(a).subs(y, 0); dust = sp.simplify(sp.diff(e(N).subs(y, 0), t)); ok("C4", zero((sp.diff(e(N).subs(y, 0), t) * N - a.diff(t) * ea).doit().subs(y, 0)) or zero((sp.diff(e(N).subs(y, 0), t) * N + a.diff(t) * ea).doit()), "vary a: nothing new, it follows from the others")


def c5():
    t, x, y, z = X = sp.symbols("t x y z"); a, h = sp.Function("a")(t), sp.Function("h")(t, z); e = sp.Symbol("e"); g = sp.diag(-1, a ** 2 * sp.exp(e * h), a ** 2 * sp.exp(-e * h), a ** 2); gi = g.inv(); det = sp.simplify(-g.det())
    Ga = [[[sp.simplify(sum(gi[i, d] * (g[d, j].diff(X[k]) + g[d, k].diff(X[j]) - g[j, k].diff(X[d])) for d in range(4)) / 2) for k in range(4)] for j in range(4)] for i in range(4)]
    Ric = lambda j, k: sum(Ga[i][j][k].diff(X[i]) - Ga[i][j][i].diff(X[k]) + sum(Ga[i][i][d] * Ga[d][j][k] - Ga[i][k][d] * Ga[d][j][i] for d in range(4)) for i in range(4)); Rs = sp.simplify(sum(gi[j, j] * Ric(j, j) for j in range(4))); th = sp.simplify(sum(Ga[i][i][0] for i in range(4)))
    ok("C5", zero(det - a ** 6) and zero(th - 3 * a.diff(t) / a), "volume and theta are untouched by the wave, to every order: neither the lam term nor nu nor the density of charge sees it")
    w = sp.Symbol("w", positive=True); PV = [sp.Function("P%d" % i)(*X) for i in range(3)]; yy, n1 = sp.Function("Y")(*X), sp.Function("n1")(*X); nb, dn = sp.Symbol("nb", positive=True), sp.Function("dn")(*X)     # ripples of flux, potential, nu and charge; W any function that starts with w |P|^2/2
    push = a ** 3 * (sum(e * PV[i] * e * yy.diff(X[i + 1]) for i in range(3)) - w / 2 * sum(g[i + 1, i + 1] * e ** 2 * PV[i] ** 2 for i in range(3)) + e * yy * (nb + e * n1)) - (nb * a ** 3 + e * dn) * e * yy
    q = sp.expand(sp.series(sp.expand(push), e, 0, 4).removeO()); ok("C5", zero(q.coeff(e, 1)) and not q.coeff(e, 2).has(h) and q.coeff(e, 3).has(h), "the push meets the wave at third order in the ripples only")
    eq = sp.simplify(euler_equations(sp.series(a ** 3 * Rs, e, 0, 3).removeO().coeff(e, 2), [h], [t, z])[0].lhs / a ** 3); wave = h.diff(t, 2) + 3 * a.diff(t) / a * h.diff(t) - h.diff(z, 2) / a ** 2; ok("C5", zero(eq + wave) or zero(eq - wave), "its equation: h'' + 3 H h' - (d^2 h/dz^2)/a^2 = 0, speed of light")


def c6():
    """scalar ripples on flat space: lapse 1 + A, shift d_i B, slices e^(2Z); push: y, flux d_i F, nu, its multiplier d_i S. Quadratic action per Fourier mode; nb: cold charge of the background, w: W''. Empty space is nb = 0"""
    lam, k, om, nb, w, kap = sp.symbols("lam k omega nb w kap", real=True); Q = sp.zeros(7); I = sp.I; zz, bb, zb, az = 3 * om ** 2 - 9 * (1 + lam) * om ** 2 + 2 * k ** 2, k ** 4 * (1 - (1 + lam)), I * om * k ** 2 * (1 - 3 * (1 + lam)), 2 * k ** 2          # order A B Z y F nu S; kap = 1/(16 pi G)
    Q[2, 2], Q[1, 1], Q[1, 2], Q[2, 1], Q[0, 2], Q[2, 0] = kap * zz, kap * bb, kap * zb, -kap * zb, kap * az, kap * az; hf = sp.Rational(1, 2)
    Q[3, 4] = Q[4, 3] = hf * k ** 2; Q[4, 4] = -hf * w * k ** 2; Q[3, 5] = Q[5, 3] = hf; Q[5, 6] = Q[6, 5] = hf * k ** 2; Q[2, 3] = Q[3, 2] = hf * 3 * nb                                                     # F: d_i F d_i y -> k^2 F y; y nu; S likewise; sqrt(h) in nb y gives 3 nb Z y, the lapse drops out because nu = density
    d = sp.factor(Q.det()); d0 = sp.factor(d.subs(nb, 0)); ok("C6", not d0.has(om) and d0 != 0, "empty flat space: determinant of all scalar ripples of metric, clock, y, P, nu: %s: no frequency, so no scalar wave, and none is left undetermined for lam not 0" % d0); ok("C6", not d.has(om) and d != 0, "the same with a uniform cold charge in the background: %s" % d)
    t, x, e = sp.symbols("t x e"); fA, fB, fZ = (sp.Function(q)(t, x) for q in "ABZ"); n, hh = 1 + e * fA, sp.exp(2 * e * fZ); Nx = e * fB.diff(x); gam = hh.diff(x) / (2 * hh); Kxx = (hh.diff(t) - 2 * (Nx.diff(x) - gam * Nx)) / (2 * n); Kyy = (hh.diff(t) - 2 * gam * Nx) / (2 * n); K1, Ky = Kxx / hh, Kyy / hh; R3 = -(4 * (e * fZ).diff(x, 2) + 2 * (e * fZ).diff(x) ** 2) / hh; V = hh ** sp.Rational(3, 2)
    L2 = sp.series(V * n * (K1 ** 2 + 2 * Ky ** 2 - (1 + lam) * (K1 + 2 * Ky) ** 2 + R3), e, 0, 3).removeO().coeff(e, 2); Zt, Bxx = fZ.diff(t), fB.diff(x, 2); want = 3 * Zt ** 2 - 2 * Zt * Bxx + Bxx ** 2 - (1 + lam) * (3 * Zt - Bxx) ** 2 - 4 * fA * fZ.diff(x, 2) - 4 * fZ * fZ.diff(x, 2) - 2 * fZ.diff(x) ** 2; ok("C6", zero(sp.expand(sp.simplify(L2 - want))), "the metric's quadratic action used there, against a direct expansion")
    fy, fF, fn, fS = (sp.Function(q)(t, x) for q in ("y", "F", "nu", "S")); push = V * n * (e * fF.diff(x) * e * fy.diff(x) - w / 2 * hh * (e * fF.diff(x)) ** 2 + e * fy * (nb + e * fn) + e * fS.diff(x) * e * fn.diff(x)) - n * nb * e * fy; q2 = sp.series(push, e, 0, 3).removeO().coeff(e, 2); wantp = fF.diff(x) * fy.diff(x) - w / 2 * fF.diff(x) ** 2 + fy * fn + fS.diff(x) * fn.diff(x) + 3 * nb * fZ * fy; ok("C6", zero(sp.expand(q2 - wantp)) and not q2.has(sp.Derivative(fy, t)) and not q2.has(sp.Derivative(fF, t)), "the push's quadratic action used there, against a direct expansion; it holds no time derivative")


G0, CL, MSUN, KPC, H0 = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19, 67.4e3 / 3.0856776e22
FOOT, VST = {"canonical": 9.3603e-11, "alt": 1.1312e-10}, {"canonical": 668.5e3, "alt": 807.9e3}; LAM = 1e-3
def c7():
    y0, big = .08, 0.; D0 = y0 / (1 + y0); tr = lambda u, r: np.concatenate([[0], np.cumsum(.5 * (u[1:] + u[:-1]) * np.diff(r))])
    def sizes(f, nm, r, g, p, rho, vf, free=None):
        """push, field and free charge against the cold charge's weight; slip; unevenness of theta. p: pull of the calm charge, g: whole pull, rho: all cold charge"""
        nonlocal big; a0 = FOOT[f]; yc = .75 * VST[f] ** 2; pp = np.minimum(p / a0, .999); E = np.where(pp > D0, pp / (1 - pp), 0.); y = tr(a0 * E, r)[-1] - tr(a0 * E, r); y = np.minimum(y, yc); W = np.where(pp > D0, a0 ** 2 / (4 * math.pi * G0) * ((-pp - np.log1p(-pp)) - (-D0 - math.log1p(-D0))), 0.); k = rho > 1e-3 * np.max(rho * r * r) / (r * r)
        weight = float(np.max(((W + y * rho) / (rho * CL ** 2))[k])); s = 2 * p * a0 * E / CL ** 2; sl = float(np.max(np.abs(r * (tr(s / r, r)[-1] - tr(s / r, r))) / g)); th = 8 * math.pi * G0 / (LAM * CL ** 2) * tr(rho * .1 * vf * y / CL ** 2, r)[-1] / (3 * H0); note("%s, %s: push, field and free charge against the cold charge's weight %.1e; light against motion %.1e of the pull; theta uneven by %.1e at lam %g with a mean flow a tenth of its speed, as in RFM1 (no vote: %.1e if all of it fell at %.0f km/s at once)" % (f, nm, weight, sl, th, LAM, 10 * th, vf / 1e3)); big = max(big, weight, sl, th)
    for f, a0 in FOOT.items():
        for M in (1e11, 3e11):
            ah = 8 * (M / 1e11) ** .3 / (1 + math.sqrt(2)) * KPC; GM = G0 * M * MSUN; gb = lambda r: GM / (r + ah) ** 2; r = np.geomspace(.5 * KPC, 2000 * KPC, 40001); law = lambda b: .5 * b * (1 + np.sqrt(1 + 4 * a0 / b)); g = law(gb(r)); k = g >= y0 * a0; r, g = r[k], g[k]; p = g - gb(r); sizes(f, "settled halo round %.0e Msun" % M, r, g, p, np.maximum(np.gradient(p * r * r, r) / (4 * math.pi * G0 * r * r), 1e-40), (GM * a0) ** .25)
        V = 6e5; yc = .75 * VST[f] ** 2; r = np.geomspace(1 * KPC, 3000 * KPC, 40001)               # an ordinary group that turns at 600 km/s: free inside r_b, calm outside
        def ytop(rb): p = np.maximum(V * V * (r - rb) / r ** 2, 0) / a0; E = np.where(p > D0, p / (1 - np.minimum(p, .999)), 0.); return tr(a0 * E, r)[-1]
        lo, hi = r[0], r[-1]
        for _ in range(60): m = math.sqrt(lo * hi); lo, hi = (m, hi) if ytop(m) > yc else (lo, m)
        note("%s: that group is free inside %.0f kpc" % (f, lo / KPC)); sizes(f, "group turning at 600 km/s, middle at the ceiling", r, V * V / r, np.maximum(V * V * (r - lo) / r ** 2, 0.), V * V / (4 * math.pi * G0 * r * r), V)
    ok("C7", big < 1e-4, "largest of them %.1e (1e-4 allowed); y_c is %.1e / %.1e of c^2; no term of the push holds theta (read off the page's action)" % (big, .75 * (VST["canonical"] / CL) ** 2, .75 * (VST["alt"] / CL) ** 2))


def c8():
    h, Om, ns = .674, .315, .965; Gam = Om * h; k = np.geomspace(1e-5, 1e3, 20001); q = k / Gam; T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = k ** ns * T ** 2; x = 8 * k; w = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; I = lambda u: float(np.sum(.5 * (u[1:] + u[:-1]) * np.diff(k))); P *= .81 ** 2 / I(P * w ** 2 * k ** 2 / (2 * math.pi ** 2)); g0 = 1.5 * Om * H0 ** 2 * math.sqrt(I(P) / (2 * math.pi ** 2)) * 3.0856776e22 / h
    def grow(lam, a1=1.):
        """delta'' + 2 H delta' = 4 pi G rho delta with H^2 (1 + 3 lam/2) = usual; from recombination, growing start; Runge-Kutta in ln a"""
        f = 1 + 1.5 * lam; e2 = lambda a: (Om / a ** 3 + 1 - Om) / f; dl = lambda a: -1.5 * Om / a ** 3 / f / e2(a); n = 20000; L0, L1 = math.log(1 / 1091.), math.log(a1); hh = (L1 - L0) / n; p0 = (-.5 + math.sqrt(.25 + 6 * f)) / 2; y = np.array([1., p0]); out = [(L0, 1.)]; F = lambda l, y: np.array([y[1], -(2 + dl(math.exp(l))) * y[1] + 1.5 * Om / math.exp(3 * l) / e2(math.exp(l)) * y[0]])
        for i in range(n): l = L0 + i * hh; k1 = F(l, y); k2 = F(l + hh / 2, y + hh / 2 * k1); k3 = F(l + hh / 2, y + hh / 2 * k2); k4 = F(l + hh, y + hh * k3); y = y + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append((l + hh, y[0]))
        return np.array(out)
    G_ = grow(0.); a = np.exp(G_[:, 0]); D = G_[:, 1] / G_[-1, 1]; E = np.sqrt(Om / a ** 3 + 1 - Om); d0 = .08 / 1.08
    for f, A in FOOT.items(): ra = g0 * D / a ** 2 / (d0 * E * A); i = int(np.argmax(ra)); ok("C8", ra[i] < 1, "%s: rms pull of the linear universe over the threshold D0 a0: largest since recombination %.2f, at redshift %.1f; at redshift 1000 %.1e: nothing is pushed" % (f, ra[i], 1 / a[i] - 1, np.interp(1 / 1001., a, ra)))
    e = [grow(l)[-1, 1] / G_[-1, 1] - 1 for l in (.001, .01, .1)]; ok("C8", abs(e[0]) < .01, "growth from recombination to today against ordinary cold matter: %+.2f per cent at lam 0.001 (1 allowed); %+.0f at 0.01, %+.0f at 0.1" % tuple(100 * v for v in e))


if __name__ == "__main__":
    if MUT: c1(); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/rfm2_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    [c() for c in (c1, c2, c3, c4, c5, c6, c7, c8)]; LG.append("ALL PASS: the program's part of THE FORM HOLDS TOGETHER" if not bad else "FAILS: " + ", ".join(bad)); print(LG[-1]); open(HERE + "/rfm2.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
