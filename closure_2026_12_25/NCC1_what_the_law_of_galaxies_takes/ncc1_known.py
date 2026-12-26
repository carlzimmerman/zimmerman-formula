#!/usr/bin/env python3
"""NCC1: the definitions of NCC1_Statement.lean, copied line by line, held against answers got by other routes, before any proof in Lean.
Usage: python3 -I ncc1_known.py [1 | 2] [MUTATE]   (1: only the checks in symbols, 2: only those in numbers; MUTATE: the field's stress without the pressure across it; the checks that must notice it, fail)
Proves nothing. No data are read. Half a minute."""
import sys
import numpy as np, sympy as sp
from math import pi
MUT = "MUTATE" in sys.argv
P1, P2 = "2" not in sys.argv, "1" not in sys.argv
ok_all = []
def say(name, ok, more=""): ok_all.append(bool(ok)); print(f"{'pass' if ok else 'FAIL'}  {name}{'  ' + more if more else ''}", flush=True)

# ---------- 1. the definitions, in symbols ----------
def D(a, f, x): return sp.diff(f, x[a])
def ricci(g, x):
    gi = g.inv()
    Gam = [[[sp.Rational(1, 2) * sum(gi[c, d] * (D(a, g[b, d], x) + D(b, g[a, d], x) - D(d, g[a, b], x)) for d in range(4)) for b in range(4)] for a in range(4)] for c in range(4)]
    Ric = sp.Matrix(4, 4, lambda a, b: sum(D(c, Gam[c][a][b], x) - D(b, Gam[c][a][c], x) for c in range(4)) + sum(Gam[c][c][d] * Gam[d][a][b] - Gam[c][b][d] * Gam[d][a][c] for c in range(4) for d in range(4)))
    return Gam, Ric
def einstein(g, x):
    Gam, R = ricci(g, x); gi = g.inv(); S = sum(gi[a, b] * R[a, b] for a in range(4) for b in range(4))
    return Gam, sp.Matrix(4, 4, lambda a, b: R[a, b] - S / 2 * g[a, b])
def low(g, U): return [sum(g[a, b] * U[b] for b in range(4)) for a in range(4)]
def field(G, Qs, Ls, g, k, e, s):   # Qs = Q s, Ls = lagr G Q s
    return sp.Matrix(4, 4, lambda a, b: (s * (Qs / (4 * sp.pi * G)) - Ls) * (k[a] * k[b] - e[a] * e[b]) + (0 if MUT else 1) * Ls * (g[a, b] + k[a] * k[b] - e[a] * e[b]))
def rnd(N, A, r, th): return sp.diag(-N ** 2, A ** 2, r ** 2, (r * sp.sin(th)) ** 2)
def whirl(N, v, psi, r, th): w = sp.sqrt(1 - v ** 2); return [1 / (N * w), 0, v * sp.cos(psi) / (r * w), v * sp.sin(psi) / (r * sp.sin(th) * w)]

if P1:
    t, r, th, ph, G, psi = sp.symbols('t r theta phi G psi', positive=True); X = [t, r, th, ph]
    zero = lambda M: all(sp.simplify(e) == 0 for e in M)
    N, A = sp.Function('N')(r), sp.Function('A')(r)
    Gam, E = einstein(rnd(N, A, r, th), X)
    nu = sp.diff(N, r) / N
    Ett = sp.diff(r * (1 - 1 / A ** 2), r) / r ** 2; Err = 2 * nu / (r * A ** 2) - (1 - 1 / A ** 2) / r ** 2
    Ehh = (sp.diff(N, r, 2) / N - nu * sp.diff(A, r) / A + nu / r - sp.diff(A, r) / (r * A)) / A ** 2
    say("K1  Einstein's tensor of the round metric from the definition = the textbook's four parts, all others zero",
        zero([E[0, 0] - Ett * N ** 2, E[1, 1] - Err * A ** 2, E[2, 2] - Ehh * r ** 2, E[3, 3] - Ehh * (r * sp.sin(th)) ** 2] + [E[a, b] for a in range(4) for b in range(4) if a != b]))
    def E_of(n, a): return [sp.simplify(e.subs(A, a).subs(N, n).doit()) for e in (Ett, Err, Ehh)]
    M, q, H, V = sp.symbols('M q H V', positive=True)
    say("K2  Schwarzschild is empty, de Sitter has G_ab = -3 H^2 g_ab", E_of(sp.sqrt(1 - 2 * M / r), 1 / sp.sqrt(1 - 2 * M / r)) == [0, 0, 0] and E_of(sp.sqrt(1 - H ** 2 * r ** 2), 1 / sp.sqrt(1 - H ** 2 * r ** 2)) == [3 * H ** 2, -3 * H ** 2, -3 * H ** 2])

    g0 = rnd(sp.Symbol('n', positive=True), sp.Symbol('l', positive=True), r, th); n, l = sp.Symbol('n', positive=True), sp.Symbol('l', positive=True); v, rs, rc, u, s = sp.symbols('v rho_s rho_c u s', positive=True)
    U = low(g0, whirl(n, v, psi, r, th))
    star = sp.Matrix(4, 4, lambda a, b: rs * (1 / (2 * sp.pi) * sp.integrate(sp.expand(U[a] * U[b]), (psi, 0, 2 * sp.pi))))
    g2 = 1 / (1 - v ** 2)
    say("K3  stars: energy g^2 rho, no pressure along the radius, g^2 rho v^2/2 across it; U.U = -1; nothing off the diagonal",
        zero(star - sp.diag(rs * g2 * n ** 2, 0, rs * g2 * v ** 2 / 2 * r ** 2, rs * g2 * v ** 2 / 2 * (r * sp.sin(th)) ** 2)) and sp.simplify(sum(a * b for a, b in zip(U, whirl(n, v, psi, r, th))) + 1) == 0)

    # the field, for Q s = s, is Maxwell's: T_ab = (F_ac F_b^c - g_ab F^2/4)/(4 pi G)
    k0, e0 = [-n, 0, 0, 0], [0, l, 0, 0]
    F = sp.zeros(4); F[1, 0] = s * n * l; F[0, 1] = -s * n * l; gi = g0.inv()
    F2 = sum(gi[a, c] * gi[b, d] * F[a, b] * F[c, d] for a in range(4) for b in range(4) for c in range(4) for d in range(4))
    max_ = sp.Matrix(4, 4, lambda a, b: (sum(F[a, c] * F[b, d] * gi[c, d] for c in range(4) for d in range(4)) - g0[a, b] * F2 / 4) / (4 * sp.pi * G))
    say("K4  for Q(s) = s the field is Maxwell's, strength s", zero(field(G, s, s ** 2 / (8 * sp.pi * G), g0, k0, e0, s) - max_) and sp.simplify(-F2 / 2 - s ** 2) == 0)
    rn = sp.sqrt(1 - 2 * M / r + q ** 2 / r ** 2)
    grn = rnd(rn, 1 / rn, r, th); T = field(G, q / r ** 2, (q / r ** 2) ** 2 / (8 * sp.pi * G), grn, [-rn, 0, 0, 0], [0, 1 / rn, 0, 0], q / r ** 2)
    ern = E_of(rn, 1 / rn)
    say("K5  Reissner and Nordstroem's charged body: metric and field fit", zero([ern[0] * rn ** 2 - 8 * sp.pi * G * T[0, 0], ern[1] / rn ** 2 - 8 * sp.pi * G * T[1, 1], ern[2] * r ** 2 - 8 * sp.pi * G * T[2, 2]]))
    eis = E_of(r ** (V ** 2), sp.sqrt(1 + 2 * V ** 2)); rho = 2 * V ** 2 / (1 + 2 * V ** 2) / r ** 2
    say("K6  Einstein's cluster of circling stars, all as fast (1939): N = r^(v^2), A^2 = 1 + 2 v^2, needs just the stars' stress", zero([eis[0] - rho, eis[1], eis[2] - rho * V ** 2 / 2]))
    circ = 1 / sp.sqrt(1 - v ** 2); du = [circ / N, 0, 0, v * circ / r]
    fall = [sp.simplify(sum(Gam[a][b][c].subs(th, sp.pi / 2) * du[b] * du[c] for b in range(4) for c in range(4))) for a in range(4)]
    say("K7  the circle falls freely exactly if v^2 = r N'/N", fall[0] == fall[2] == fall[3] == 0 and sp.simplify(fall[1] * A ** 2 * (1 - v ** 2) - (nu - v ** 2 / r)) == 0)

    # where the cloud's comes from
    x, y, z = sp.symbols('x y z', real=True); Y = [t, x, y, z]; Uf = sp.Function('U', positive=True)(x, y, z)
    gc = sp.diag(-1 / Uf ** 2, Uf ** 2, Uf ** 2, Uf ** 2); _, Ec = einstein(gc, Y)
    st2 = sum(sp.diff(Uf, i) ** 2 for i in (x, y, z)); lap = sum(sp.diff(Uf, i, 2) for i in (x, y, z)); kc = [-1 / Uf, 0, 0, 0]
    # e_a e_b s^2 = d_a U d_b U/U^2, so no root is needed
    s2 = st2 / Uf ** 4; ee = sp.Matrix(4, 4, lambda a, b: D(a, Uf, Y) * D(b, Uf, Y) / Uf ** 2)
    fl = sp.Matrix(4, 4, lambda a, b: (s2 * kc[a] * kc[b] - ee[a, b]) / 2 + (0 if MUT else 1) * (s2 * (gc[a, b] + kc[a] * kc[b]) - ee[a, b]) / 2)   # 4 pi G times it
    rho = -lap / (4 * sp.pi * G * Uf ** 3)
    say("K17 G13: a cloud of any shape with Q(s) = s solves Einstein's equations", zero(Ec - 8 * sp.pi * G * rho * sp.Matrix(4, 4, lambda a, b: kc[a] * kc[b]) - 2 * fl))

if P2:
    # ---------- 2. exact galaxies in numbers: choose pull g(r), warmth u(r) and Q; the rest follows ----------
    def lag2(Q, s, m=400):   # 2 * integral of Q from 0 to s
        z = (np.arange(m) + .5) / m; return 2 * np.array([np.mean(Q(z * x)) * x for x in np.atleast_1d(s)])
    def galaxy(Q, g, u, R, n=6001, G=1.0, grid=None):
        r = np.linspace(R / n, R, n) if grid is None else grid; d = lambda f: np.gradient(f, r, edge_order=2)
        gr, ur = g(r), u(r); Er = (1 + ur) * gr; qr = Q(Er); two_e = 2 * Er * qr - lag2(Q, Er)
        Xr = -gr * r + np.sqrt((gr * r) ** 2 + 1 - two_e * r * r); v2 = r * gr / Xr
        rc = d(r * r * qr) * Xr / (4 * pi * G * r * r)
        grs = (d(r * (1 - Xr ** 2)) / r ** 2 - two_e) / (8 * pi * G) - (1 + ur) * rc; rs = grs * (1 - v2)
        f = 4 * pi * r * r / Xr * rs / np.sqrt(1 - v2); M = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(r))]) + f[0] * r[0] / (1 + np.log(abs(f[1] / f[0]) + 1e-300) / np.log(r[1] / r[0]) if f[0] * f[1] > 0 else 3)
        # the equation left over: across the radius
        N1 = gr / Xr; Ehh = Xr ** 2 * (d(N1) + N1 ** 2 + N1 * d(Xr) / Xr + N1 / r + d(Xr) / Xr / r)
        left = Ehh - ((0 if MUT else 1) * lag2(Q, Er) + 4 * pi * G * grs * v2)
        return dict(r=r, g=gr, u=ur, E=Er, q=qr, v2=v2, rc=rc, rs=rs, M=M, left=left, X=Xr)
    fluids = {"on record's": lambda s: s / (1 + s), "s - s^2, then level": lambda s: np.where(s < .5, s - s * s, .25), "1 - e^-s, its second order 1/2": lambda s: 1 - np.exp(-s),
              "tanh, no second order": lambda s: np.tanh(s), "weaker weight 0.7 s": lambda s: .7 * s, "extremal, s": lambda s: s}
    worst = {}; bad = 0; LOW = float(next((x[4:] for x in sys.argv if x.startswith('low=')), 1e-3))   # below this w the grid's rounding, divided by w^2, is all one sees
    for name, Q in fluids.items():
        for g0_ in (.02, .3, 3.):
            for top in (.05, .2, .3):
                for warm in (0., 1.):
                    L = top ** 2 / g0_
                    for prof in (lambda r: g0_ + 0 * r, lambda r: g0_ / (1 + r / L), lambda r: g0_ * (r / L) / (1 + (r / L) ** 1.5)):
                        b = galaxy(Q, prof, lambda r: warm * top ** 2 * (r / L) ** 2 / (1 + (r / L) ** 2), 3 * L)
                        i = slice(60, -3); w = np.maximum.accumulate(np.maximum(b['v2'], b['u'])); fine = np.minimum.accumulate(np.minimum(b['rs'], b['rc']) >= -1e-9) & (w < .1) & (w > LOW)
                        if not fine[i].any(): bad += 1; continue
                        e = (np.abs(b['M'] / b['r'] - b['r'] * (b['g'] - b['q'])) / w ** 2)[i][fine[i]]; worst[name] = max(worst.get(name, 0), e.max())
                        scale = np.abs(b['g'] / b['r'])[i][fine[i]]; lft = np.abs(b['left'])[i][fine[i]] / scale; worst['left'] = max(worst.get('left', 0), np.median(lft))
    say("K8  the equation across the radius, not used to build them, holds in every galaxy (push = pull was put in)", worst.pop('left') < 1e-4)
    say("K9  G2: |G M/r - r (g - Q)| is at most 4 w^2 in every exact galaxy tried", max(worst.values()) <= 4, "largest: " + ", ".join(f"{k} {x:.2f}" for k, x in worst.items()) + f"; {bad} of 324 have no room for stars and are left out")

    def flat(Q, g, small):   # the galaxy of constant pull, at the place where v^2 = small
        b = galaxy(Q, lambda r: g + 0 * r, lambda r: 0 * r, small / g * 1.0); j = -2
        return b['v2'][j] ** 2 / b['M'][j], b, j
    rat = {k: [flat(Q, 10. ** -p, 10. ** (-p - 2))[0] for p in (1, 2, 3)] for k, Q in fluids.items()}
    say("K10 G3: v^4/(G M a0) goes to 1 as the pull weakens, for the three of equal strength with a0 = 1 and 2",
        abs(rat["on record's"][2] - 1) < .01 and abs(rat["s - s^2, then level"][2] - 1) < .01 and abs(rat["1 - e^-s, its second order 1/2"][2] / 2 - 1) < .01, "  ".join(f"{k}: " + ", ".join(f"{x:.3g}" for x in y) for k, y in rat.items()))
    say("K11 A1: for 0.7 s and for tanh it does not", rat["weaker weight 0.7 s"][2] < .01 and rat["tanh, no second order"][2] > 50)
    _, b, j = flat(fluids["on record's"], 1e-3, 1e-5)
    say("K12 A3: with the fluid counted in M it does not", b['v2'][j] ** 2 / (b['M'][j] + b['r'][j] ** 2 * b['q'][j]) < .01)
    _, b, j = flat(lambda s: s / 2, .3, .09); e2 = (b['M'] / b['r'] - b['r'] * (b['g'] - b['q']))[j] / b['v2'][j] ** 2
    say("K13 A2: the law is not exact", abs(e2) > .05, f"off by {e2:.2f} v^4")
    D0, eps = .02, .01; Qr = lambda s: np.maximum(D0, s / (1 + s)) + eps * s; mx = 0
    for g_ in (.03, .1, 1., 10.):
        for warm in (0., 1.):
            b = galaxy(Qr, lambda r: g_ + 0 * r, lambda r: warm * g_ * r, .05 / g_); i = slice(60, -3); w = np.maximum(b['v2'], b['u'])
            if (b['rs'][i] > 0).all(): mx = max(mx, (np.abs(b['M'] / b['r'] - b['r'] * (b['g'] ** 2 / (1 + b['g']) - eps * b['g'])) / w ** 2)[i].max())
    say("K14 G11: the push on record, eps and threshold included, within 6 w^2", 0 < mx <= 6, f"largest {mx:.2f}")
    good = []
    for V_ in (.25, .1, .01):
        R_ = V_ / 2; b = galaxy(fluids["on record's"], lambda r: V_ ** 2 / r, lambda r: 0 * r, R_, grid=np.geomspace(R_ * 1e-7, R_, 9001)); i = slice(3, -3)
        good.append((b['rs'][i].min() > 0 and b['rc'][i].min() > 0, (np.abs(b['v2'] - V_ ** 2) / V_ ** 4).max(), (np.abs(b['M'] - V_ ** 4 * b['r'] / (b['r'] + V_ ** 2)) / b['r'] / V_ ** 4)[i].max(), np.median(np.abs(b['left'] * b['r'] ** 2)) / V_ ** 2))
    say("K18 G8: the flat curve: densities positive, v^2 within 2 V^4, G M within 6 V^4 r, the equation across the radius holds", all(x[0] and x[1] <= 2 and x[2] <= 6 and x[3] < 1e-4 for x in good), "; ".join(f"{x[1]:.2f}, {x[2]:.2f}" for x in good))
    sh = {}
    for k, Q in {"1": fluids["on record's"], "0.7": fluids["weaker weight 0.7 s"]}.items():
        _, b, j = flat(Q, 1e-4, 1e-6); sh[k] = b['M'][j] / (b['r'][j] ** 2 * b['q'][j])
    say("K19 G5: the stars' share beside the fluid goes to nothing for k = 1, to (1 - k)/k for k = 0.7", sh["1"] < 1e-3 and abs(sh["0.7"] - .3 / .7) < 1e-3, f"{sh['1']:.1e}, {sh['0.7']:.4f}")
    r_ = np.logspace(2, 5, 4)
    def solve(Q, GM):
        out = []
        for x in r_:
            lo, hi = 1e-30, 1e6
            for _ in range(200):
                m = (lo * hi) ** .5; lo, hi = (m, hi) if m - Q(m) < GM / x ** 2 else (lo, m)
            out.append(lo)
        return np.array(out)
    f1 = (r_ * solve(fluids["on record's"], 2.)) ** 2
    f3 = r_ ** 2 * solve(fluids["weaker weight 0.7 s"], 1.)
    say("K15 G4 and G6: (r g)^2 -> G M a0 for equal strength; r^2 g = G M/(1 - k) for k = 0.7", abs(f1[-1] / 2 - 1) < 1e-3 and np.allclose(f3, 1 / .3, rtol=1e-6))

    # ---------- 3. where the stress comes from ----------
    rng = np.random.default_rng(3); worst9 = 0
    def lagr(Q, s): return float(lag2(Q, s, 4000)[0]) / 2 / (4 * pi)
    for Q in (fluids["on record's"], fluids["extremal, s"], lambda s: np.minimum(s, 1.)):
        for _ in range(4):
            n_, l_, r_n, q_n, s_ = rng.uniform(.5, 2, 5); g_ = np.diag([-n_ ** 2, l_ ** 2, r_n ** 2, q_n ** 2]); H_ = rng.normal(size=(4, 4)); H_ = H_ + H_.T
            f = np.zeros((4, 4)); f[1, 0] = s_ * n_ * l_; f[0, 1] = -f[1, 0]
            strength = lambda g: np.sqrt(-.5 * np.einsum('ac,bd,ab,cd', np.linalg.inv(g), np.linalg.inv(g), f, f))
            act = lambda t: np.sqrt(-np.linalg.det(g_ + t * H_)) * lagr(Q, strength(g_ + t * H_)); h = 1e-4
            k_, e_ = np.array([-n_, 0, 0, 0]), np.array([0, l_, 0, 0]); p, L = float(Q(np.float64(s_))) / (4 * pi), lagr(Q, s_)
            T_ = (s_ * p - L) * (np.outer(k_, k_) - np.outer(e_, e_)) + (0 if MUT else 1) * L * (g_ + np.outer(k_, k_) - np.outer(e_, e_)); gi_ = np.linalg.inv(g_)
            want = .5 * np.sqrt(-np.linalg.det(g_)) * np.sum(gi_ @ T_ @ gi_ * H_); have = (act(h) - act(-h)) / 2 / h
            worst9 = max(worst9, abs(want - have), abs(strength(g_) - s_))
    say("K16 G12: varying all ten parts of the metric in sqrt(-g) L gives `field`", worst9 < 1e-4, f"largest miss {worst9:.1e}")

print(f"{sum(ok_all)} of {len(ok_all)} pass{' (MUTATE)' if MUT else ''}")
sys.exit(0 if all(ok_all) or MUT else 1)
