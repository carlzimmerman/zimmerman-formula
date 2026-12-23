"""RFM3 checks of the relativistic form in which each charge carries its state (FROZEN_CRITERIA.md 2618169ffa).
  python3 -W ignore -B rfm3.py            -> rfm3.out
  python3 -W ignore -B rfm3.py MUTATE     -> rfm3_MUTATE.out, exit 1: C1 with the push's potential of the wrong sign in the stream action, C1 with the field's energy of the wrong sign, C9 with changes of state at half price
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from sympy.calculus.euler import euler_equations
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; EPS, Y0 = .003, .08; DT0 = Y0 / (1 + Y0)
END = "RFM3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
G0, CL, MSUN, KPC, H0 = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19, 67.4e3 / 3.0856776e22; OM, OB = .315, .049
FOOT, VST = {"canonical": 9.3603e-11, "alt": 1.1312e-10}, {"canonical": 668.5e3, "alt": 807.9e3}; LAM = 1e-3; EH = lambda z: math.sqrt(OM * (1 + z) ** 3 + 1 - OM)
def ok(name, c, s):
    c = bool(c); LG.append("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); print(LG[-1], flush=True)
    if not c and name not in bad: bad.append(name)
def note(s): LG.append("      " + s); print(LG[-1], flush=True)
zero = lambda e: sp.simplify(e) == 0


# ---- the push as a function of the flux, and the field's energy: E(D) of the page, w(D) = its integral (times a0^2/4 pi G)
def push(D, D0, eps=EPS):
    D = np.asarray(D, float); lo = (D - D0) / eps; b = 1 + eps - D; hi = (-b + np.sqrt(b * b + 4 * eps * np.maximum(D, 0))) / (2 * eps); y0 = D0 / (1 - D0) if D0 < 1 else np.inf; return np.where(D <= D0, 0., np.where(lo <= y0, lo, hi))
def dual(E, D0, eps=EPS):
    """the function of the slope that belongs to w: its derivative is the flux max(D0, E/(1+E)) + eps E"""
    E = np.asarray(E, float); y0 = D0 / (1 - D0) if D0 < 1 else np.inf; up = np.where(E <= y0, D0 * E, (D0 * y0 - y0 + math.log1p(y0) if D0 < 1 else 0.) + E - np.log1p(E)); return up + eps * E * E / 2
energy = lambda D, D0: D * push(D, D0) - dual(push(D, D0), D0)


def c1(sgn=1, wsgn=1, tag=""):
    """round, static, weak field. Functions of r: flux P, potential y, gravity phi, charge inside M_c (varying it moves the streams' places); ordinary matter M_b given; every stream has the state f. W: any function, W' = a0 E"""
    r, G, a0, f, eps = sp.symbols("r G a_0 f epsilon", positive=True); P, y, ph, Mc, Mb = (sp.Function(k)(r) for k in ("P", "y", "phi", "M_c", "M_b")); W = sp.Function("W"); X = sp.Symbol("X"); fl = -sgn * P
    for val, name in ((f, "state f"), (sp.Integer(0), "stirred, f = 0")):
        L = -r ** 2 * ph.diff(r) ** 2 / (2 * G) - ph * (Mb.diff(r) + Mc.diff(r)) + 4 * sp.pi * r ** 2 * (P * y.diff(r) - wsgn * W(fl)) - sgn * val * y * Mc.diff(r); E = dict(zip("Pyfm", [q.lhs for q in euler_equations(L, [P, y, ph, Mc], r)])); g = ph.diff(r)
        ok("C1", zero(E["f"].subs(sp.Derivative(ph, (r, 2)), sp.diff(G * (Mb + Mc) / r ** 2, r)).subs(ph.diff(r), G * (Mb + Mc) / r ** 2).doit()), tag + "%s: vary gravity: g = G (M_b + M_c)/r^2, ordinary matter and cold charge alike" % name)
        if name != "state f": ok("C1", zero(E["y"] + sp.diff(4 * sp.pi * r ** 2 * P, r)) and zero(E["m"] - g), tag + "stirred: it feeds no flux and feels gravity alone, as ordinary cold matter does"); continue
        sol = -sgn * f * Mc / (4 * sp.pi * r ** 2); ok("C1", zero(E["y"].subs(P, sol).doit()), tag + "vary y: the flux is f times the charge inside over 4 pi r^2")
        yp = sp.Symbol("yp"); s = sp.solve(E["P"].doit().subs(y.diff(r), yp), yp)[0]; Wp = list(s.atoms(sp.Subs)) or list(s.atoms(sp.Derivative)); assert len(Wp) == 1; e_ = sp.Symbol("e", positive=True); s = s.subs(Wp[0], a0 * e_)     # W' = a0 E, E > 0 above the threshold
        ok("C1", sp.simplify(s / (a0 * e_)) == -1, tag + "vary P: dy/dr = -a0 E(D), D = 4 pi G |P|/a0: the potential is positive in a halo and falls outward, so to turn calm costs energy")
        rest = E["m"].subs(y.diff(r), yp); ok("C1", zero(rest - (g + sgn * f * yp)), tag + "vary a stream's place: at rest g = -f dy/dr, not typed in"); gg = sp.Symbol("g", positive=True); sl = sp.solve(rest.subs(ph.diff(r), gg).subs(yp, s), e_); ok("C1", len(sl) == 1 and zero(sl[0] - gg / (a0 * f)), tag + "so E = g/(f a0): with f = 1 the push over a0 is the whole pull over a0")
        gN = sp.simplify(gg - a0 * (sl[0] / (1 + sl[0]) + eps * sl[0]).subs(f, 1)) if sl else sp.nan; ok("C1", bool(sl) and zero(gN - (gg ** 2 / (a0 + gg) - eps * gg)), tag + "f = 1, D = (g - g_N)/a0 = E/(1+E) + eps E: g_N of the ordinary matter alone = g^2/(a0 + g) - eps g")
    if not tag: ok("C1", abs(push(DT0 + EPS * Y0 * (1 + 1e-9), DT0) - Y0) < 1e-6, "the law begins where E = D0/(1 - D0): g = %.3f a0 for D0 = %.4f; there eps = %.3f moves g_N by %.1f per cent, at g = a0 by %.1f, less further in" % (Y0, DT0, EPS, 100 * EPS * (1 + Y0) / Y0, 200 * EPS))


def c2():
    z = np.random.default_rng(3); n = 10 ** 6; D0 = 10 ** z.uniform(math.log10(.07), math.log10(40), n); a, b = (z.normal(size=(n, 3)) for _ in range(2)); a *= (10 ** z.uniform(-4, 3, n) / np.linalg.norm(a, axis=1))[:, None]; k = z.random(n) < .5; b = np.where(k[:, None], b * (10 ** z.uniform(-4, 3, n) / np.linalg.norm(b, axis=1))[:, None], a * (1 + 10 ** z.uniform(-6, 0, n))[:, None] + b * (1e-3 * np.linalg.norm(a, axis=1))[:, None])
    def flux(v): E = np.linalg.norm(v, axis=1); return v * ((np.maximum(D0, E / (1 + E)) + EPS * E) / E)[:, None]
    d = ((flux(a) - flux(b)) * (a - b)).sum(1) / ((a - b) ** 2).sum(1); ok("C2", d.min() >= .99 * EPS and (D0 > 1).any() and (D0 < 1).any(), "(flux - flux').(slope - slope') is at least %.5f of |slope - slope'|^2 in a million random pairs, D0 from 0.07 to 40 (by hand at least eps = %.3f): strictly monotone, so one potential for a given charge" % (d.min(), EPS))
    E = sp.Symbol("E", positive=True); ok("C2", zero(sp.diff(E / (1 + E), E) - 1 / (1 + E) ** 2), "by hand: the flux is grad of a convex function of the slope: D0 |E| or E - ln(1+E), each convex, joined with no fall in slope at D0/(1-D0), plus eps E^2/2; at D0 above 1 only D0 |E| + eps E^2/2")
    DD = np.concatenate([np.linspace(0, 3, 30001), np.geomspace(3, 100, 3001)]); gx, gw = np.polynomial.legendre.leggauss(8); fine_, wst = True, 0.
    for q in (DT0, .5, .999, 1., 1.2, 5.):
        up = push(DD, q); wq = np.concatenate([[0], np.cumsum(.5 * np.diff(DD) * (gw[:, None] * push(.5 * (DD[1:] + DD[:-1]) + .5 * np.diff(DD) * gx[:, None], q)).sum(0))]); fine_ &= bool((np.diff(up) >= 0).all() and up.min() >= 0 and up[DD <= q].max() == 0); wst = max(wst, np.abs(energy(DD, q) - wq).max() / wq.max())
    ok("C2", fine_ and wst < 1e-6, "for D0 = 0.074, 0.5, 0.999, 1, 1.2, 5 the push is zero below the threshold and never falls as the flux grows, so the field's energy is its integral, not negative and convex: said for every flux at every time (closed form against the integral %.0e)" % wst)
    N = 48; kx = 2 * np.pi * np.fft.fftfreq(N)[:, None]; ky = 2 * np.pi * np.fft.fftfreq(N)[None, :]; lap = 4 * np.sin(kx / 2) ** 2 + 4 * np.sin(ky / 2) ** 2; lap[0, 0] = 1
    grad = lambda y: np.stack([np.roll(y, -1, 0) - y, np.roll(y, -1, 1) - y]); div = lambda q: q[0] - np.roll(q[0], 1, 0) + q[1] - np.roll(q[1], 1, 1); X = np.stack(np.meshgrid(np.arange(N), np.arange(N), indexing="ij"))
    for D0, amp in ((DT0, .5), (3., 9.)):
        s = np.zeros((N, N))
        for _ in range(6): c = z.uniform(0, N, 2); q = (X - c[:, None, None] + N / 2) % N - N / 2; s += z.random() * np.exp(-(q ** 2).sum(0) / 2 / z.uniform(1.5, 4) ** 2)
        s -= s.mean(); g = grad(np.real(np.fft.ifft2(np.fft.fft2(s) / lap))); s *= amp / np.sqrt((g ** 2).sum(0)).max(); out = []
        for start in range(2):
            y = z.normal(size=(N, N)) * 10 ** (2 * start); u = z.normal(size=(2, N, N)) * 3; sg = .1
            for it in range(12000):
                v = grad(y) + u; Q = np.sqrt((v ** 2).sum(0)); lo, hi = np.zeros_like(Q), Q.copy()
                for _ in range(45): m = .5 * (lo + hi); up = np.maximum(D0, m / (1 + m)) + EPS * m + sg * (m - Q) > 0; hi = np.where(up, m, hi); lo = np.where(up, lo, m)
                q = v * (np.where(sg * Q <= D0, 0, .5 * (lo + hi)) / np.maximum(Q, 1e-300)); t = np.fft.fft2(s / sg - div(q - u)) / lap; t[0, 0] = 0; y = np.real(np.fft.ifft2(t)); dy = grad(y); u = u + dy - q
                if it % 200 == 199 and np.abs(dy - q).max() < 1e-9 * max(1, np.abs(dy).max()): break
            out.append(y)
        d = np.abs(out[0] - out[1]).max() / np.ptp(out[0]); ok("C2", d < 1e-5, "flat, two-dimensional, D0 = %.3f, six random bodies, largest flux %.1f: two far starts end on one potential, apart by %.1e of its range (largest slope %.2f a0)" % (D0, amp, d, np.sqrt((grad(out[0]) ** 2).sum(0)).max()))


def c3():
    N, M, m, f, y, kp, j = sp.symbols("N M m f y kappa_ j", positive=True); b1, b2, p0, p1, p2, h11, h12, h22 = sp.symbols("N1 N2 p0 p1 p2 h11 h12 h22", real=True); h = sp.Matrix([[h11, h12], [h12, h22]]); b = sp.Matrix([b1, b2]); bl = h * b      # two directions on the slice are enough for a general h and shift
    g = sp.zeros(3); g[0, 0] = -N ** 2 + (b.T * bl)[0]; g[0, 1] = g[1, 0] = bl[0]; g[0, 2] = g[2, 0] = bl[1]; g[1:, 1:] = h; gi = g.inv().applyfunc(sp.simplify); pv = sp.Matrix([p0, p1, p2]); shell = sp.simplify((pv.T * gi * pv)[0] + M ** 2); p2_ = sp.simplify((sp.Matrix([p1, p2]).T * h.inv() * sp.Matrix([p1, p2]))[0]); en = sp.sqrt(M ** 2 + p2_)
    root = b1 * p1 + b2 * p2 - N * en; ok("C3", zero(shell.subs(p0, root)), "on the mass shell p_0 = N^i p_i - N sqrt(M^2 + p^2), M = m (1 + u)"); H = -(root + m * (f * y + kp) * (-N)); ok("C3", zero(H - (N * en - b1 * p1 - b2 * p2 + N * m * (f * y + kp))), "energy of a stream: N sqrt(M^2 + p^2) - N^i p_i + N m (f y + kap), since n_m = (-N, 0)")
    v = sp.Matrix([sp.diff(H, p1) + b1, sp.diff(H, p2) + b2]) / N; v2 = sp.simplify((v.T * h * v)[0]); ok("C3", zero(v2 - p2_ / (M ** 2 + p2_)) and not v2.has(y, f, kp), "speed against the clock squared = p^2/(M^2 + p^2): below 1 whatever y, f and kap are")
    s = sp.Symbol("s"); fs, ps, ts = (sp.Function(k)(s) for k in ("f", "varphi", "t")); L = -m * fs * y * N * ts.diff(s) - m * j * fs * ps.diff(s); e = [q.lhs for q in euler_equations(L, [ps, fs], s)]; ok("C3", zero(e[0] - m * j * fs.diff(s)) and zero(e[1] + m * (y * N * ts.diff(s) + j * ps.diff(s))), "vary the phase: df/ds = 0; vary f: j dphi/dt = -N y, a clockwork that acts back on nothing")
    x, r, L_, pr = sp.symbols("x r L p", positive=True); ph, yr = sp.Function("Phi")(r), sp.Function("y")(r); Hs = (1 + x ** 2 * ph) * (sp.sqrt(1 + x ** 2 * (pr ** 2 + L_ ** 2 / r ** 2)) / x ** 2 + f * yr + kp) - 1 / x ** 2; S = sp.series(Hs, x, 0, 2).removeO(); S = sp.simplify(S.subs(x, 0)) if not S.has(1 / x) else sp.nan
    ok("C3", zero(S - (ph + (pr ** 2 + L_ ** 2 / r ** 2) / 2 + f * yr + kp)) and zero(sp.diff(S, pr) - pr) and zero(-sp.diff(S, r) - (L_ ** 2 / r ** 3 - ph.diff(r) - f * yr.diff(r))), "slow limit: dr/dt = p, dp/dt = L^2/r^3 - dPhi/dr - f dy/dr; kap is uniform and moves nothing; next terms are (v/c)^2 smaller")
    sys.path.insert(0, os.path.join(HERE, "..", "GWP9_switch_that_follows_the_depth")); keep, sys.argv = sys.argv, ["x"]; import gwp9s_lib as S9; sys.argv = keep; Q, C = S9.Q, S9.C; z = np.random.default_rng(11); n = 3000; w, wg = 0, 0
    for foot, Mc, R0, vote in (("canonical", 4e12, 60., 1), ("alt", 1.5e13, 100., 1), ("alt", 3e12, 50., 1), ("canonical", 2e12, 60., 0), ("alt", 8e12, 120., 0)):
        q = (np.arange(n) + z.random(n)) / n; R = np.sort(R0 * q ** (1 / 3.) * (1 - .97 * q ** 2) ** -.35); mm = np.full(n, Mc / n); st = z.random(n) * np.where(R > np.median(R), 1., .6); L2 = z.random(n) * .8 * Q.G * Mc * R; a = {}
        for ps in (1., 0.):
            s = Q.Run(foot, 1e10, R.copy(), mm, lambda t: 1., lambda t: 1., y0=Y0, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.1); s.p.Ec, s.p.sc, s.p.form, s.p.push = 1e30, 1e9, 1, ps; S9.rule(); X = S9.NEW[1]; S9.put(X, QZ=0., BAND=1., HN=math.log(1.03)); S9.W5.start(X, 1., 1, 1.); np.ctypeslib.as_array(X.cf_now(), (n,))[:] = st; s.L2 = L2.copy(); s.met, s.gone = np.zeros(n), np.zeros(1); h = 1e-9
            X.slow(C.byref(s.p), 0., h, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e9, .05, s.met, s.gone); a[ps] = s.v / h; assert np.allclose(s.R, R, rtol=1e-6)
        want = st * s.p.a0 * push(Q.G * (np.cumsum(st * mm) - .5 * st * mm) / (s.p.a0 * R * R), DT0, s.p.eps); grav = L2 / R ** 3 - Q.G * (np.cumsum(mm) - .5 * mm) / R ** 2 - Q.G * 1e10 / (R + s.p.ah) ** 2; k = R > 1; e1 = math.sqrt(np.mean((a[1.] - a[0.] - want)[k] ** 2) / np.mean(want[k] ** 2)); e2 = math.sqrt(np.mean((a[0.] - grav)[k] ** 2) / np.mean(grav[k] ** 2)); w, wg = (max(q, v) if np.isfinite(v) else math.inf for q, v in ((w, e1), (wg, e2))) if vote else (w, wg)
        note("%s, %d shells, %.1e Msun, random states 0 to 1: the program's push against f a0 E(D): %.2f per cent rms (largest push %.2f a0); its gravity and sideways motion %.2f per cent%s" % (foot, n, Mc, 100 * e1, want.max() / s.p.a0, 100 * e2, "" if vote else "; no vote: this body barely passes the threshold, and the program spreads charge over nodes 3 per cent wide"))
    ok("C3", w < .01 and wg < .01, "GWP9's program runs these equations at given states, bodies pushed as hard as a galaxy's halo: worst %.2f per cent rms (1 allowed)" % (100 * max(w, wg)))
    r = 3000 * KPC; ok("C3", all((1 - .5) * OM * (1 - OB / OM) / 2 * H0 ** 2 * (1 + zz) ** 3 * r / (1 + zz) / FOOT[f_] / (DT0 * EH(zz)) < .01 for f_ in FOOT for zz in (0., 1.)), "the program takes the mean of all charge where the form takes the mean of the calm charge: even with half of all charge stirred this moves the flux by less than 1 per cent of the threshold within 3 Mpc comoving (redshift 0 and 1)")


def c4():
    """uniform space per unit of comoving space: n streams of charge m, state f and mass M at rest, ordinary mass m_b"""
    t = sp.Symbol("t"); G, lam, Lam, m, M, f, n, mb = sp.symbols("G lam Lambda m M f n m_b", positive=True); a, N, y, nu, kp, mu = (sp.Function(k)(t) for k in ("a", "N", "y", "nu", "kappa_", "mu")); H = a.diff(t) / (a * N)
    L = N * a ** 3 * ((3 * H ** 2 - (1 + lam) * 9 * H ** 2 - 2 * Lam) / (16 * sp.pi * G) + y * nu + kp * mu) - n * N * (M + m * (f * y + kp)) - N * mb; e = lambda q: sp.simplify((sp.diff(L, q) - sp.diff(sp.diff(L, q.diff(t)), t)).doit())
    ok("C4", zero(sp.solve(e(y), nu)[0] - m * f * n / a ** 3) and zero(sp.solve(e(kp), mu)[0] - m * n / a ** 3), "vary y and kap: nu = f m n/a^3, mu = m n/a^3: both thin with the slice's volume"); ok("C4", zero(e(nu) - N * a ** 3 * y) and zero(e(mu) - N * a ** 3 * kp), "vary nu and mu: y = 0 and kap = 0 (W and its slope in mu are zero at no flux): no push in uniform space")
    h2 = sp.Symbol("h2"); off = {y: 0, kp: 0}; s = sp.solve(e(N).subs(off).subs(a.diff(t), sp.sqrt(h2) * a * N), h2); rho = (M * n + mb) / a ** 3; ok("C4", len(s) == 1 and zero(s[0] * (1 + sp.Rational(3, 2) * lam) - (8 * sp.pi * G * rho + Lam) / 3), "vary N: H^2 (1 + 3 lam/2) = (8 pi G rho + Lambda)/3")
    ea = e(a).subs(off); ok("C4", any(zero((sp.diff(e(N).subs(off), t) * N + q * a.diff(t) * ea).doit()) for q in (1, -1)), "vary a: nothing new, it follows from the others"); x, Omm = sp.symbols("x Omega_m", positive=True); ok("C4", zero(s[0].subs({M: m}) / s[0].subs({M: m, a: 1}) - (Omm * x + 1 - Omm).subs({x: a ** -3, Omm: 8 * sp.pi * G * (m * n + mb) / (8 * sp.pi * G * (m * n + mb) + Lam)})), "so E_H^2 = Om mu/mu_0 + 1 - Om is (H/H0)^2 for matter and Lambda, for any lam")


def c5():
    t, x, y, z = X = sp.symbols("t x y z"); a, h = sp.Function("a")(t), sp.Function("h")(t, z); e = sp.Symbol("e"); g = sp.diag(-1, a ** 2 * sp.exp(e * h), a ** 2 * sp.exp(-e * h), a ** 2); gi = g.inv(); det = sp.simplify(-g.det())
    Ga = [[[sp.simplify(sum(gi[i, d] * (g[d, j].diff(X[k]) + g[d, k].diff(X[j]) - g[j, k].diff(X[d])) for d in range(4)) / 2) for k in range(4)] for j in range(4)] for i in range(4)]
    Ric = lambda j, k: sum(Ga[i][j][k].diff(X[i]) - Ga[i][j][i].diff(X[k]) + sum(Ga[i][i][d] * Ga[d][j][k] - Ga[i][k][d] * Ga[d][j][i] for d in range(4)) for i in range(4)); Rs = sp.simplify(sum(gi[j, j] * Ric(j, j) for j in range(4))); th = sp.simplify(sum(Ga[i][i][0] for i in range(4)))
    ok("C5", zero(det - a ** 6) and zero(th - 3 * a.diff(t) / a), "volume and theta are untouched by the wave, to every order: the lam term, nu, mu and the density of charge do not see it")
    w = sp.Symbol("w", positive=True); PV, QV, ZV, XV = ([sp.Function("%s%d" % (c, i))(*X) for i in range(3)] for c in "PQZX"); yy, kk, n1, m1, dn = (sp.Function(c)(*X) for c in ("Y", "K", "n1", "m1", "dn")); f, nb = sp.symbols("f nb", positive=True); D3 = lambda V, s: sum(e * V[i] * e * s.diff(X[i + 1]) for i in range(3))      # ripples of every field of the push; W any function that starts with w |P|^2/2
    psh = a ** 3 * (D3(PV, yy) + D3(QV, kk) + D3(ZV, n1) + D3(XV, m1) - w / 2 * sum(g[i + 1, i + 1] * e ** 2 * PV[i] ** 2 for i in range(3)) + e * yy * (f * nb + e * n1) + e * kk * (nb + e * m1)) - (nb * a ** 3 + e * dn) * (f * e * yy + e * kk)
    q = sp.expand(sp.series(sp.expand(psh), e, 0, 4).removeO()); ok("C5", zero(q.coeff(e, 1)) and not q.coeff(e, 2).has(h) and q.coeff(e, 3).has(h), "the push meets the wave at third order in the ripples only"); eq = sp.simplify(euler_equations(sp.series(a ** 3 * Rs, e, 0, 3).removeO().coeff(e, 2), [h], [t, z])[0].lhs / a ** 3); wave = h.diff(t, 2) + 3 * a.diff(t) / a * h.diff(t) - h.diff(z, 2) / a ** 2; ok("C5", zero(eq + wave) or zero(eq - wave), "its equation: h'' + 3 H h' - (d^2 h/dz^2)/a^2 = 0, speed of light")


def c6():
    """ripples on flat space. Scalars: lapse 1 + A, shift d_i B, slices e^(2Z); y, P = dF, nu, zeta = dS, kap, Q = dU, mu, xi = dV. nb: uniform charge, held at its places, f its state; w: W''"""
    lam, k, om, nb, f, w, c = sp.symbols("lam k omega nb f w c", real=True); Q = sp.zeros(11); I, hf = sp.I, sp.Rational(1, 2); A, B, Z, Y, F, NU, S, K, U, MU, V = range(11); zz, bb, zb, az = 3 * om ** 2 - 9 * (1 + lam) * om ** 2 + 2 * k ** 2, -lam * k ** 4, I * om * k ** 2 * (1 - 3 * (1 + lam)), 2 * k ** 2          # c = 1/(16 pi G)
    def put(i, j, v): Q[i, j] += hf * v; Q[j, i] += hf * v
    Q[Z, Z], Q[B, B], Q[B, Z], Q[Z, B] = c * zz, c * bb, c * zb, -c * zb; put(A, Z, 2 * c * az); put(Y, F, k ** 2); Q[F, F] = -hf * w * k ** 2; put(Y, NU, 1); put(NU, S, k ** 2); put(K, U, k ** 2); put(K, MU, 1); put(MU, V, k ** 2); put(Z, Y, 3 * f * nb); put(Z, K, 3 * nb)
    d = sp.factor(Q.det(method="berkowitz")); d0 = sp.factor(d.subs(nb, 0)); ok("C6", d0 != 0 and not d0.has(om), "scalars, empty flat space: determinant of all eleven ripples %s: no frequency, so no scalar wave, and none is left open for lam not 0" % d0); ok("C6", d != 0 and not d.has(om), "scalars, with a uniform charge held at its places: %s" % d)
    t, x, e = sp.symbols("t x e"); fA, fB, fZ = (sp.Function(q)(t, x) for q in "ABZ"); n, hh = 1 + e * fA, sp.exp(2 * e * fZ); Nx = e * fB.diff(x); gam = hh.diff(x) / (2 * hh); K1 = (hh.diff(t) - 2 * (Nx.diff(x) - gam * Nx)) / (2 * n) / hh; Ky = (hh.diff(t) - 2 * gam * Nx) / (2 * n) / hh; R3 = -(4 * (e * fZ).diff(x, 2) + 2 * (e * fZ).diff(x) ** 2) / hh; vol = hh ** sp.Rational(3, 2)
    L2 = sp.series(vol * n * (K1 ** 2 + 2 * Ky ** 2 - (1 + lam) * (K1 + 2 * Ky) ** 2 + R3), e, 0, 3).removeO().coeff(e, 2); Zt, Bxx = fZ.diff(t), fB.diff(x, 2); want = 3 * Zt ** 2 - 2 * Zt * Bxx + Bxx ** 2 - (1 + lam) * (3 * Zt - Bxx) ** 2 - 4 * fA * fZ.diff(x, 2) - 4 * fZ * fZ.diff(x, 2) - 2 * fZ.diff(x) ** 2; ok("C6", zero(sp.expand(sp.simplify(L2 - want))), "the metric's quadratic action used there, against a direct expansion")
    y, F_, nu, S_, kp, U_, mu, V_ = (sp.Function(q)(t, x) for q in ("y", "F", "nu", "S", "kap", "U", "mu", "V")); dd = lambda p, q: e * p.diff(x) * e * q.diff(x); psh = vol * n * (dd(F_, y) + dd(S_, nu) + dd(U_, kp) + dd(V_, mu) - w / 2 * hh * (e * F_.diff(x)) ** 2 + e * y * (f * nb + e * nu) + e * kp * (nb + e * mu)) - n * nb * (f * e * y + e * kp); q2 = sp.series(psh, e, 0, 3).removeO().coeff(e, 2)
    wantp = F_.diff(x) * y.diff(x) + S_.diff(x) * nu.diff(x) + U_.diff(x) * kp.diff(x) + V_.diff(x) * mu.diff(x) - w / 2 * F_.diff(x) ** 2 + y * nu + kp * mu + 3 * nb * fZ * (f * y + kp); ok("C6", zero(sp.expand(q2 - wantp)) and not any(q2.has(sp.Derivative(q, t)) for q in (y, F_, nu, kp, mu)), "the push's quadratic action used there, against a direct expansion; no time derivative in it")
    b, V1 = sp.Function("b")(t, x), sp.Function("v")(t, x); q = e * V1.diff(x); h = sp.Matrix([[1, q], [q, 1 + q ** 2]]); hi = h.inv(); Nl = h * sp.Matrix([e * b, 0]); co = [sp.Symbol("s_"), x]; G3 = [[[sum(hi[i, l] * (h[l, j_].diff(co[k_]) + h[l, k_].diff(co[j_]) - h[j_, k_].diff(co[l])) for l in range(2)) / 2 for k_ in range(2)] for j_ in range(2)] for i in range(2)]      # directions s (along the vector) and x (along the wave); slices are flat space in other coordinates, so their own curvature is zero
    Kd = sp.Matrix(2, 2, lambda i, j_: (h[i, j_].diff(t) - (Nl[i].diff(co[j_]) + Nl[j_].diff(co[i]) - 2 * sum(G3[l][i][j_] * Nl[l] for l in range(2)))) / 2); Km = hi * Kd; L2 = sp.series(sp.simplify((Km * Km).trace() - (1 + lam) * Km.trace() ** 2), e, 0, 3).removeO().coeff(e, 2); ok("C6", zero(sp.expand(L2 - sp.Rational(1, 2) * (b.diff(x) - V1.diff(t, x)) ** 2)), "vectors of the metric: quadratic action (1/2)(d_x (b - dv/dt))^2: v is a choice of coordinates, and with v = 0 no time derivative is left: b = 0, no vector wave")
    note("vectors of the push: P is held by W where it is not zero; the transverse parts of Q, zeta, xi meet no gradient of a scalar and stand in no term")
    T, Zv, Nv, Pv, yv = (sp.symbols("%s0:4" % q, real=True) for q in ("T", "Z", "N_", "P", "y_")); eta = sp.diag(-1, 1, 1, 1); up = lambda q: [eta[i, i] * q[i] for i in range(4)]; dot = lambda p, q: sum(p[i] * eta[i, i] * q[i] for i in range(4)); N2 = -1 / dot(T, T); L = lambda V, s: sum(V[i] * s[i] for i in range(4)) + sum(V[i] * T[i] for i in range(4)) * dot(T, s) * N2      # V^m (projected gradient of s)_m; T = gradient of the clock
    Fp = sp.Symbol("Fp"); on = lambda V: {V[0]: -sum(V[i] * T[i] for i in range(1, 4)) / T[0]}; r1 = [sp.simplify(sp.diff(L(Zv, Nv), T[i]).subs({Nv[j_]: Fp * T[j_] for j_ in range(4)}).subs(on(Zv)) + Fp * Zv[i].subs(on(Zv))) for i in range(4)]; ok("C6", all(q == 0 for q in r1), "full equations: zeta enters the clock's equation only as (dnu/dtau) times its divergence, which nu's own equation fixes; so do Q with kap and xi with mu: their transverse parts change nothing")
    r2 = [sp.simplify((sp.diff(L(Pv, yv), T[i]) - Pv[i] * dot(T, yv) * N2).subs(on(Pv))) for i in range(4)]; ok("C6", all(q == 0 for q in r2), "P enters it as the divergence of (dy/dtau) P: where W is zero y is uniform and so is dy/dtau: there too only the divergence counts, which y's equation fixes")


def clock():
    """the clock's own equation, by varying the clock alone: div [ N D(lam theta/8 pi G) + (dy/dtau) P + nu' zeta + kap' Q + mu' xi + N (f y + kap) j ] = 0. The four field terms are c6's; here the streams' and theta's"""
    T, U = (sp.symbols("%s0:4" % q, real=True) for q in ("T", "U")); eta = [-1, 1, 1, 1]; N = (-sum(eta[i] * T[i] ** 2 for i in range(4))) ** sp.Rational(-1, 2); L = -N * sum(U[i] * T[i] for i in range(4)); nn = [-N * eta[i] * T[i] for i in range(4)]; un = sum(U[i] * (-N * T[i]) for i in range(4)); ok("C7", all(zero(sp.diff(L, T[i]) + N * (U[i] + un * nn[i])) for i in range(4)), "clock varied: a stream's n_m dx^m gives -N times its velocity along the slice")
    t, x = sp.symbols("t x"); jt = sp.symbols("a b c d g_", real=True); a, b, c, d, g_ = jt; Nj = 1 / sp.sqrt(a ** 2 - b ** 2); th = sp.together(sum(sp.diff(q, a) * s1 + sp.diff(q, b) * s2 for q, s1, s2 in ((Nj * a, c, d), (-Nj * b, d, g_)))); L = -th ** 2 / 2          # a, b: first derivatives of the clock (t, x), c, d, g_: second (tt, tx, xx); n^m = -N (clock's gradient)^m
    tau = t + sp.Rational(1, 7) * t * x + sp.Rational(1, 5) * x ** 2 - sp.Rational(1, 11) * t ** 2 * x + sp.Rational(1, 13) * x ** 3 * t + sp.Rational(1, 17) * t ** 3; sb = {a: tau.diff(t), b: tau.diff(x), c: tau.diff(t, 2), d: tau.diff(t, x), g_: tau.diff(x, 2)}; ev = lambda q: q.subs(sb, simultaneous=True); lhs = -ev(sp.diff(L, a)).diff(t) - ev(sp.diff(L, b)).diff(x) + ev(sp.diff(L, c)).diff(t, 2) + ev(sp.diff(L, d)).diff(t, x) + ev(sp.diff(L, g_)).diff(x, 2)
    TH, NN = ev(th), ev(Nj); nt, nx = -NN * tau.diff(t) * -1, -NN * tau.diff(x); nd = nt * TH.diff(t) + nx * TH.diff(x); Vt, Vx = NN * (-TH.diff(t) + nt * nd), NN * (TH.diff(x) + nx * nd); rhs = Vt.diff(t) + Vx.diff(x); pt = {t: sp.Rational(1, 3), x: sp.Rational(-2, 9)}; l, r = (sp.N(q.subs(pt), 30) for q in (lhs, rhs)); ok("C7", abs(l - r) < 1e-20 * abs(r), "clock varied: -theta^2/2 gives div (N D theta), at a point of a bent clock %s against %s: so the clock's equation has the coefficient lam everywhere, and it cannot change sign" % (sp.N(l, 8), sp.N(r, 8)))


def grown(job):
    """the cold body of a group or a heavy cluster as GWP9's program leaves it (NEAR, history 0.4): radius, charge, state, depth"""
    foot, kind = job; big = os.path.join(HERE, "..", "..", "_external_data", "rfm3"); os.makedirs(big, exist_ok=True); p = "%s/%s_%s.npz" % (big, foot, kind)
    if not os.path.exists(p):
        sys.path.insert(0, os.path.join(HERE, "..", "GWP9_switch_that_follows_the_depth")); keep, sys.argv = sys.argv, ["x"]; import gwp9s_lib as S9; sys.argv = keep; S9.cluster(kind, foot, .4, {"canonical": .577, "alt": .5}[foot]); r, m = S9.W7.W5.LAST["r"].copy(), S9.W7.W5.LAST["m"].copy(); X = S9.NEW[0]; np.savez(p, r=r, m=m, f=S9.arr(X, "cf_now", len(r)), y=S9.arr(X, "y_now", len(r)))
    return job


def c7():
    from concurrent.futures import ProcessPoolExecutor
    clock(); big = 0.; tr = lambda u, r: np.concatenate([[0], np.cumsum(.5 * (u[1:] + u[:-1]) * np.diff(r))]); inn = lambda u, r: tr(u, r)[-1] - tr(u, r); mu0 = (OM - OB) * 3 * H0 ** 2 / (8 * math.pi * G0)
    kaps = {}
    for zz, Mb in ((0., 1e15), (1., 3e14), (2., 1e14), (3., 3e13), (5., 1e13), (7., 3e12)):
        D0 = DT0 * EH(zz); E1 = min(D0 / (1 - D0) if D0 < 1 else 1e9, 30.); k1 = E1 * FOOT["alt"] ** 2 / (4 * math.pi * G0) * D0 * OM * (1 + zz) ** 3 / (2 * EH(zz) ** 2) / (mu0 * (1 + zz) ** 3) / CL ** 2; sh = mu0 * (1 + zz) ** 3 / (Mb * MSUN) * 4 * math.pi / 3 * (G0 * Mb * MSUN / (FOOT["canonical"] * D0)) ** 1.5; kaps[zz] = k1 * sh; big = max(big, k1 * sh)
        note("kap at redshift %g: at most %.1e of c^2 times the share of space above the threshold, itself at most %.3f if all cold charge sat in calm bodies of %.0e Msun: %.1e" % (zz, k1, sh, Mb, k1 * sh))
    def sizes(f_, nm, r, g, fc, D, y, rho, sc):
        """g: whole pull; fc: state; D: flux over a0; y: potential; rho: cold charge; sc: speed that sets the pools"""
        nonlocal big; a0 = FOOT[f_]; E = push(D, DT0); W = a0 ** 2 / (4 * math.pi * G0) * energy(D, DT0); k = rho > 1e-3 * np.max(rho * r * r) / (r * r); p = D * a0; ka = kaps[0.]
        weight = float(np.max(((W + y * fc * rho) / (rho * CL ** 2))[k])) + 1.5 * sc ** 2 / CL ** 2 + ka; slip = float(np.max(np.abs(r * inn(2 * p * a0 * E / CL ** 2 / r, r) / g))); fl = p / (4 * math.pi * G0); ze = tr(y * r * r, r) / r ** 2; gc = G0 * tr(4 * math.pi * r * r * rho, r) / r ** 2; dW = (E > 0) * k1_ * CL ** 2; xi = tr((dW + ka * CL ** 2) * r * r, r) / r ** 2; mom, un = 0., []
        for V in (3e5, 1e6, 3e6):
            j = rho * V; c2 = CL ** 2; Tm = (fc * y + ka * c2) * j + V * a0 * E * fl + 3 * H0 * mu0 * ze + 3 * H0 * ka * c2 * gc / (4 * math.pi * G0) + 3 * H0 * mu0 * xi; mom = max(mom, float(np.max((Tm / (j * c2))[k])))
            s = V * (np.gradient(fc * y * rho, r) - np.gradient(r * r * fl * a0 * E, r) / r ** 2); x = (tr(s * r ** 3, r) / r ** 2 + r * inn(s, r)) / 3; un.append(float(np.max(np.abs(x))) * 8 * math.pi * G0 / (LAM * c2 * c2) / (3 * H0))           # dipole: theta/(3H) of a body that moves as a whole
        gr = 8 * math.pi * G0 / (LAM * CL ** 4) * float(np.max(np.abs(inn(fc * y * rho * 2 * H0 * r, r)))) / (3 * H0); note("%s, %s: push, field, pools and kap against the charge's own weight %.1e; light against motion %.1e of the pull; the clock's extra momentum over the charge's %.1e, each at the worst place; deepest push %.1e of c^2" % (f_, nm, weight, slip, mom, float(y.max()) / CL ** 2))
        note("    no vote: theta uneven by %s for a body that moves at 300, 1000, 3000 km/s, by %.0e for one that grows by e^2 in a Hubble time" % (", ".join("%.0e" % u for u in un), gr)); big = max(big, weight, slip, mom)
    k1_ = Y0 * FOOT["alt"] ** 2 / (4 * math.pi * G0) * DT0 * OM / 2 / mu0 / CL ** 2
    with ProcessPoolExecutor(4) as ex: list(ex.map(grown, [(f_, k) for f_ in FOOT for k in ("group1", "clash")]))
    for f_, a0 in FOOT.items():
        sc = VST[f_] / math.sqrt(2)
        for M in (1e11, 3e11):
            ah = 8 * (M / 1e11) ** .3 / (1 + math.sqrt(2)) * KPC; GM = G0 * M * MSUN; r = np.geomspace(.3 * KPC, 3000 * KPC, 40001); gb = GM / (r + ah) ** 2; g = .5 * gb * (1 + np.sqrt(1 + 4 * a0 / gb)); D = (g - gb) / a0; pl = g < Y0 * a0; D = np.where(pl, DT0 + EPS * DT0, D); Mq = D * a0 * r * r / G0; e_ = Mq > 60 * M * MSUN; Mq = np.minimum(Mq, 60 * M * MSUN); D = G0 * Mq / (a0 * r * r); g = gb + G0 * Mq / r ** 2; E = np.where(e_, 0., g / a0); y = inn(a0 * E, r); rho = np.maximum(np.gradient(Mq, r) / (4 * math.pi * r * r), 1e-40); sizes(f_, "settled halo round %.0e Msun, 60 times as much cold" % M, r, g, np.ones_like(r), np.where(e_, 0., np.minimum(D, (E / (1 + E)) + EPS * E)), y, rho, sc)
        for nm, M, c in (("group, NFW, 1e14 Msun", 1e14, 5.), ("heavy cluster, NFW, 1.5e15 Msun", 1.5e15, 4.)):
            R2 = (M * MSUN * G0 / (100 * H0 ** 2)) ** (1 / 3.); rs = R2 / c; r = np.geomspace(1e-3 * rs, 30 * rs, 8001); x = r / rs; mc = np.log1p(x) - x / (1 + x); M_ = M * MSUN * mc / (math.log1p(c) - c / (1 + c)); rho = np.gradient(M_, r) / (4 * math.pi * r * r); g = G0 * M_ / r ** 2; q = inn(rho * g, r) / rho; q = np.maximum(q, 1e-6 * q.max()); want = 1 / (1 + (q / (VST[f_] * {"canonical": .577, "alt": .5}[f_]) ** 2) ** 4)
            depth = lambda fc: (lambda D: (D, inn(a0 * push(D, DT0), r)))(G0 * tr(4 * math.pi * r * r * fc * rho, r) / (a0 * r * r)); D, y = depth(want); note("%s, %s: if every charge took the state the switch asks for, without paying: flux up to %.1f a0, push up to %.0f times the pull, depth %.1e of c^2, %.0f times what its motion can pay (not a state the switch gives; no vote)" % (f_, nm, D.max(), float(np.max(want * push(D, DT0) * a0 / g)), y.max() / CL ** 2, float((y / (1.5 * q))[r > .01 * rs].max())))
            fc = 1e-3 * want
            for it in range(6000): D, y = depth(fc); fc = np.minimum(fc * np.exp(np.clip(.1 * (1 - y / (1.5 * q)), -.3, .1)), want)          # calm as far as the switch asks and own motion pays: y at most 3 q/2 where charge is calm
            k = fc > .02 * want; sizes(f_, nm + ", isotropic, states as the switch gives them, paid from own motion (calm share %.2f, largest flux %.2f, depth over 3q/2 at most %.2f where calm)" % (float((fc * rho * r ** 3).sum() / (rho * r ** 3).sum()), D.max(), float((y / (1.5 * q))[k].max())), r, g, fc, D, y, rho, sc)
        for kind in ("group1", "clash"):
            d = np.load(os.path.join(HERE, "..", "..", "_external_data", "rfm3", "%s_%s.npz" % (f_, kind))); o = np.argsort(d["r"]); R, m, fs, ys = (d[k][o] for k in ("r", "m", "f", "y")); r = np.geomspace(5, .9 * R.max(), 400); Mr, Mf = (np.interp(r, R, np.cumsum(q)) * MSUN for q in (m, fs * m)); ker = lambda u: np.convolve(np.pad(u, 6, mode="edge"), np.ones(13) / 13, "valid"); lr = np.log(r); rho = np.maximum(ker(np.gradient(Mr, lr)), 1e-6 * Mr) / (4 * math.pi * (r * KPC) ** 3); fc = np.clip(ker(np.gradient(Mf, lr)) / np.maximum(ker(np.gradient(Mr, lr)), 1e-6 * Mr), 0, 1); y = np.interp(r, R, ker(ys) if len(ys) > 13 else ys) * 1e6; sizes(f_, {"group1": "GWP9's own group", "clash": "GWP9's own heavy cluster"}[kind] + " (calm share %.2f)" % (float((fs * m).sum() / m.sum())), r * KPC, G0 * Mr / (r * KPC) ** 2, fc, G0 * Mf / (r * KPC) ** 2 / a0, y, rho, sc)
    ok("C7", big < 1e-4, "largest of them %.1e (1e-4 allowed); no term of the push holds theta (read off the page's action)" % big)


def c8():
    h, ns = .674, .965; Gam = OM * h; k = np.geomspace(1e-5, 1e3, 20001); q = k / Gam; T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = k ** ns * T ** 2; x = 8 * k; w = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; I = lambda u: float(np.sum(.5 * (u[1:] + u[:-1]) * np.diff(k))); P *= .81 ** 2 / I(P * w ** 2 * k ** 2 / (2 * math.pi ** 2)); g0 = 1.5 * OM * H0 ** 2 * math.sqrt(I(P) / (2 * math.pi ** 2)) * 3.0856776e22 / h
    def grow(lam):
        """delta'' + 2 H delta' = 4 pi G rho delta with H^2 (1 + 3 lam/2) = usual; from recombination, growing start; Runge-Kutta in ln a"""
        f = 1 + 1.5 * lam; e2 = lambda a: (OM / a ** 3 + 1 - OM) / f; dl = lambda a: -1.5 * OM / a ** 3 / f / e2(a); n = 20000; L0 = math.log(1 / 1091.); hh = -L0 / n; y = np.array([1., (-.5 + math.sqrt(.25 + 6 * f)) / 2]); out = [(L0, 1.)]; F = lambda l, y: np.array([y[1], -(2 + dl(math.exp(l))) * y[1] + 1.5 * OM / math.exp(3 * l) / e2(math.exp(l)) * y[0]])
        for i in range(n): l = L0 + i * hh; k1 = F(l, y); k2 = F(l + hh / 2, y + hh / 2 * k1); k3 = F(l + hh / 2, y + hh / 2 * k2); k4 = F(l + hh, y + hh * k3); y = y + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append((l + hh, y[0]))
        return np.array(out)
    G_ = grow(0.); a = np.exp(G_[:, 0]); D = G_[:, 1] / G_[-1, 1]; E = np.sqrt(OM / a ** 3 + 1 - OM)
    for f, A in FOOT.items(): ra = g0 * D / a ** 2 / (DT0 * E * A); i = int(np.argmax(ra)); ok("C8", ra[i] < 1, "%s: rms pull of the linear universe over the threshold D0 a0: largest since recombination %.2f, at redshift %.1f; at redshift 1000 %.1e: nothing is pushed" % (f, ra[i], 1 / a[i] - 1, np.interp(1 / 1001., a, ra)))
    e = [grow(l)[-1, 1] / G_[-1, 1] - 1 for l in (.001, .01, .1)]; ok("C8", abs(e[0]) < .01, "growth from recombination to today against ordinary cold matter: %+.2f per cent at lam 0.001 (1 allowed); %+.0f at 0.01, %+.0f at 0.1" % tuple(100 * v for v in e))


def c9(price=1, tag=""):
    """(a), (b) flat space, one direction, the clock at rest, a stream of density r_ (charge 1), state f, mass M, momentum p, at any speed; Sf: rate at which meetings change f; the energy sqrt(M^2 + p^2) pays price y per state, p is kept"""
    t, x = sp.symbols("t x"); y, P, Q, ze, xi, r_, f, M, p, Sf = (sp.Function(k)(t, x) for k in ("y", "P", "Q", "zeta", "xi", "r_", "f", "M", "p", "Sf")); nu, mu, kp = (sp.Function(k)(t) for k in ("nu", "mu", "kap")); WP, WM = sp.symbols("W_P W_mu"); en = sp.sqrt(M ** 2 + p ** 2); v = p / en
    ddt = {f.diff(t): -v * f.diff(x) + Sf, p.diff(t): -v * p.diff(x) - f * y.diff(x), r_.diff(t): -sp.diff(r_ * v, x)}; den = en * r_                                                 # what the streams do; M follows from the price
    dM = sp.solve(sp.Eq(sp.diff(en, t).subs(M.diff(t), sp.Symbol("Mt")).subs(ddt).doit() + v * sp.diff(en, x) + v * f * y.diff(x) + price * y * Sf, 0), sp.Symbol("Mt"))[0]; ddt[M.diff(t)] = dM
    def rate(q):  # time derivative of q(streams) with the streams' equations put in
        return sp.diff(q, t).subs(ddt).doit()
    # field side: W_t = y_x P_t + W_mu mu_t; energy density of the push W - d_x(P y + kap Q) (from the lapse, with y's and kap's equations put in)
    Pt, Qt = (sp.Function(k)(t, x) for k in ("Pt", "Qt")); Tdot = rate(den) + sp.diff(r_ * p, x) + y.diff(x) * Pt + WM * mu.diff(t) - sp.diff(Pt * y + P * y.diff(t) + kp.diff(t) * Q + kp * Qt, x)
    Tdot = Tdot.doit().subs({Pt.diff(x): nu.diff(t) - rate(f * r_), Qt.diff(x): mu.diff(t) - rate(r_)}).doit(); clk = sp.diff((f * y + kp) * r_ * v + P * y.diff(t) + kp.diff(t) * Q + nu.diff(t) * ze + mu.diff(t) * xi, x); left = sp.simplify((Tdot + clk).doit().subs({ze.diff(x): y, xi.diff(x): kp - WM}).doit())
    ok("C9", zero(left), tag + "(a) energy balance of the metric's equation + the clock's equation = %s: they agree exactly if every change of state is paid at its depth y, at any speed, with states changing at any rate" % (left if left != 0 else 0)); mo = sp.simplify((rate(r_ * p) + sp.diff(r_ * p * v, x) + r_ * f * y.diff(x)).doit())
    ok("C9", zero(mo), tag + "(a) momentum: only the push moves it, and f rho dy/dx = d(nu y - W)/dx is a stress of the field, so the sum is kept") if not tag else None
    if not tag: note("(b) y's equation reads -dP/dx + nu = f rho on each slice, with no rate in it: its rate of change only says how P and nu follow (used in (a)); nothing asks f rho to be kept. Charge itself is kept by the streams, and kap's equation needs it")
    z = np.random.default_rng(8); G_, a0 = 4.30091e-6, 2888.; gx, gw = np.polynomial.legendre.leggauss(24)                                    # kpc, km/s, Msun
    def parts(R, q, D0):
        """points and weights between shells, cut where the push sets in and where it reaches the law"""
        cut = [D0] + ([D0 + EPS * D0 / (1 - D0)] if D0 < 1 else []); X, Wt, Dv = [], [], []; Qc = np.cumsum(q)
        for i in range(len(R)):
            a, b = R[i], (R[i + 1] if i + 1 < len(R) else max(1.0000001 * R[i], math.sqrt(G_ * Qc[i] / (a0 * D0)))); s = sorted({a, b} | {c for c in (math.sqrt(G_ * Qc[i] / (a0 * d)) for d in cut) if a < c < b})
            for l, h in zip(s[:-1], s[1:]): u = math.log(h / l) / 2; xx = l * np.exp(u * (1 + gx)); X.append(xx); Wt.append(gw * u * xx); Dv.append(G_ * Qc[i] / (a0 * xx * xx))
        return np.concatenate(X), np.concatenate(Wt), np.concatenate(Dv)
    def total(R, q, D0): o = np.argsort(R); X, Wt, Dv = parts(R[o], q[o], D0); return a0 * a0 / G_ * float((Wt * X * X * energy(Dv, D0)).sum())
    def depth(R, q, D0, Ri): o = np.argsort(R); X, Wt, Dv = parts(R[o], q[o], D0); k = X > Ri; return a0 * float((Wt * push(Dv, D0))[k].sum())
    worst, wm, deep = 0., 0., []; far = lambda w, v: max(w, v) if np.isfinite(v) else math.inf
    for D0, Mc in ((DT0, 3e12), (.45, 4e12), (1.4, 1.5e13)):
        R = np.sort(60 * z.random(200) ** (1 / 3.) + 1); m = np.full(200, Mc / 200); f0 = z.random(200)
        for i in z.integers(5, 195, 12):
            h = 1e-3; q1, q2 = f0 * m, f0 * m; q1[i], q2[i] = (f0[i] + h) * m[i], (f0[i] - h) * m[i]; dW = (total(R, q1, D0) - total(R, q2, D0)) / (2 * h); yy = .5 * (depth(R, q1, D0, R[i]) + depth(R, q2, D0, R[i])); worst = far(worst, abs(dW / (m[i] * yy) - float(price))); deep.append(math.sqrt(yy))
            h = 1e-6 * R[i]; R1, R2 = R.copy(), R.copy(); R1[i] += h; R2[i] -= h; dW = (total(R1, f0 * m, D0) - total(R2, f0 * m, D0)) / (2 * h); Q_ = float((f0 * m)[:i].sum()); own = f0[i] * m[i]; dy = -a0 * float(push(G_ * (Q_ + own * (np.arange(4000) + .5) / 4000) / (a0 * R[i] ** 2), D0).mean()); wm = far(wm, abs(dW / own - dy) / max(abs(dy), 1e-3 * a0))
    ok("C9", worst < 1e-5, tag + "(c) 200 shells with random states, D0 = 0.074, 0.45, 1.4: the field's energy changes by m y df, paid at %g of its price: apart by %.1e (1e-5 allowed); depths (%.0f to %.0f km/s)^2" % (price, worst, min(deep), max(deep))); ok("C9", wm < 1e-5, tag + "(c) and by m f (dy/dr) dR when a shell moves, dy/dr the mean across it: apart by %.1e of it (of 0.001 a0 where the push is less)" % wm)


if __name__ == "__main__":
    if "MUTATE" in sys.argv:
        got = []
        for nm, fn in (("push's potential with the wrong sign in the stream action", lambda: c1(sgn=-1, tag="[sign] ")), ("field's energy with the wrong sign", lambda: c1(wsgn=-1, tag="[energy] ")), ("changes of state at half price", lambda: c9(price=sp.Rational(1, 2), tag="[half price] "))):
            bad.clear(); fn(); got.append(bool(bad)); LG.append("%s: %s" % (nm, "refused" if bad else "NOT REFUSED")); print(LG[-1])
        s = "all refused, exit 1" if all(got) else "NOT REFUSED"; print(s); open(HERE + "/rfm3_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if all(got) else 0)
    only = [a for a in sys.argv[1:] if a.startswith("c")]
    for nm, c in (("c1", c1), ("c2", c2), ("c3", c3), ("c4", c4), ("c5", c5), ("c6", c6), ("c7", c7), ("c8", c8), ("c9", c9)):
        if not only or nm in only: c()
    LG.append("ALL PASS: the program's part of THE FORM HOLDS TOGETHER" if not bad else "FAILS: " + ", ".join(bad)); print(LG[-1])
    if not only: open(HERE + "/rfm3.out", "w").write("\n".join(LG + [END]) + "\n")
    sys.exit(1 if bad else 0)
