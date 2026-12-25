#!/usr/bin/env python3
"""CCT1, H5 (FROZEN_CRITERIA.md 3e8d444f62): expansion, gravity waves and small ripples with the push off, lam = 0.001, with and without c_a.
  python3 -B cct1_universe.py -> cct1_universe.out
Metric N = 1 + A cos kz, N_z = d_z(B cos kz), h_ij = a^2 exp(2 Z cos kz); cold matter moved by X sin kz. The second-order action from the exact one by computer algebra; A and B have no motion and are solved for.
c = 1, lengths in Mpc. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings do not enter."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, sympy as sp, warnings; warnings.filterwarnings('ignore', message='.*encountered in matmul'); from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
H0 = 67.4 / 299792.458; OM = .315; LAM = 1e-3
def build():
    t, z, e, ca, lam, R0, La = sp.symbols("t z e ca lam R0 La"); k = sp.Symbol("k", positive=True); a = sp.Function("a")(t); A, B, Z, X = [sp.Function(n)(t) for n in "ABZX"]; c, s = sp.cos(k * z), sp.sin(k * z); H = sp.diff(a, t) / a          # R0 = 8 pi G rho a^3; action times 16 pi G
    N, ze, be, D = 1 + e * A * c, e * Z * c, e * B * c, e * X * s; d = lambda f: sp.diff(f, z); em = sp.exp(-2 * ze) / a ** 2; Kz = H + sp.diff(ze, t) - em * (d(d(be)) - d(ze) * d(be)); Kx = H + sp.diff(ze, t) - em * d(ze) * d(be)
    vol = a ** 3 * sp.exp(3 * ze); grav = vol * (N * (-em * (4 * d(d(ze)) + 2 * d(ze) ** 2) - 2 * La) + (Kz ** 2 + 2 * Kx ** 2 - (1 + lam) * (Kz + 2 * Kx) ** 2) / N + ca * em * d(N) ** 2 / N)
    zz = z + D; at = lambda f: f.subs(z, zz); v2 = a ** 2 * sp.exp(2 * at(ze)) * (sp.diff(D, t) + at(em * d(be))) ** 2; dust = -2 * R0 * sp.sqrt(at(N) ** 2 - v2)
    order = lambda L, n: sp.expand((sp.diff(L, e, n) / sp.factorial(n)).subs(e, 0).doit()); mean = lambda L: sp.simplify(sp.integrate(sp.expand(sp.expand_trig(L)), (z, 0, 2 * sp.pi / k)) * k / (2 * sp.pi))
    # background: vary a uniform N and a
    n = sp.Symbol("n"); bg = lambda N_: a ** 3 * (-2 * La * N_ + (3 - 9 * (1 + lam)) * H ** 2 / N_) - 2 * R0 * N_; fr = sp.solve(sp.diff(bg(n), n).subs(n, 1), R0)[0]
    L2 = mean(order(grav, 2) + order(dust, 2)); el = lambda q: sp.expand(sp.diff(L2, q) - sp.diff(sp.diff(L2, sp.diff(q, t)), t)); return dict(t=t, k=k, ca=ca, lam=lam, R0=R0, La=La, a=a, A=A, B=B, Z=Z, X=X, L2=L2, fr=fr, eq=[el(q) for q in (A, B, Z, X)])
S = build(); t, a = S["t"], S["a"]; h1, h2, h3, a_ = sp.symbols("h1 h2 h3 a_"); names = "A B Z X".split(); J = sp.symbols("A0 A1 B0 B1 Z0 Z1 Z2 X0 X1 X2")
def plain(q):
    for f, v in ((S["Z"], J[4:7]), (S["X"], J[7:10]), (S["A"], (J[0], J[1], 0)), (S["B"], (J[2], J[3], 0))):
        for n in (2, 1, 0): q = q.subs(sp.diff(f, t, n) if n else f, v[n])
    for n, v in ((3, h3), (2, h2), (1, h1)): q = q.subs(sp.diff(a, t, n), v)
    return sp.expand(q.subs(a, a_))
EQ = [plain(q) for q in S["eq"]]; ARG = [S["k"], S["ca"], S["lam"], S["R0"], S["La"], a_, h1, h2, h3]; COEF = sp.lambdify(ARG, sp.Matrix(4, 10, lambda i, j: EQ[i].coeff(J[j])), "numpy")
def back(lam, x):
    """a, a', a'', a''' at ln a = x; H0 and Om fixed"""
    a0 = np.exp(x); f = 1 + 1.5 * lam; R = 3 * H0 ** 2 * f * OM; L = 3 * H0 ** 2 * f * (1 - OM); H = H0 * np.sqrt(OM / a0 ** 3 + 1 - OM); dH = -1.5 * H0 ** 2 * OM / a0 ** 3; ddH = 4.5 * H0 ** 2 * OM / a0 ** 3 * H; return R, L, a0, a0 * H, a0 * (dH + H * H), a0 * (ddH + 3 * H * dH + H ** 3), H
def system(lam, ca, k, x):
    """d(Z, Zt, X, Xt)/dt = M; A and B from their own equations, and their rates by an imaginary step, exact to rounding"""
    def AB(x_):
        R, L, a0, d1, d2, d3, H = back(lam, x_); C = COEF(k, ca, lam, R, L, a0, d1, d2, d3); return np.linalg.solve(C[:2][:, [0, 2]], -C[:2][:, [4, 5, 7, 8]]), C, H, C[:2]
    E0, C, H, top = AB(x); dE = AB(x + 1e-30j)[0].imag / 1e-30 * H; assert np.abs(top[:, [1, 3, 6, 9]]).max() == 0          # A's and B's equations hold no rate of A, B and no acceleration
    # A1 = dE.y + E0.(Zt, Ztt, Xt, Xtt)
    lo = C[2:]; Y = np.zeros((2, 4)); acc = lo[:, [6, 9]].copy(); Y += lo[:, [0, 2]] @ E0; Y[:, [0, 1, 2, 3]] += lo[:, [4, 5, 7, 8]]; r = lo[:, [1, 3]]; Y += r @ dE; Y[:, 1] += r @ E0[:, 0]; Y[:, 3] += r @ E0[:, 2]; acc[:, 0] += r @ E0[:, 1]; acc[:, 1] += r @ E0[:, 3]
    M = np.zeros((4, 4)); M[0, 1] = M[2, 3] = 1; q = np.linalg.solve(acc, -Y); M[1], M[3] = q; return M, H, E0
def W(lam, ca, k, x):
    """the four equations in x = ln a for (Z, Z', X, X'), ' = d/dx"""
    M, H, _ = system(lam, ca, k, x); D = np.array([1, H, 1, H]); dl = (-1.5 * H0 ** 2 * OM * np.exp(-3 * x)) / H ** 2; return M * D[None] / H / D[:, None] - np.diag([0, dl, 0, dl])
NODE = np.cos(np.pi * np.arange(61) / 60)[::-1]
def grow(lam, ca, k, z0=1000.):
    """the slow growing ripple without the clock's fast ringing: (Z, Z') = S (X, X') with S' + S(Wss + Wsf S) = Wff S + Wfs, solved by repetition (each round gains (H/omega)^2); then two smooth equations"""
    from scipy.interpolate import BarycentricInterpolator, CubicSpline
    x0 = -np.log(1 + z0); xs = x0 * (1 - (NODE + 1) / 2) + .0 * (NODE + 1) / 2; w = np.array([W(lam, ca, k, q) for q in xs]); F, G, P_, Q_ = w[:, :2, :2], w[:, :2, 2:], w[:, 2:, 2:], w[:, 2:, :2]; Fi = np.linalg.inv(F); S = -Fi @ G; n = len(NODE)
    c = np.ones(n); c[[0, -1]] = 2; c *= (-1.) ** np.arange(n); dX = xs[:, None] - xs[None]; Dm = np.outer(c, 1 / c) / (dX + np.eye(n)); Dm -= np.diag(Dm.sum(1)); last = np.inf
    for it in range(40):
        new = Fi @ (np.einsum("ij,jkl->ikl", Dm, S) + S @ (P_ + Q_ @ S) - G); step = np.abs(Q_ @ (new - S)).max()          # what the change does to the growth rate
        if step >= last: break
        S, last = new, step
        if step < 1e-14: break
    R = P_ + Q_ @ S; sp_ = BarycentricInterpolator(xs, R.reshape(n, 4)); v, V = np.linalg.eig(R[0]); y = V[:, np.argmax(v.real)].real; s = solve_ivp(lambda x, y: sp_(x).reshape(2, 2) @ y, (x0, 0), y, method="DOP853", rtol=1e-12, atol=1e-14 * abs(y[0])); d = lambda y, S: -k * y[0] - 3 * (S[0] @ y); grow.left = max(grow.left, last if np.isfinite(last) else 0); return d(s.y[:, -1], S[-1]) / d(s.y[:, 0], S[0])
grow.left = 0.
def newton(lam):
    f = lambda x, y: [y[1], -(2 + (-1.5 * OM * np.exp(-3 * x)) / (OM * np.exp(-3 * x) + 1 - OM)) * y[1] + 1.5 * (1 + 1.5 * lam) * OM * np.exp(-3 * x) / (OM * np.exp(-3 * x) + 1 - OM) * y[0]]; p = (-1 + np.sqrt(1 + 24 * (1 + 1.5 * lam))) / 4; s = solve_ivp(f, (-np.log(1001.), 0), [1, p], rtol=1e-11, atol=1e-13); return s.y[0, -1]

if __name__ == "__main__":
    say("CCT1, H5: the universe with the term"); H = sp.Symbol("H"); fr = sp.simplify(S["fr"].subs(sp.diff(a, t), H * a)); ok("H5(b) expansion", S["ca"] not in fr.free_symbols and sp.simplify(fr - a ** 3 * (3 * H ** 2 * (1 + 3 * S["lam"] / 2) - S["La"])) == 0, "3 H^2 (1 + 3 lam/2) = 8 pi G rho + Lambda; no c_a: N is even in space")
    say("H5(a) gravity waves: a cross-free ripple of h leaves N even and theta as it was, so neither term acts; in cct1_patch the full action has two with omega = k")
    n0, n1 = newton(0.), newton(LAM); say("\ngrowth of the slow ripple from z = 1000 to 0. Cold matter in the slow limit: %.4f; the same with lam = 0.001: %.4f (%+.2f per cent, RFM3's C8)" % (n0, n1, 100 * (n1 / n0 - 1)))
    say("  length/Mpc   c_a = 1e-4    1e-5          1e-6          c_a -> 0      slope between the first two and the last two    so 1e-9 changes it by"); worst, lin, grow.left = 0, 0, 0.; C3 = (1e-4, 1e-5, 1e-6)
    for Lw in (1, 10, 100, 1000):
        g = [grow(LAM, c, 2 * np.pi / Lw) for c in C3]; s1, s2 = [(g[i] - g[i + 1]) / (C3[i] - C3[i + 1]) for i in (0, 1)]; g0 = g[2] - s2 * C3[2]; worst = max(worst, max(abs(s1), abs(s2)) * 1e-9 / abs(g0)); lin = max(lin, abs(g0 / n1 - 1) if Lw <= 10 else 0); say("  %-11g  %-12.6f  %-12.6f  %-12.6f  %-12.6f  %-10.3g %-10.3g (over the growth: %.3g, %.3g)     %.0e" % (Lw, *g, g0, s1, s2, s1 / g0, s2 / g0, abs(s2) * 1e-9 / abs(g0)))
    ok("the repetition has settled", grow.left < 1e-6, "the last round moves the growth rate by %.0e or less" % grow.left); ok("known answer: short ripples, c_a -> 0", lin < 1e-3, "the slow limit with lam to %.1e" % lin); ok("H5(c) growth", worst < 1e-3, "c_a = 1e-9 changes it by at most %.1e (1e-3 allowed)" % worst)
    say("\nthe clock's own wave in the expanding universe, c_a = 1e-9: the other two of the four motions, at each time"); fast = []; k_ = [2 * np.pi / L for L in (1, 10, 100, 1000, 10000)]
    for k in k_:
        row = []
        for z_ in (1000, 100, 10, 1, 0): M, H, _ = system(LAM, 1e-9, k, -np.log(1 + z_)); v = sorted(np.linalg.eigvals(M), key=abs)[2:]; row.append((max(abs(q.imag) for q in v) / H, max(q.real for q in v) / H)); fast.append(row[-1])
        say("  %-6g Mpc: omega/H %s; rate of growth/H %s" % (2 * np.pi / k, " ".join("%.2g" % q[0] for q in row), " ".join("%+.2f" % q[1] for q in row)))
    # a wave set going by hand, followed in full, where the program can follow it
    def follow(ca, Lw):
        k = 2 * np.pi / Lw; x0 = -np.log(1001.); M, H, _ = system(LAM, ca, k, x0); D = np.array([1, H, 1, H]); v, V = np.linalg.eig(M * D[None] / H / D[:, None]); i = np.argmax(abs(v.imag)); y = V[:, i].real
        def f(x, y): M, H, _ = system(LAM, ca, k, x); D = np.array([1, H, 1, H]); dl = (-1.5 * H0 ** 2 * OM * np.exp(-3 * x)) / H ** 2; return (M @ (D * y)) / H / D - np.array([0, dl, 0, dl]) * y
        s = solve_ivp(f, (x0, 0), y, method="DOP853", rtol=1e-9, atol=1e-14); z_ = np.abs(s.y[0]); n = len(z_); return z_[: n // 20 + 2].max(), z_[-(n // 20 + 2):].max(), abs(-k * s.y[2, -1] - 3 * s.y[0, -1])
    say("  a wave of the clock set going at z = 1000 and followed to today (size of Z then, now):"); r = [(c, L, follow(c, L)) for c, L in ((1e-3, 100), (1e-3, 1000), (1e-4, 1000), (1e-5, 1000))]
    for c, L, q in r: say("    c_a = %g, %g Mpc: %.2e -> %.2e" % (c, L, q[0], q[1]))
    ok("H5(c) nothing else grows", all(q[2][1] <= q[2][0] for q in r) and max(q[1] for q in fast) < 2, "the clock's wave rings at every time and length and dies down as space grows")
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: CCT1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED."); open(os.path.join(HERE, "cct1_universe.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
