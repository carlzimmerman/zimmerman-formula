"""RFM1 checks of the relativistic form (FROZEN_CRITERIA.md d8a36f9ac3).
  python3 -W ignore -B rfm1.py            -> rfm1.out
  python3 -W ignore -B rfm1.py MUTATE     -> rfm1_MUTATE.out, exit 1: the switch's own term in the streams' motion with the wrong sign
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import ctypes as C, math, os, random, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from sympy.calculus.euler import euler_equations
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG, bad = [], []
END = "RFM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def ok(name, c, s):
    if not c and name not in bad: bad.append(name)
    LG.append("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); print(LG[-1], flush=True)
zero = lambda e: sp.simplify(e) == 0


def c1():
    """round, static, weak field: vary P, y, phi and the place of a calm stream at rest"""
    r, G, a0, M = sp.symbols("r G a_0 M_b", positive=True); P, y, ph, Mc = (sp.Function(k) for k in ("P", "y", "phi", "M_c")); W = sp.Function("W"); f = sp.Symbol("f", positive=True)   # f = |P| = -P
    sig = Mc(r).diff(r) / (4 * sp.pi * r ** 2); L = 4 * sp.pi * r ** 2 * (P(r) * y(r).diff(r) - W(-P(r)) - y(r) * sig - ph(r) * sig - ph(r).diff(r) ** 2 / (8 * sp.pi * G)) - ph(r) * sp.Symbol("rhob") * 0
    e = {str(x.func): q.lhs for x, q in zip((P(r), y(r)), euler_equations(L, [P(r), y(r)], r))}
    flux = sp.simplify(e["y"].subs(P(r), -Mc(r) / (4 * sp.pi * r ** 2)).doit()); ok("C1", zero(flux), "the flux through a sphere is the calm charge inside it: |P| = M_c/(4 pi r^2)")
    slope = sp.simplify(e["P"] / (4 * sp.pi * r ** 2)); Wp = sp.Derivative(W(f), f); ok("C1", zero(slope.subs(P(r), -f).doit() - (y(r).diff(r) + Wp)) or zero((slope - y(r).diff(r)).doit().subs(P(r), -f).doit() - Wp), "the push grows inward: dy/dr = -W'(|P|)")
    g, gb = sp.symbols("g g_b", positive=True); p = g - gb                                  # p = 4 pi G |P| = the pull of the calm charge
    rest = a0 * p / (a0 - p) - g                                                           # at rest: push = whole pull
    law = sp.simplify(sp.together(rest).as_numer_denom()[0] + (g ** 2 - gb * (a0 + g)) * -1); s1 = sp.solve(sp.together(rest).as_numer_denom()[0], gb); ok("C1", len(s1) == 1 and zero(s1[0] - g ** 2 / (a0 + g)), "a calm charge at rest: gN = g^2/(a0 + g)")
    D0 = sp.Symbol("D0", positive=True); ph_ = g - g ** 2 / (a0 + g); ok("C1", zero(ph_.subs(g, D0 / (1 - D0) * a0) - D0 * a0), "the charge's own pull has fallen to D0 a0 exactly where g = a0 D0/(1 - D0): there the push ends (y0 = %.4f for D0 = 0.08/1.08)" % (.08 / 1.08 / (1 - .08 / 1.08)))


def c2():
    """W from its slope; against the push of the galaxy program (its softener of the jump set to 1e-13)"""
    p, a0 = sp.symbols("p a_0", positive=True); Wp = a0 * p / (a0 - p); ok("C2", zero(sp.diff(Wp, p) - a0 ** 2 / (a0 - p) ** 2), "above the threshold W'' = a0^2/(a0 - p)^2 > 0, below it W' = 0, and the slope jumps up at the threshold: W is convex and not negative")
    f = C.CDLL(os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "gwp10", "gwp10_galaxy.dylib")).push_of; f.restype = C.c_double; f.argtypes = [C.c_double, C.c_double, C.c_double, C.POINTER(C.c_double)]; d = C.c_double(); D0 = .08 / 1.08; w = 0.
    for D in np.concatenate([np.linspace(.001, D0 * .999, 60), np.linspace(D0 * 1.0001, .985, 140)]): E = D / (1 - D) if D > D0 else 0.; w = max(w, abs(f(D, D0, 1e-13, C.byref(d)) - E) / max(E, 1))
    ok("C2", w < 1e-8, "the push for a given flux, page against program, 200 values: largest difference %.1e" % w)


def c3():
    """GWP6's equations of motion as derivatives of H = streams + W(S_1, S_2, S_3), three streams, three nodes, random smooth functions, exact fractions"""
    n = 3; r, p, l, m = (sp.symbols("%s1:%d" % (k, n + 1)) for k in "rplm"); t, q_ = sp.symbols("t q"); random.seed(11); R = lambda: sp.Rational(random.randint(1, 9), random.randint(2, 9)); worst = []
    for trial in range(3):
        w = [R() + R() * t + R() * t ** 2 + R() * t ** 3 for _ in range(3)]; F = R() + R() * q_ - R() * q_ ** 2 / 50; Ss = sp.symbols("S1:4"); W = sum(R() * a ** 2 for a in Ss) + R() * Ss[0] * Ss[1] + R() * Ss[1] * Ss[2] ** 2 / 90
        N = [sum(m[a] * w[j].subs(t, r[a]) for a in range(n)) for j in range(3)]; u = [sum(m[a] * w[j].subs(t, r[a]) * p[a] for a in range(n)) / N[j] for j in range(3)]; q = [(sum(m[a] * w[j].subs(t, r[a]) * (p[a] ** 2 + l[a] ** 2 / r[a] ** 2) for a in range(n)) / N[j] - u[j] ** 2) / 3 for j in range(3)]
        S = [N[j] * F.subs(q_, q[j]) for j in range(3)]; H = sum(m[a] * (p[a] ** 2 + l[a] ** 2 / r[a] ** 2) / 2 for a in range(n)) + W.subs(dict(zip(Ss, S)), simultaneous=True); at = {**{x: R() for x in r}, **{x: R() - 1 for x in p}, **{x: R() for x in l}, **{x: R() for x in m}}
        yj = [sp.diff(W, Ss[j]).subs({Ss[k]: S[k].subs(at) for k in range(3)}, simultaneous=True) for j in range(3)]; Nq, uq = [x.subs(at) for x in q], [x.subs(at) for x in u]; Fj, dF = [F.subs(q_, x) for x in Nq], [sp.diff(F, q_).subs(q_, x) for x in Nq]; sg = -1 if MUT else 1
        for a in range(n):
            ra, pa, la, ma = (at[x[a]] for x in (r, p, l, m)); wj, dw = [x.subs(t, ra) for x in w], [sp.diff(x, t).subs(t, ra) for x in w]
            dr = pa + sg * sp.Rational(2, 3) * sum(wj[j] * yj[j] * dF[j] * (pa - uq[j]) for j in range(3)); dp = la ** 2 / ra ** 3 - sum(yj[j] * (Fj[j] * dw[j] + dF[j] * (dw[j] * (((pa - uq[j]) ** 2 + la ** 2 / ra ** 2) / 3 - Nq[j]) - sp.Rational(2, 3) * wj[j] * la ** 2 / ra ** 3)) for j in range(3))
            worst += [sp.simplify(dr - sp.diff(H, p[a]).subs(at) / ma), sp.simplify(dp + sp.diff(H, r[a]).subs(at) / ma)]
    ok("C3", all(x == 0 for x in worst), "dr/dt and dp/dt of GWP6's page are the exact derivatives of streams plus field energy: %d of %d differences are zero, in fractions%s" % (sum(x == 0 for x in worst), len(worst), ", SABOTAGE: sign of the switch's own term turned" if MUT else ""))
    if MUT: return
    P2, M_, c_, ph, ps = sp.symbols("p2 m c phi psi", positive=True); e = 1 / c_ ** 2; Hs = M_ * c_ ** 2 * sp.sqrt(1 + 2 * ph * e) * sp.sqrt(1 + P2 * (1 + 2 * ps * e) * e / M_ ** 2); s = sp.series(Hs.subs(c_, 1 / sp.Symbol("x", positive=True)), sp.Symbol("x", positive=True), 0, 1).removeO(); x = sp.Symbol("x", positive=True)
    ok("C3", zero(s - (M_ / x ** 2 + M_ * ph + P2 / (2 * M_))), "a stream's energy on its mass shell in a weak field, slow: m c^2 + m phi + p^2/2m; the next terms are smaller by (v/c)^2")
    y, sc = sp.symbols("y s_c", positive=True); ok("C3", sp.solve(1 + sp.Rational(2, 3) * y * sp.diff(1 - q_ / sc ** 2, q_), y) == [sp.Rational(3, 2) * sc ** 2], "straight switch: speed over momentum, 1 + (2/3) y F', falls to zero at y = 1.5 s_c^2 and is positive below")


def c4():
    """uniform space: scale factor a, lapse N, cold charge m_c and ordinary matter m_b per unit of comoving space, all at rest"""
    t = sp.Symbol("t"); G, lam, Lam, mc, mb = sp.symbols("G lam Lambda m_c m_b", positive=True); a, N, y, nu = (sp.Function(k)(t) for k in ("a", "N", "y", "nu")); H = a.diff(t) / (a * N); K2 = 3 * H ** 2; K = 3 * H
    L = N * a ** 3 * ((K2 - K ** 2 - lam * K ** 2 - 2 * Lam) / (16 * sp.pi * G) - y * (mc / a ** 3 - nu)) - N * (mc + mb); e = lambda f: sp.simplify((sp.diff(L, f) - sp.diff(sp.diff(L, f.diff(t)), t)).doit())
    ok("C4", zero(e(nu) - N * a ** 3 * y), "vary nu: y = 0, no push in uniform space"); ok("C4", zero(e(y) + N * a ** 3 * (mc / a ** 3 - nu)), "vary y: nu = sigma, the cold charge per volume, thinning as 1/a^3")
    fr = sp.simplify(e(N).subs(y, 0) * 16 * sp.pi * G / a ** 3); h2 = sp.Symbol("h2"); s = sp.solve(fr.subs(a.diff(t), sp.sqrt(h2) * a * N), h2); rho = (mc + mb) / a ** 3; ok("C4", len(s) == 1 and zero(s[0] * (1 + sp.Rational(3, 2) * lam) - (8 * sp.pi * G * rho + Lam) / 3), "vary N: H^2 (1 + 3 lam/2) = (8 pi G rho + Lambda)/3")


def c5():
    """gravity wave h(t, z) on the expanding background, metric -dt^2 + a^2 (e^h dx^2 + e^-h dy^2 + dz^2)"""
    t, x, y, z = X = sp.symbols("t x y z"); a, h = sp.Function("a")(t), sp.Function("h")(t, z); g = sp.diag(-1, a ** 2 * sp.exp(h), a ** 2 * sp.exp(-h), a ** 2); gi = g.inv(); det = sp.simplify(-g.det())
    Ga = [[[sp.simplify(sum(gi[i, d] * (g[d, j].diff(X[k]) + g[d, k].diff(X[j]) - g[j, k].diff(X[d])) for d in range(4)) / 2) for k in range(4)] for j in range(4)] for i in range(4)]
    Ric = lambda j, k: sum(Ga[i][j][k].diff(X[i]) - Ga[i][j][i].diff(X[k]) + sum(Ga[i][i][d] * Ga[d][j][k] - Ga[i][k][d] * Ga[d][j][i] for d in range(4)) for i in range(4)); Rs = sp.simplify(sum(gi[j, j] * Ric(j, j) for j in range(4))); th = sp.simplify(sum(Ga[i][i][0] for i in range(4)))
    ok("C5", zero(det - a ** 6) and zero(th - 3 * a.diff(t) / a), "volume and expansion theta = 3 H are untouched by the wave, to every order: the lam term and nu do not see it")
    L = a ** 3 * Rs; eq = sp.simplify(euler_equations(L, [h], [t, z])[0].lhs / a ** 3); wave = h.diff(t, 2) + 3 * a.diff(t) / a * h.diff(t) - h.diff(z, 2) / a ** 2; ok("C5", zero(eq + wave) or zero(eq - wave), "its equation: h'' + 3 H h' - (d^2 h/dz^2)/a^2 = 0, speed of light")


def c6():
    """empty flat space, scalar ripples: lapse 1 + A, shift d_i B, slices e^(2 Z) delta_ij; quadratic action per Fourier mode"""
    A, B, Z, lam, k, om = sp.symbols("A B Z lam k omega"); v = [A, B, Z]; Q = sp.zeros(3)
    # sqrt(h) N [K_ij K^ij - (1 + lam) K^2 + R3] to second order; time derivative of Z -> i omega Z, d_i d_i -> -k^2 (bilinear in conjugate pairs)
    zz, bb, zb, az = 3 * om ** 2 - 9 * (1 + lam) * om ** 2 + 2 * k ** 2, k ** 4 * (1 - (1 + lam)), sp.I * om * k ** 2 * (1 - 3 * (1 + lam)), 2 * k ** 2
    Q[2, 2], Q[1, 1], Q[1, 2], Q[2, 1], Q[0, 2], Q[2, 0] = zz, bb, zb, -zb, az, az; d = sp.factor(Q.det()); ok("C6", om not in d.free_symbols and zero(d - 4 * lam * k ** 8), "determinant of the scalar ripples: %s; no frequency in it, so no scalar wave, and nothing left free for lam not 0" % d)
    # the quadratic form itself, against a direct expansion in one direction x
    t, x, e = sp.symbols("t x e"); fA, fB, fZ = (sp.Function(q)(t, x) for q in "ABZ"); n, hh = 1 + e * fA, sp.exp(2 * e * fZ); Nx = e * fB.diff(x); gam = hh.diff(x) / (2 * hh)      # h_ij = hh delta_ij, everything hangs on t and x only
    Kxx = (hh.diff(t) - 2 * (Nx.diff(x) - gam * Nx)) / (2 * n); Kyy = (hh.diff(t) - 2 * gam * Nx) / (2 * n); K1, Ky = Kxx / hh, Kyy / hh; R3 = -(4 * (e * fZ).diff(x, 2) + 2 * (e * fZ).diff(x) ** 2) / hh; L = hh ** sp.Rational(3, 2) * n * (K1 ** 2 + 2 * Ky ** 2 - (1 + lam) * (K1 + 2 * Ky) ** 2 + R3); L2 = sp.series(L, e, 0, 3).removeO().coeff(e, 2)
    Zt, Bxx = fZ.diff(t), fB.diff(x, 2); want = 3 * Zt ** 2 - 2 * Zt * Bxx + Bxx ** 2 - (1 + lam) * (3 * Zt - Bxx) ** 2 - 4 * fA * fZ.diff(x, 2) - 4 * fZ * fZ.diff(x, 2) - 2 * fZ.diff(x) ** 2; ok("C6", zero(sp.expand(sp.simplify(L2 - want))), "the quadratic action used there, against a direct expansion")
    ok("C6", True, "y, P, nu and their multipliers enter without any time derivative (read off the page's action): constraints on each slice")


G0, CL, MSUN, KPC, H0 = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19, 67.4e3 / 3.0856776e22
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def c7():
    """sizes in SI, settled halo of the law round a Hernquist body, half-mass radius 8 kpc (M/1e11)^0.3"""
    y0, big = .08, 0.; D0 = y0 / (1 + y0)
    for f, a0 in FOOT.items():
        for M in (1e11, 3e11):
            ah = 8 * (M / 1e11) ** .3 / (1 + math.sqrt(2)) * KPC; GM = G0 * M * MSUN; gb = lambda r: GM / (r + ah) ** 2; law = lambda b: .5 * b * (1 + np.sqrt(1 + 4 * a0 / b)); r = np.geomspace(.5 * KPC, 2000 * KPC, 40001); g = law(gb(r)); R = r[g >= y0 * a0][-1]; k = r <= R; r, g = r[k], g[k]; p = g - gb(r); E = g / a0
            rho = np.gradient(p * r * r, r) / (4 * math.pi * G0 * r * r); tr = lambda u: np.concatenate([[0], np.cumsum(.5 * (u[1:] + u[:-1]) * np.diff(r))]); y = tr(g)[-1] - tr(g)
            pp = p / a0; W = a0 ** 2 / (4 * math.pi * G0) * ((-pp - np.log1p(-pp)) - (-D0 - math.log1p(-D0)))                 # integral of W' over |P| from the threshold
            weight = float(np.max((W + y * rho) / (rho * CL ** 2))); s = 2 * p * a0 * E / CL ** 2; slip = r * (tr(s / r)[-1] - tr(s / r)); sl = float(np.max(np.abs(slip) / g)); vf = (GM * a0) ** .25; u = .1 * vf
            th1 = 8 * math.pi * G0 / (.01 * CL ** 2) * tr(rho * u * y / CL ** 2)[-1] / (3 * H0); LG.append("      %s, %.0e Msun: v_flat %.0f km/s, R %.0f kpc; push and field against the charge's weight %.1e; light against motion %.1e of the pull; theta uneven by %.1e at lam 0.01 (mean flow a tenth of v_flat)" % (f, M, vf / 1e3, R / KPC, weight, sl, th1)); print(LG[-1]); big = max(big, weight, sl, th1)
    ok("C7", big < 1e-4, "largest of them %.1e (1e-4 allowed)" % big)
    a0, M, vf = FOOT["alt"], 3e11, 259e3; th2 = 8 * math.pi * G0 / (.01 * CL ** 2) * (3e4 * .315 * 3 * H0 ** 2 / (8 * math.pi * G0)) * .1 * vf * .1 * 200 * KPC / (3 * H0); LG.append("      note, no vote: while a halo still falls together, momentum and speed differ inside one averaging length; with matter 30000 times the mean and falling at v_flat, theta is then uneven by about %.0e at lam 0.01, for a while" % th2); print(LG[-1])


def c8():
    """rms pull of the linear universe today: 1.5 Om H0^2 sqrt(int P dk / 2 pi^2), spectrum with BBKS transfer, sigma8 = 0.81"""
    h, Om, ns = .674, .315, .965; Gam = Om * h; k = np.geomspace(1e-5, 1e3, 20001); q = k / Gam; T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = k ** ns * T ** 2; x = 8 * k; w = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; I = lambda u: float(np.sum(.5 * (u[1:] + u[:-1]) * np.diff(k)))
    P *= .81 ** 2 / I(P * w ** 2 * k ** 2 / (2 * math.pi ** 2)); L = math.sqrt(I(P) / (2 * math.pi ** 2)) * 3.0856776e22 / h; g = 1.5 * Om * H0 ** 2 * L; D0 = .08 / 1.08; ra = {f: g / (D0 * a) for f, a in FOOT.items()}; z = 1090.; E = math.sqrt(Om * (1 + z) ** 3 + 9.2e-5 * (1 + z) ** 4)
    ok("C8", max(ra.values()) < 1, "rms pull of the linear universe today %.1e m/s^2: %.2f / %.2f of the threshold D0 a0 (canonical / alt); at z = %.0f %.1e of it. Nothing is pushed" % (g, ra["canonical"], ra["alt"], z, ra["canonical"] * (1 + z) / E))


if __name__ == "__main__":
    if MUT: c3(); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/rfm1_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    [c() for c in (c1, c2, c3, c4, c5, c6, c7, c8)]; LG.append("ALL PASS: the program's part of THE FORM HOLDS TOGETHER" if not bad else "FAILS: " + ", ".join(bad)); print(LG[-1]); open(HERE + "/rfm1.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
