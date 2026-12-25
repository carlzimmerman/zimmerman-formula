#!/usr/bin/env python3
"""CCT1, H3, H4, H6 and known answers 1 to 4 (FROZEN_CRITERIA.md 3e8d444f62): the whole halo, every direction.
  python3 -B cct1_halo.py -> cct1_halo.out
Two quadratic forms of the clock's ripple decide (section 3). Each is made of round shells and spherical harmonics, finite elements in r; the floors are the largest eigenvalues of
  [Int K (grad u)^2, u from pi'] against [Int |grad pi'|^2 / 8 pi G]     and     [Int P s (d_r pi)^2 - (rho_calm (y+kap)) |grad pi|^2] against [Int (lap pi)^2 / 8 pi G].
c = 1, lengths in kpc, masses as lengths. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, sympy as sp, warnings; warnings.filterwarnings('ignore', message='.*encountered in matmul')     # false alarms of this machine's library; every result is tested to be finite by eigh
from scipy.linalg import eigh, cho_factor, cho_solve
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; PI = np.pi
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
G_, C_, MS, KPC, YR = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19, 3.15576e7; GM = G_ * MS / C_ ** 2 / KPC; TK = KPC / C_ / YR; EPS = .003; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
EH = lambda z: np.sqrt(.315 * (1 + z) ** 3 + .685)

class Halo:
    """slow limit (corrections of size 1e-6): push = pull where calm charge rests, flux as 1/r^2 beyond the edge, end where D = D0"""
    def __init__(h, Mb, foot, z=0, rh=None, ratio=5.41):
        h.a = FOOT[foot] / C_ ** 2 * KPC; h.M = Mb * GM; h.b = (rh or 6. * (Mb / 1e11) ** .3) / (1 + np.sqrt(2)); h.D0 = 0.08 / 1.08 * EH(z); h.q = ratio * h.M; h.Mb, h.z, h.foot = Mb, z, foot
        lo, hi = 1e-3, 1e5
        for _ in range(200): c = np.sqrt(lo * hi); lo, hi = (c, hi) if h.D(h.inner(c)) * h.a * c * c < h.q else (lo, c)
        h.re = np.sqrt(lo * hi); h.rt = np.sqrt(h.q / h.a / h.D0); h.E0 = h.D0 / (1 - h.D0) if h.D0 < 1 else np.inf; h.r1 = np.sqrt(h.q / h.a / h.D(h.E0)) if h.D0 < 1 else h.re; h.r1 = max(h.r1, h.re)
        r = np.unique(np.concatenate([np.geomspace(1e-4 * h.re, h.re, 20000), np.linspace(h.re, h.rt, 4000)])); E = h.E(r); f = E * h.a; y = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(r))]); h.r_, h.y_ = r, y[-1] - y
    def D(h, E): return np.maximum(h.D0, E / (1 + E)) + EPS * E
    def inner(h, r):
        """a0 E = GM_b(<r)/r^2 + a0 D(E)"""
        R = h.M / (np.asarray(r) + h.b) ** 2 / h.a; q = 1 - EPS; b = q - 1 - R; hi = (-b + np.sqrt(b * b + 4 * q * R)) / (2 * q); return np.where(hi / (1 + hi) > h.D0, hi, (R + h.D0) / q)
    def outer(h, r): d = h.q / h.a / np.asarray(r) ** 2; b = 1 + EPS - d; hi = (-b + np.sqrt(b * b + 4 * EPS * d)) / (2 * EPS); return np.where(hi / (1 + hi) > h.D0, hi, np.maximum((d - h.D0) / EPS, 0))
    def E(h, r): r = np.asarray(r, float); return np.where(r < h.re, h.inner(r), np.where(r < h.rt, h.outer(np.maximum(r, h.re)), 0))
    def at(h, r):
        E = h.E(r); D = h.D(E); on = r < h.rt; Kl = np.where(E / (1 + E) > h.D0, 1 / (1 + E) ** 2, 0) + EPS; e = 1e-5 * r; Q = lambda x: x * x * h.a * h.D(h.inner(x)); cal = np.where(r < h.re, (Q(r + e) - Q(r - e)) / (2 * e) / (4 * PI * r * r), 0)
        return dict(P=h.a * D / 4 / PI * on, s=h.a * E, Kl=Kl / 4 / PI, Kt=np.where(on, D / np.maximum(E, 1e-30), 1) / 4 / PI, rho=cal, y=np.interp(r, h.r_, h.y_) * on)
X, W = np.polynomial.legendre.leggauss(5); X, W = (X + 1) / 2, W / 2
def lagr(x): return np.array([(1 - x) * (1 - 2 * x), 4 * x * (1 - x), x * (2 * x - 1)]), np.array([4 * x - 3, 4 - 8 * x, 4 * x - 1])
def herm(x): return np.array([1 - 3 * x ** 2 + 2 * x ** 3, x - 2 * x ** 2 + x ** 3, 3 * x ** 2 - 2 * x ** 3, x ** 3 - x ** 2]), np.array([-6 * x + 6 * x * x, 1 - 4 * x + 3 * x * x, 6 * x - 6 * x * x, 3 * x * x - 2 * x]), np.array([-6 + 12 * x, -4 + 6 * x, 6 - 12 * x, 6 * x - 2])
def mesh(h, n): return np.unique(np.concatenate([np.geomspace(2e-3 * h.re, h.re, n + 1), np.linspace(h.re, h.r1, max(3, n // 8) + 1) if h.r1 > h.re * (1 + 1e-9) else [h.re], np.linspace(h.r1, h.rt, max(3, n // 8) + 1)]))
def quad(ed): hh = np.diff(ed); r = ed[:-1, None] + hh[:, None] * X[None]; return hh, r, hh[:, None] * W[None]
def floor_ca(h, l, n=120, fields=None):
    """largest eigenvalue: K-energy of u driven by g = pi' against |grad g|^2 / 8 pi. g continuous quadratic, free outside (its cheapest continuation counted); u = 0 at rt"""
    ed = mesh(h, n) if fields is None else np.geomspace(2e-3, 1, n + 1); hh, r, w = quad(ed); b = h.at(r) if fields is None else fields(r); ne = len(hh); N = 2 * ne + 1; L2 = l * (l + 1); S, dS = lagr(X); A, B, C = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
    for e in range(ne):
        ix = 2 * e + np.arange(3); I = np.ix_(ix, ix); d = dS / hh[e]; q = lambda f, a, c: (a * (w[e] * f)) @ c.T; R = r[e]
        A[I] += q(R ** 2 * b["Kl"][e], d, d) + L2 * q(b["Kt"][e], S, S); B[I] += (q(R ** 2, d, d) + L2 * q(1 + 0 * R, S, S)) / (8 * PI); C[I] += q(R ** 2 * b["P"][e], S, d)          # Int r^2 P u g'
    B[-1, -1] += (l + 1) * ed[-1] / (8 * PI) if l else 0
    ku = np.arange(0, N - 1) if l == 0 else np.arange(1, N - 1); kg = np.arange(0, N - 1) if l == 0 else np.arange(1, N)                                                                       # l = 0: an even pi' is no ripple, taken off by g(rt) = 0
    A, B, C = A[np.ix_(ku, ku)], B[np.ix_(kg, kg)], C[np.ix_(ku, kg)]; M = C.T @ cho_solve(cho_factor(A), C); return eigh((M + M.T) / 2, B, eigvals_only=True, subset_by_index=[len(kg) - 1, len(kg) - 1])[0]
def floor_lam(h, l, kap, n=120):
    """largest eigenvalue of [P s pi_r^2 - rho (y + kap) |grad pi|^2] against (lap pi)^2/8 pi. Hermite cubics out to 30 rt"""
    ed = np.concatenate([mesh(h, n), np.geomspace(h.rt, 30 * h.rt, 41)[1:]]); hh, r, w = quad(ed); b = h.at(r); ne = len(hh); N = 2 * ne + 2; L2 = l * (l + 1); H0, H1, H2 = herm(X); A, B = np.zeros((N, N)), np.zeros((N, N))
    for e in range(ne):
        ix = 2 * e + np.arange(4); I = np.ix_(ix, ix); sc = np.array([1, hh[e], 1, hh[e]])[:, None]; f, d, dd = H0 * sc, H1 * sc / hh[e], H2 * sc / hh[e] ** 2; R = r[e]; q = lambda g, a, c: (a * (w[e] * g)) @ c.T; lap = dd + 2 * d / R - L2 * f / R ** 2; m = b["rho"][e] * (b["y"][e] + kap)
        A[I] += q(R ** 2 * (b["P"][e] * b["s"][e] - m), d, d) - L2 * q(m, f, f); B[I] += q(R ** 2, lap, lap) / (8 * PI)
    keep = [i for i in range(N) if i not in ((0, 1) if l != 1 else (0,)) and i < N - 2] if l else [i for i in range(N) if i != 1 and i < N - 2]; A, B = A[np.ix_(keep, keep)], B[np.ix_(keep, keep)]; d = 1 / np.sqrt(np.diag(B)); return eigh(A * d[:, None] * d, B * d[:, None] * d, eigvals_only=True, subset_by_index=[len(keep) - 1, len(keep) - 1])[0]

def window(h, r0, L, n=40):
    """known answer 3: a round ripple held in a thin shell (u = 0 at both ends)"""
    ed = np.linspace(r0 - L / 2, r0 + L / 2, n + 1); hh, r, w = quad(ed); b = h.at(r); N = 2 * n + 1; S, dS = lagr(X); A, B, C = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
    for e in range(n):
        ix = 2 * e + np.arange(3); I = np.ix_(ix, ix); d = dS / hh[e]; q = lambda f, a, c: (a * (w[e] * f)) @ c.T; R = r[e]; A[I] += q(R ** 2 * b["Kl"][e], d, d); B[I] += q(R ** 2, d, d) / (8 * PI); C[I] += q(R ** 2 * b["P"][e], S, d)
    A, B, C = A[1:-1, 1:-1], B[1:, 1:], C[1:-1, 1:]; M = C.T @ cho_solve(cho_factor(A), C); return eigh((M + M.T) / 2, B, eigvals_only=True, subset_by_index=[N - 2, N - 2])[0]
def rates(h, ca, lam, n=120):
    """round ripples: the eigenvalues 1/omega^2 of motion against store, smallest first; motion = c_a |grad pi'|^2/8 pi - K-energy of u"""
    ed = np.concatenate([mesh(h, n), np.geomspace(h.rt, 30 * h.rt, 41)[1:]]); hh, r, w = quad(ed); b = h.at(r); ne = len(hh); non = (ed[1:] <= h.rt * (1 + 1e-9)).sum(); N = 2 * ne + 2; Nu = 2 * non + 1; S, dS = lagr(X); H0, H1, H2 = herm(X); T, V, A, C = np.zeros((N, N)), np.zeros((N, N)), np.zeros((Nu, Nu)), np.zeros((Nu, N))
    for e in range(ne):
        ix = 2 * e + np.arange(4); I = np.ix_(ix, ix); sc = np.array([1, hh[e], 1, hh[e]])[:, None]; d, dd = H1 * sc / hh[e], H2 * sc / hh[e] ** 2; R = r[e]; q = lambda g, a, c: (a * (w[e] * g)) @ c.T; lap = dd + 2 * d / R; m = b["rho"][e] * b["y"][e]
        V[I] += lam * q(R ** 2, lap, lap) / (8 * PI) - q(R ** 2 * (b["P"][e] * b["s"][e] - m), d, d); T[I] += ca * q(R ** 2, d, d) / (8 * PI)
        if e < non: iu = 2 * e + np.arange(3); du = dS / hh[e]; A[np.ix_(iu, iu)] += q(R ** 2 * b["Kl"][e], du, du); C[np.ix_(iu, ix)] += q(R ** 2 * b["P"][e], S, d)
    A, C = A[:-1, :-1], C[:-1]; T -= C.T @ cho_solve(cho_factor(A), C); k = [i for i in range(N) if i != 1 and i < N - 2]; T, V = T[np.ix_(k, k)], V[np.ix_(k, k)]; d = 1 / np.sqrt(np.diag(V)); return eigh(T * d[:, None] * d, V * d[:, None] * d, eigvals_only=True)
def static():
    """H4: weak static field, N = 1 + Phi, h_ij = (1 - 2 Psi) delta: the action's second order, varied"""
    x, y, z, e, ca, G, rho = sp.symbols("x y z e c_a G rho"); F, P = sp.Function("F")(x, y, z), sp.Function("S")(x, y, z); v = (x, y, z); f = 1 - 2 * e * P; h = sp.eye(3) * f; hi = sp.eye(3) / f; Ga = [[[sum(hi[i, l] * (sp.diff(h[l, j], v[k]) + sp.diff(h[l, k], v[j]) - sp.diff(h[j, k], v[l])) for l in range(3)) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
    R = sum(hi[i, i] * (sum(sp.diff(Ga[l][i][i], v[l]) - sp.diff(Ga[l][i][l], v[i]) + sum(Ga[l][l][m] * Ga[m][i][i] - Ga[l][i][m] * Ga[m][i][l] for m in range(3)) for l in range(3))) for i in range(3)); N = 1 + e * F
    L = f ** sp.Rational(3, 2) * (N * R + ca * sum(sp.diff(N, q) ** 2 for q in v) / N / f) / (16 * sp.pi * G); L2 = sp.expand((sp.diff(L, e, 2) / 2).subs(e, 0).doit()) - rho * F
    def el(q_): return sp.expand(sp.diff(L2, q_) - sum(sp.diff(sp.diff(L2, sp.diff(q_, a)), a) for a in v) + sum(sp.diff(sp.diff(L2, sp.diff(q_, a, b)), a, b) for i, a in enumerate(v) for b in v[i:]))
    lap = lambda q_: sum(sp.diff(q_, a, 2) for a in v); one, two = el(P), el(F); w1 = (lap(P) - lap(F)) / (4 * sp.pi * G); w2 = lap(P) / (4 * sp.pi * G) - ca * lap(F) / (8 * sp.pi * G) - rho
    pt = {F: sp.sin(x + 2 * y) + z ** 3 * x, P: sp.cos(z - y) + x ** 2 * y ** 2 * z}; val = {x: .3, y: -.7, z: 1.1, ca: .37, G: 1.3, rho: .6}; num = lambda q_: float(sp.N(q_.subs(pt).doit().subs(val), 25)); r1, r2 = num(one) / num(w1), num(two) / num(w2); return abs(abs(r1) - 1) < 1e-12 and abs(r2 - 1) < 1e-12, r1, r2       # one = 0: Psi = Phi; then two = 0: (1 - c_a/2) lap Phi = 4 pi G rho
def algebra():
    """known answer 1: section 3's L2 against the exact action's second order, any resting y(x,y,z), flat space: the two field equations"""
    t, x, y, z, e = X4 = sp.symbols("t x y z e"); X4 = (t, x, y, z); al, s_ = sp.symbols("lam G", positive=True); ca, k0 = sp.symbols("ca kap"); Y = sp.Function("Y")(x, y, z); rc, rs = sp.Function("rc")(x, y, z), sp.Function("rs")(x, y, z); u, p = sp.Function("u")(*X4), sp.Function("p")(*X4)
    q = sp.Symbol("q"); Fq = q ** 2 / 2 + q ** 3 / 7                                                                                    # F as a function of |Dy|^2 = q: any smooth one
    cut = lambda f, n=2: sum(sp.expand(f).coeff(e, i) * e ** i for i in range(n + 1)); eta = [-1, 1, 1, 1]; d = [sp.diff(t + e * p, v) for v in X4]; m = sp.expand(d[0] ** 2 - sum(v * v for v in d[1:])) - 1; root = cut(1 - m / 2 + sp.Rational(3, 8) * m * m)
    n = [cut(-v * root) for v in d]; up = [eta[i] * n[i] for i in range(4)]; yy = Y + e * u; dy = [sp.diff(yy, v) for v in X4]; al_ = cut(sum(up[i] * dy[i] for i in range(4))); D = [cut(dy[i] + n[i] * al_) for i in range(4)]; size = cut(sum(eta[i] * D[i] ** 2 for i in range(4)))
    acc = [cut(sum(up[j] * sp.diff(n[i], X4[j]) for j in range(4)), 1) for i in range(4)]; th = cut(sum(sp.diff(up[i], X4[i]) for i in range(4)), 1)
    q0 = size.coeff(e, 0); dq = size - q0; F = cut(Fq.subs(q, q0) + sp.diff(Fq, q).subs(q, q0) * dq + sp.diff(Fq, q, 2).subs(q, q0) * dq ** 2 / 2); L = F + n[0] * (rc * (yy + k0) + rs * k0) + (ca * sum(eta[i] * acc[i] ** 2 for i in range(4)) - al * th ** 2) / (16 * sp.pi * s_)
    ex = sp.expand(L).coeff(e, 2); gr = lambda f: [sp.diff(f, v) for v in (x, y, z)]; dot = lambda a, b: sum(i * j for i, j in zip(a, b)); gY, gu, gp = gr(Y), gr(u), gr(p); F1 = sp.diff(Fq, q).subs(q, dot(gY, gY)); F2 = sp.diff(Fq, q, 2).subs(q, dot(gY, gY)); P = [2 * F1 * v for v in gY]
    Kuu = 2 * F1 * dot(gu, gu) + 4 * F2 * dot(gY, gu) ** 2; lap = sum(sp.diff(p, v, 2) for v in (x, y, z)); gpd = gr(sp.diff(p, t))
    want = (ca * dot(gpd, gpd) / (8 * sp.pi * s_) + Kuu + 2 * u * dot(P, gpd) - al * lap ** 2 / (8 * sp.pi * s_) - (rc * (Y + k0) + rs * k0) * dot(gp, gp) + dot(P, gp) * dot(gY, gp)) / 2          # P s (d_e pi)^2 = (P.grad pi)(s.grad pi)
    def el(L, f):
        out = sp.diff(L, f)
        for v in X4: out -= sp.diff(sp.diff(L, sp.diff(f, v)), v)
        for i, v in enumerate(X4):
            for w_ in X4[i:]: out += sp.diff(sp.diff(L, sp.diff(f, v, w_)), v, w_)
        return out
    pt = {Y: x * y / 3 + z ** 2 / 5 + x ** 3 / 7 + y + 2, rc: 1 + x * z / 4, rs: 2 + y ** 2 / 3, u: sp.sin(x + 2 * y + t) + z * t ** 2 * x, p: sp.cos(z - x + 3 * t) + y ** 3 * t ** 2 + x * z}
    val = {x: .3, y: -.7, z: 1.1, t: .4, al: .21, ca: .37, s_: 1.3, k0: .17}; r = []
    for f in (u, p): dif, one = [sp.N(el(q_, f).subs(pt).doit().subs(val), 30) for q_ in (ex - want, want)]; r.append(abs(float(dif / one)))
    return max(r)

if __name__ == "__main__":
    say("CCT1, the whole halo: how large must c_a and lam be?"); a = algebra(); ok("KA1 section 3 by computer algebra", a < 1e-12, "both field equations of the exact second order against section 3's: relative difference %.0e, any resting y" % a)
    # KA2: ball of radius 1, P = p along r, K = k. With J = Int r^2 p g' dr = r^2 k u' the greatest value obeys J'' - 2 J'/r + q^2 J = 0, J = sin qr - qr cos qr, J'(1) = 0: q = pi, floor = 8 pi p^2/(k pi^2)
    p, k = .3, .7; mu = floor_ca(None, 0, 160, lambda r: dict(P=0 * r + p, Kl=0 * r + k, Kt=0 * r + k)); hand = 8 * p * p / k / PI; ok("KA2 even flux and stiffness, l = 0", abs(mu / hand - 1) < .01, "floor %.6g, by hand %.6g" % (mu, hand))
    TEST, LAM, CEIL = 1e-9, 1e-3, 3.2e-9; Ls = list(range(0, 11)) + [12, 15, 20, 25, 30]; word = {}
    w0, r1, r2 = static(); ok("H4 by computer algebra", w0, "weak field, any body: (1 - c_a/2) lap Phi = 4 pi G rho and the two potentials stay equal; so g_N = g^2/(a0 + g) - eps g - c_a g/2")
    for ft in FOOT:
        h = Halo(1e11, ft, rh=6.); bad0 = len(bad); say("\n== %s ==\n1e11 Msun today: calm edge %.1f kpc, push ends at %.1f kpc" % (ft, h.re, h.rt))
        d = []
        for f_, L in ((.3, .02), (.6, .02), (.9, .02)): r0 = f_ * h.re; b = h.at(np.array([r0])); line = 8 * PI * b["P"][0] ** 2 / b["Kl"][0] * (L * h.re / PI) ** 2; d.append(window(h, r0, L * h.re) / line - 1)
        ok("KA3 short round ripples against EWG1's line", max(map(abs, d)) < .02, "held in windows of 2 per cent of the calm edge at 0.3, 0.6, 0.9 of it: floor over line - 1 = " + ", ".join("%.4f" % x for x in d))
        g1, g2 = [floor_ca(h, l, n) for l in (0, 1) for n in (60, 240)], [floor_lam(h, l, k_, n) for l, k_ in ((0, 0.), (1, -8.8e-7)) for n in (60, 240)]; dd = [g1[0] / g1[1] - 1, g1[2] / g1[3] - 1, g2[0] / g2[1] - 1, g2[2] / g2[3] - 1]; ok("KA4 grid of 60 against 240", max(map(abs, dd)) < .02, ", ".join("%.1e" % x for x in dd))
        say("  H3. least c_a (over l = 0 to 30, where) and least lam (kap = 0 | -8.8e-7), below which some ripple grows or has negative energy"); top_c, top_l = 0, 0
        for z in (0, 2, 5, 10):
            for Mb in (1e9, 1e10, 1e11, 3e11, 1e12):
                q = Halo(Mb, ft, z); fc = [floor_ca(q, l) for l in Ls]; fl = [[floor_lam(q, l, k_) for l in Ls] for k_ in (0., -8.8e-7)]; top_c, top_l = max(top_c, max(fc)), max(top_l, max(map(max, fl)))
                say("    z = %-2d  %-5.0e Msun  edge %-6.1f end %-6.1f kpc   c_a %.2e (l = %d)   lam %.1e | %.1e (l = %d)" % (z, Mb, q.re, q.rt, max(fc), Ls[int(np.argmax(fc))], max(fl[0]), max(fl[1]), Ls[int(np.argmax(fl[1]))]))
        ok("H3 window", CEIL / top_c >= 10 and LAM / top_l >= 10, "c_a from %.2e to %.1e: a factor of %.0f (10 asked); lam = 0.001 is %.1e times its floor (10 asked)" % (top_c, CEIL, CEIL / top_c, LAM / top_l))
        q = Halo(1.5e14, ft, 0, rh=300.); say("    row: cluster of 1.5e14 Msun, all its cold charge calm: c_a %.2e, lam %.1e" % (max(floor_ca(q, l) for l in Ls), max(floor_lam(q, l, k_) for l in Ls for k_ in (0., -8.8e-7))))
        E = np.geomspace(.08, 100, 400); gN = E / (1 / 1) - E / (1 + E) - EPS * E; ok("H4 size", np.max(CEIL * E / 2 / gN) < 1e-6, "at c_a = %.1e the law's g_N moves by at most %.1e of itself, from 0.08 to 100 a0" % (CEIL, np.max(CEIL * E / 2 / gN)))
        say("  SABOTAGE and the test value, round ripples, lam = 0.001, 1e11 Msun")
        g0 = rates(h, 0., LAM); yrs = TK / np.sqrt(-1 / g0[0]) if g0[0] < 0 else np.nan; want = {"canonical": 1.35, "alt": 1.34}[ft]; ok("SABOTAGE c_a = 0", abs(yrs / want - 1) < .1 and (g0 < 0).sum() > 20, "every ripple of the push grows (%d on this grid), the slowest by e in %.3f years; EWG1: %.2f" % ((g0 < -1e-9 * abs(g0[0])).sum(), yrs, want))
        fl_ = floor_ca(h, 0); g3 = rates(h, fl_ / 3, LAM); ok("SABOTAGE c_a = floor/3", g3[0] < 0, "%d ripple(s) grow, the slowest by e in %.3g years" % ((g3 < 0).sum(), TK / np.sqrt(-1 / g3[0]))); gm = rates(h, -TEST, LAM); ok("SABOTAGE c_a = -1e-9", gm[0] < 0, "grows")
        gt = rates(h, TEST, LAM); ok("c_a = 1e-9", gt[0] > 0, "none grows; the slowest round ripple in a space 30 times as wide as the push has 1/omega = %.3g years" % (TK * np.sqrt(gt[-1])))
        lam0 = [floor_lam(h, l, 0.) for l in (0, 1)]; say("  row, lam = 0 with the term: some ripple would grow, since lam has the floor %.1e" % max(lam0)); word[ft] = len(bad) == bad0
    say("\n== H6, limits from above, at c_a = 1e-9, lam = 0.001 =="); cs2 = LAM * (2 - TEST) / (TEST * (2 + 3 * LAM)); a1 = 4 * TEST; a2 = TEST / (2 - TEST) * abs(1 - TEST * (1 + 2 * LAM) / (LAM * (2 - TEST))); bbn = abs((2 - TEST) / (2 + 3 * LAM) - 1)
    ok("H6", a1 < 1e-4 and a2 < 1e-7 and a2 < 1.6e-9 and bbn < 1 / 8 and cs2 >= 1, "|alpha1| = %.1e (1e-4), |alpha2| = %.1e (Solar System 1e-7, lone pulsars 1.6e-9), G_cosm/G_N - 1 = -%.1e (1/8), clock's wave at %.0f times light" % (a1, a2, bbn, np.sqrt(cs2)))
    say("  row: strong coupling of the clock's wave (1711.08845, eq. 15) at sqrt(c_a) M_Planck / sqrt(speed) = %.1e GeV" % (np.sqrt(TEST) * 2.435e18 / cs2 ** .25))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: CCT1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "cct1_halo.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
