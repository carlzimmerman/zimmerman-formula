#!/usr/bin/env python3
"""EWG1, E2 (FROZEN_CRITERIA.md 27cac0bffa): a whole round galaxy in the exact action of round worlds, no slow limit; its small round ripples.
  python3 -B ewg1_round_galaxy.py canonical | alt          -> ewg1_round_galaxy_<footing>.out
  python3 -B ewg1_round_galaxy.py canonical | alt MUTATE   -> ewg1_round_galaxy_<footing>_MUTATE.out, exit 1: lam with the wrong sign
Action per dr (G = c = 1, lengths in kpc), metric -N^2 dt^2 + A^2 (dr + B dt)^2 + r^2 dOmega, A^-2 = 1 - 2m/r, F the function of the slope that belongs to W:
  L = N A m' + (r^2 N A/4)(K_ij K^ij - (1 + lam) K^2) + 4 pi r^2 N A F(y'/A) - calm [N sqrt(1 - A^2 V^2/N^2) + N y] - stars N E sqrt(1 - A^2 V^2/N^2), V = speed + B, E^2 = 1 + L^2/r^2
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, sympy as sp
from scipy.linalg import eig, solve, ldl
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG, bad = [], []; PI = np.pi
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
G_, C_, MS, KPC, YR = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19, 3.15576e7; GM = G_ * MS / C_ ** 2 / KPC; TK = KPC / C_ / YR; EPS, D0, Y0 = .003, .08 / 1.08, .08; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

# ---- the push; x = slope / a0
flux = lambda x: np.maximum(D0, x / (1 + x)) + EPS * x
stiff = lambda x: np.where(x > Y0, 1 / (1 + x) ** 2, 0) + EPS
dual = lambda x: np.where(x > Y0, D0 * Y0 + (x - Y0) - np.log((1 + x) / (1 + Y0)), D0 * x) + EPS * x * x / 2
store = lambda x: x * flux(x) - dual(x)
def slope_of(D): b = 1 + EPS - D; hi = (-b + np.sqrt(b * b + 4 * EPS * D)) / (2 * EPS); return np.where(hi > Y0, hi, np.clip((D - D0) / EPS, 0, Y0))

class Galaxy:
    """the galaxy at rest: stars on round orbits, calm charge at rest out to re, push on out to rt; exact fields by repair of the slow limit (the repairs are of size GM/r = 1e-6)"""
    def __init__(g, Mb, foot, rh):
        g.a = FOOT[foot] / C_ ** 2 * KPC; g.Mb = Mb * GM; g.b = rh / (1 + np.sqrt(2)); g.star = lambda r: g.Mb * r ** 2 / (r + g.b) ** 2; g.dstar = lambda r: 2 * g.Mb * g.b * r / (r + g.b) ** 3
        g.fix = lambda r: 0 * r; g.kap = lambda r: 0 * r + 1.; g.lnN = lambda r: 0 * r; g.Wr = lambda r: 0 * r
        lo, hi = 1e-2, 1e4
        for _ in range(200): c = np.sqrt(lo * hi); lo, hi = (c, hi) if flux(g.rest_slope(c)) * g.a * c * c < 5.41 * g.Mb else (lo, c)
        g.re = np.sqrt(lo * hi)
        for it in range(6):
            g.Qe = float(flux(g.rest_slope(g.re)) * g.a * g.re ** 2); g.Ne = float(g.lnN(g.re)); g.r80 = np.sqrt(g.Qe / g.a / flux(Y0)); g.rt = np.sqrt(g.Qe / g.a / D0)
            for _ in range(20): g.r80, g.rt = [np.sqrt(g.Qe * np.exp(g.Ne - g.lnN(q)) / g.a / d) for q, d in ((g.r80, flux(Y0)), (g.rt, D0))]
            r = np.unique(np.concatenate([np.geomspace(1e-3, g.re, 6000), np.linspace(g.re, g.r80, 800), np.linspace(g.r80, g.rt, 800)])); x = g.slope(r); Q = r * r * g.a * flux(x); m = g.star(r) + Q + g.fix(r); A = (1 - 2 * m / r) ** -.5
            W, F = store(x) * g.a ** 2 / 4 / PI, dual(x) * g.a ** 2 / 4 / PI; dph = A * A * (m / r ** 2 - 4 * PI * r * W); cum = lambda f: np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(r))])
            ph = cum(dph); ph += .5 * np.log(1 - 2 * m[-1] / r[-1]) - ph[-1]; y = -cum(x * g.a * A); y -= y[-1]; E = 1 / np.sqrt(1 - dph * r); dQ = np.gradient(Q, r); inn = r < g.re
            d = cum(-4 * PI * r * r * F + np.where(inn, dQ * ((1 + y) / A - 1) + dph * Q * (1 + y) / A, 0) - np.where(inn, 0, dQ))
            g.fix, g.kap, g.lnN, g.y, g.Wr = [CubicSpline(np.log(r), v) for v in (d, A * (1 + y), ph, y, 4 * PI * r * W / g.a)]
            for n in ("fix", "kap", "lnN", "y", "Wr"): setattr(g, n, (lambda sp_: (lambda q: sp_(np.log(np.clip(q, 1e-3, None)))))(getattr(g, n)))
    def rest_slope(g, r):
        """slope/a0 where calm charge rests: N(1 + y) even, so x = kap (pull inside of all mass - the push's own pressure)"""
        R = (g.star(r) + g.fix(r)) / r ** 2 / g.a - g.Wr(r); q = 1 / g.kap(r) - EPS; b = q - 1 - R; hi = (-b + np.sqrt(b * b + 4 * q * R)) / (2 * q); return np.where(hi > Y0, hi, (R + D0) / q)
    def slope(g, r): return np.where(r < g.re, g.rest_slope(np.minimum(r, g.re)), slope_of(g.Qe * np.exp(g.Ne - g.lnN(r)) / np.maximum(r, 1e-9) ** 2 / g.a))
    def pull(g, r):
        x = g.slope(r); Q = np.where(r < g.rt, r * r * g.a * flux(x), g.Qe); m = g.star(r) + Q + g.fix(np.minimum(r, g.rt)); W = store(x) * g.a ** 2 / 4 / PI * (r < g.rt); return m, Q, x, W, (m / r ** 2 - 4 * PI * r * W) / (1 - 2 * m / r)
    def at(g, r):
        m, Q, x, W, dph = g.pull(r); h = 1e-5 * r; up, dn = g.pull(r + h), g.pull(r - h); on = r < g.rt; inn = r < g.re
        A = (1 - 2 * m / r) ** -.5; N = np.where(on, np.exp(g.lnN(np.minimum(r, g.rt))), 1 / A); y = np.where(on, g.y(np.minimum(r, g.rt)), 0.); F = dual(x) * g.a ** 2 / 4 / PI * on; dQ = (up[1] - dn[1]) / (2 * h); d2 = (up[4] - dn[4]) / (2 * h)
        cal = np.where(inn, dQ + dph * Q, 0.); L2 = dph * r ** 3 / (1 - dph * r); E = np.sqrt(1 + L2 / r ** 2); sta = A * g.dstar(r) / E; dm = -4 * PI * r * r * F + (cal * (1 + y) + sta * E) / A
        return dict(r=r, m=m, Q=Q * on, x=x * on, W=W, F=F, dph=dph, A=A, N=N, y=y, cal=cal, sta=sta, E=E, dm=dm, K=stiff(x) / 4 / PI * on, p=g.a * flux(x) / 4 / PI * on, kap2=N * E * (d2 + L2 * (3 * r * r + L2) / (r ** 3 + L2 * r) ** 2), s=x * g.a * on, C=N * (1 + y), dmn=(up[0] - dn[0]) / (2 * h))

def algebra():
    """the second order of the exact action at rest, by computer algebra, against the pieces used in tables()"""
    e, r, N, m, dm, al, mu, dmu, u, du, yp, y, X = sp.symbols("e r N m dm al mu dmu u du yp y X"); F = sp.Function("F"); M = m + e * mu; A = (1 - 2 * M / r) ** sp.Rational(-1, 2)
    L = N * (1 + e * al) * A * (dm + e * dmu) + 4 * sp.pi * r ** 2 * N * (1 + e * al) * A * F((yp + e * du) / A)
    L2 = (sp.diff(L, e, 2) / 2).doit().subs(e, 0).doit(); A0 = A.subs(e, 0); s = yp / A0; F1 = sp.Symbol("F1"); F2 = sp.Symbol("F2"); F0 = sp.Symbol("F0"); Am = A0 ** 3 / r; Amm = 3 * A0 ** 5 / r ** 2; W = s * F1 - F0
    want = N * (al * dmu * A0 + al * dm * Am * mu + dmu * Am * mu + dm * Amm * mu ** 2 / 2) + 4 * sp.pi * r ** 2 * N * (al * (F1 * du - W * Am * mu) + F2 / A0 * du ** 2 / 2 - s * F2 / A0 * Am * mu * du + s ** 2 * F2 / A0 * Am ** 2 * mu ** 2 / 2 - W * Amm * mu ** 2 / 2)
    rnd = {r: 3, N: sp.Rational(7, 5), m: sp.Rational(1, 3), dm: sp.Rational(2, 7), al: sp.Rational(3, 5), mu: sp.Rational(4, 9), dmu: sp.Rational(5, 3), du: sp.Rational(6, 7), yp: sp.Rational(8, 5)}
    G = lambda q: sp.exp(q / 3) + q ** 3 / 5; q = sp.Symbol("q"); s0 = s.subs(rnd); val = {F0: G(s0), F1: sp.diff(G(q), q).subs(q, s0), F2: sp.diff(G(q), q, 2).subs(q, s0)}
    ex = L.subs(rnd).replace(F, G); return abs(float((sp.diff(ex, e, 2) / 2).subs(e, 0).evalf(30) - want.subs(rnd).subs(val).evalf(30)))

# ---- finite elements: u quadratic, B cubic, both continuous, the displacements linear in each element
X5, W5 = np.polynomial.legendre.leggauss(6); X5 = (X5 + 1) / 2; W5 = W5 / 2
def shapes(kind):
    x = X5
    if kind == 3:
        p = [0, 1 / 3, 2 / 3, 1]; c = [np.poly([q for q in p if q != a]) / np.prod([a - q for q in p if q != a]) for a in p]; return np.array([np.polyval(v, x) for v in c]), np.array([np.polyval(np.polyder(v), x) for v in c])
    return (np.array([(1 - x) * (1 - 2 * x), 4 * x * (1 - x), x * (2 * x - 1)]), np.array([4 * x - 3, 4 - 8 * x, 4 * x - 1])) if kind == 2 else (np.array([1 - x, x]), np.array([-1 + 0 * x, 1 + 0 * x]))
def spread(a, b, n, c): return np.concatenate([[a], (np.geomspace(a + c, b + c, n + 1) - c)[1:-1], [b]])
def mesh(g, n, rin, far):
    k = max(6, n // 10); e = [spread(rin, g.re, n - 2 * k, g.re / 12), np.linspace(g.re, g.r80, k + 1)[1:], np.linspace(g.r80, g.rt, k + 1)[1:]]
    if far: e.append(np.geomspace(g.rt, 40 * g.rt, max(12, n // 6) + 1)[1:])
    return np.concatenate(e)
def tables(g, n, lam, push=True, rin=.02, span=None):
    """L2 = qd' T0 qd/2 + qd' H B + B' J B/2 - q' V q/2, B solved for. q = (u, calm displacement, star displacement)"""
    ed = mesh(g, n, rin, lam != 0) if span is None else spread(span[0] or rin, span[1], n, g.re / 12); ne = len(ed) - 1; hh = np.diff(ed); r = ed[:-1, None] + hh[:, None] * X5[None]; b = g.at(r); w = hh[:, None] * W5[None]; S2, D2 = shapes(2); S1, _ = shapes(1); S3, D3 = shapes(3); on = ed[1:] <= g.rt * (1 + 1e-9); inn = ed[1:] <= g.re * (1 + 1e-9)
    non, nin = on.sum(), inn.sum(); nu = 2 * non if push else 0; nc = 2 * nin if push else 0; ns = 2 * non; nq = nu + nc + ns; nb = 3 * ne + 1; T0, V, H, J = np.zeros((nq, nq)), np.zeros((nq, nq)), np.zeros((nq, nb)), np.zeros((nb, nb)); A, N = b["A"], b["N"]; Am = A ** 3 / r; Amm = 3 * A ** 5 / r ** 2
    dA = A ** 3 * (b["dm"] / r - b["m"] / r ** 2); dNAm = N * (b["dph"] * Am + 3 * A * A * dA / r - A ** 3 / r ** 2)
    for e in range(ne):
        bi = 3 * e + np.arange(4); B, dB = S3, D3 / hh[e]; c = {k_: v[e] for k_, v in b.items()}; a_, n_, r_, w_ = A[e], N[e], r[e], w[e]; Z = np.zeros((0, len(X5)))
        ix, U, dU, Xc, Xs = [], Z, Z, Z, Z
        if e < non:
            rows = [];
            if push:
                for j in range(3):
                    if 2 * e + j < nu: ix.append(2 * e + j); rows.append(("u", j))                                   # u = 0 where the push ends
                if e < nin: ix += [nu + 2 * e, nu + 2 * e + 1]; rows += [("c", 0), ("c", 1)]
            ix += [nu + nc + 2 * e, nu + nc + 2 * e + 1]; rows += [("s", 0), ("s", 1)]
            pick = lambda t, f: np.array([f[j] if k_ == t else 0 * X5 for k_, j in rows]); U, dU, Xc, Xs = pick("u", S2), pick("u", D2 / hh[e]), pick("c", S1), pick("s", S1)
            mu = (n_ * c["Q"] * U - c["C"] * c["cal"] * Xc - c["sta"] * n_ * c["E"] * Xs) / (n_ * a_)                  # N's own equation, integrated once: the mass function follows u and the displacements
            q = lambda f, X, Y: (X * (w_ * f)) @ Y.T; sy = lambda M: (M + M.T) / 2; kr = Am[e] * mu / (a_ * n_)                             # part of K_r with a time derivative
            P4 = 4 * PI * r_ ** 2 * n_; s = -c["s"]
            V2 = q(-dNAm[e] / 2 + n_ * c["dm"] * Amm[e] / 2 + P4 * (s ** 2 * c["K"] / a_ * Am[e] ** 2 / 2 - c["W"] * Amm[e] / 2), mu, mu) + q(P4 * c["K"] / a_ / 2, dU, dU) - sy(q(P4 * s * c["K"] / a_ * Am[e], mu, dU)) - sy(q(c["cal"], n_ * (dU + c["dph"] * U), Xc)) - q(c["sta"] * c["kap2"] / 2, Xs, Xs)
            g4 = r_ ** 2 * n_ * a_ / 4; T2 = q(-lam * g4, kr, kr) + q(c["cal"] * a_ ** 2 / n_ / 2, Xc, Xc) + q(c["sta"] * c["E"] * a_ ** 2 / n_ / 2, Xs, Xs)
            kB = -(a_ * dB + dA[e] * B) / (a_ * n_) - 2 * B / (r_ * n_); H2 = q(-2 * lam * g4, kr, kB) + q(a_ ** 2 / n_, c["Q"] * U - c["y"] * c["cal"] * Xc, B)
            I = np.ix_(ix, ix); V[I] -= 2 * V2; T0[I] += 2 * T2; H[np.ix_(ix, bi)] += H2
        q = lambda f, X, Y: (X * (w_ * f)) @ Y.T; kB = -(a_ * dB + dA[e] * B) / (a_ * n_) - 2 * B / (r_ * n_); g4 = r_ ** 2 * n_ * a_ / 4
        J[np.ix_(bi, bi)] += 2 * (q(-lam * g4, kB, kB) + q(a_ ** 2 / n_ * (4 * PI * r_ ** 2 * a_ * c["s"] * c["p"] - c["cal"] * c["y"]) / 2, B, B))
    d = 1 / np.sqrt(np.abs(np.diag(J))); T = T0 - H @ (d[:, None] * solve(J * d[:, None] * d[None], d[:, None] * H.T, assume_a="sym")); T, V = (T + T.T) / 2, (V + V.T) / 2
    if span is not None and span[0]: T, V, nu = T[1:, 1:], V[1:, 1:], nu - 1                                       # u = 0 at the inner end too
    return T, V, nu, nc, ns
def signs(M): d = 1 / np.sqrt(np.abs(np.diag(M))); _, D, _ = ldl(M * d[:, None] * d); e = np.linalg.eigvalsh(D); return (e > 0).sum(), (e < 0).sum()
def motions(g, n, lam, push=True, span=None):
    """omega^2 and sign of energy of every motion, scaled so that both the fast and the slow ones are seen; and the signs of the two tables, which count without any eigenvalue"""
    T, V, nu, nc, ns = tables(g, n, lam, push, span=span); w0 = 1.
    if nu: du = 1 / np.sqrt(np.abs(np.diag(V)[:nu])); w0 = 1 / np.abs(np.linalg.eigvalsh(T[:nu, :nu] * du[:, None] * du)).max()
    d = np.concatenate([du if nu else [], 1 / np.sqrt(np.diag(T)[nu:] * w0) if nu else 1 / np.sqrt(np.diag(T))]); Ts, Vs = T * w0 * d[:, None] * d, V * d[:, None] * d; val, vec = eig(Vs, Ts); en = np.real(np.einsum("ij,ik,kj->j", vec.conj(), Ts, vec)); return val * w0, en, nu, nc, ns, signs(T), signs(V[:nu, :nu]) if nu else None
def phase(g, lam, sig2):
    """number of half waves between the centre and rt of a round ripple with -omega^2 = sig2, from section 6's formula at the galaxy's own numbers"""
    r = np.geomspace(.02, g.re, 3000); r = np.concatenate([r, np.linspace(g.re, g.r80, 500)[1:], np.linspace(g.r80, g.rt * (1 - 1e-9), 500)[1:]]); b = g.at(r * (1 - 1e-7)); rho = b["s"] * b["p"] - b["cal"] * b["y"] / (4 * PI * r * r); c = b["K"] / b["p"] ** 2; L = lam / (8 * PI)
    k2 = (rho + np.sqrt(rho ** 2 + 4 * L * sig2 / c)) / (2 * L) if lam else -sig2 / (c * rho); return np.trapz(np.sqrt(k2), r) / PI

def second_difference(g, lam=1e-3):
    """the reduced table for the store against the exact action at rest, by second differences with a smooth ripple inside the edge"""
    r0, r1 = .15 * g.re, .85 * g.re; x, w = np.polynomial.legendre.leggauss(400); r = (r0 + r1) / 2 + (r1 - r0) / 2 * x; w = w * (r1 - r0) / 2; b = g.at(r); q = (r - r0) / (r1 - r0); bump = (q * (1 - q)) ** 4 * 256; db = 4 * (q * (1 - q)) ** 3 * (1 - 2 * q) * 256 / (r1 - r0)
    u, du = g.a * g.re * bump * np.sin(5 * q), g.a * g.re * (db * np.sin(5 * q) + bump * 5 * np.cos(5 * q) / (r1 - r0)); xc, xs = .03 * g.re * bump, -.02 * g.re * bump * np.cos(3 * q)
    A, N = b["A"], b["N"]; mu = (N * b["Q"] * u - b["C"] * b["cal"] * xc - b["sta"] * N * b["E"] * xs) / (N * A)
    h = lambda v: CubicSpline(r, v)
    dmu = h(mu)(r, 1); L2 = b["dph"] * r ** 3 / (1 - b["dph"] * r); lnN, yy = g.lnN, g.y; us = h(u)
    def S(e):
        M = b["m"] + e * mu; A_ = (1 - 2 * M / r) ** -.5; s = (b["s"] * A - e * du) / A_; F = dual(s / g.a) * g.a ** 2 / 4 / PI; rc, rs = r + e * xc, r + e * xs
        return N * A_ * (b["dm"] + e * dmu) + 4 * PI * r * r * N * A_ * F - b["cal"] * np.exp(lnN(rc)) * (1 + yy(rc) + e * us(rc)) - b["sta"] * np.exp(lnN(rs)) * np.sqrt(1 + L2 / rs ** 2)
    d1 = lambda e: np.sum(w * (S(e) - S(-e))) / (2 * e); d2 = lambda e: np.sum(w * (S(e) - 2 * S(0) + S(-e))) / e ** 2; e = 4e-3; first, num = (4 * d1(e / 2) - d1(e)) / 3, (4 * d2(e / 2) - d2(e)) / 3   # the step's own error taken off
    size = np.sum(w * np.abs(b["p"] * 4 * PI * r * r * N * du))
    Am = A ** 3 / r; Amm = 3 * A ** 5 / r ** 2; dA = A ** 3 * (b["dm"] / r - b["m"] / r ** 2); dN = N * (b["dph"] * Am + 3 * A * A * dA / r - A ** 3 / r ** 2); P4 = 4 * PI * r * r * N; s = -b["s"]
    tab = 2 * np.sum(w * (mu ** 2 * (-dN / 2 + N * b["dm"] * Amm / 2 + P4 * (s ** 2 * b["K"] / A * Am ** 2 / 2 - b["W"] * Amm / 2)) + P4 * b["K"] / A / 2 * du ** 2 - P4 * s * b["K"] / A * Am * mu * du - b["cal"] * N * (du + b["dph"] * u) * xc - b["sta"] * b["kap2"] / 2 * xs ** 2))
    return first / size, num / tab - 1

if __name__ == "__main__":
    ft = [f_ for f_ in FOOT if f_ in sys.argv][0]; sg = -1 if MUT else 1; n1, n2 = 60, 120; say("EWG1, E2: round ripples of a whole galaxy, exact action of round worlds, %s%s" % (ft, " [MUTATE]" if MUT else "")); a = algebra(); ok("second order by computer algebra", a < 1e-20, "difference %.0e" % a)
    def extra(g, n, lam, span=None):
        v, en, nu, nc, ns, sT, sV = motions(g, n, lam, span=span); big = np.argsort(-np.abs(v))[:nu]; big = big[np.argsort(np.abs(v[big]))]; return v[big].real, en[big], np.abs(v[big].imag / v[big].real).max(), nu, nc + ns, sT, sV
    for Mb, rh in ((1e10, 3.), (1e11, 6.)):
        g = Galaxy(Mb, ft, rh); r = np.geomspace(.1, .98 * g.re, 60); b = g.at(r); gg = b["dph"]; law = (gg ** 2 / (g.a + gg) - EPS * gg) / (g.star(r) / r ** 2); law = np.where(gg / g.a > Y0, law, 1.); one, two = second_difference(g); nm = "%s %g Msun" % (ft, Mb)
        say("\n%s of ordinary matter: calm charge at rest to %.1f kpc, push on to %.1f kpc, whole pull at the edge %.3f a0" % (nm, g.re, g.rt, float(g.slope(np.array([g.re * .999999]))[0])))
        ok("KA(c)", np.max(np.abs(law - 1)) < .01 and abs(one) < 1e-5 and abs(two) < 1e-4 and np.max(np.abs(b["dmn"] / b["dm"] - 1)) < 1e-4, "the law to %.1e; first-order change %.1e of its terms; store table against the exact action %.1e" % (np.max(np.abs(law - 1)), one, two))
        q = np.geomspace(.02, g.re * .999, 6000); c = g.at(q); f = c["s"] * c["p"] - c["cal"] * c["y"] / (4 * PI * q * q); turn = q[np.argmax(f > 0)]; yrs = lambda o: TK / np.sqrt(np.abs(o)); off = motions(g, n2, 1e-3 * sg, False)[0]
        for lam, span, wh in ((1e-3 * sg, None, "whole galaxy"), (1e-9 * sg, None, "whole galaxy"), (0., (None, .9 * turn), "ripples of y held inside %.1f kpc" % (.9 * turn)), (0., (1.1 * turn, g.rt * (1 - 1e-6)), "ripples of y held between %.1f and %.1f kpc" % (1.1 * turn, g.rt))):
            A_, B_ = extra(g, n1, lam, span), extra(g, n2, lam, span); o, en, im, nu, nx, sT, sV = B_; neg = (o < 0).sum()
            say("  lam = %g, %s: %d free motions, %d of them displacements of matter, extra %d (one for each number that describes y). Extra with omega^2 < 0: %d, > 0: %d; largest imaginary part of omega^2 %.0e. Signs (+, -): motion %s, store of y %s" % (lam, wh, nu + nx, nx, nu, neg, nu - neg, im, sT, sV))
            say("    %s in years: %s" % ("time to grow by e" if o[0] < 0 else "1/omega", ", ".join("%.4g" % x for x in yrs(o[:8]))) + ("" if o[0] < 0 else "; energy of the slowest ten: %s" % ("negative" if (en[:10] < 0).all() else "positive" if (en[:10] > 0).all() else "mixed")))
            ok("KA(e) twice the grid", np.max(np.abs(yrs(A_[0][:10]) / yrs(o[:10]) - 1)) < .02 and (np.sign(A_[0][:10]) == np.sign(o[:10])).all(), "ten slowest agree to %.1e" % np.max(np.abs(yrs(A_[0][:10]) / yrs(o[:10]) - 1)))
            if lam > 0: ph = np.array([phase(g, lam, -x) for x in o[12:20]]); ok("KA(f) against the formula", np.abs(np.diff(ph) - 1).max() < .05 and np.abs(ph / np.arange(13, 21) - 1).max() < .05, "motions 13 to 20: the formula counts %s half waves" % ", ".join("%.2f" % x for x in ph))
            if lam: ok("every extra motion grows" if not MUT else "SABOTAGE, lam with the wrong sign", neg == nu and sT[1] == 0 and sV == (0, nu), "the signs of the tables say so for each one without an eigenvalue: motion all +, store all -")
        ok("KA(d) push off", len(off) == tables(g, n2, 1e-3 * sg, False)[4] and np.abs(off).max() < 1e-3 * np.abs(extra(g, n1, 1e-3 * sg)[0][0]), "%d motions, all displacements of matter; fastest matter motion %.1e of the slowest extra one at lam = 0.001" % (len(off), np.sqrt(np.abs(off).max() / np.abs(extra(g, n1, 1e-3 * sg)[0][0]))))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(sorted(set(bad))))); say("Termination line: EWG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    open(os.path.join(HERE, "ewg1_round_galaxy_%s%s.out" % (ft, "_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
