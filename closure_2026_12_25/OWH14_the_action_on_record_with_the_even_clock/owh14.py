#!/usr/bin/env python3
"""OWH14: STA1's action (the one on record, a free flux) with OWH13's clock: k_ij = K_ij - h_ij D_m Lam^m/N, no lam (FROZEN_CRITERIA.md 91559d399f).
  python3 -B owh14.py box 1|2|3 | box 1|2|3 weak (D2, no vote) | dent 1|2|3 | count | patches canonical|alt | law   -> owh14_<which>.out
box: E2, E3 for one seed; dent: the sabotage of E2; count: the sabotage 'theta merely even' in exact fractions; patches: E1 and the known answer; law: E4, E5.
Box units 4 pi G = c = a0 = 1. W is STA1's energy of the flux (its program), times STRENGTH.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np; np.seterr(all="ignore")                                                          # the Mac library warns without cause in products of matrices; every result is tested for being finite
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "OWH13_a_clock_that_keeps_even_slices")); LG, bad = [], []
EPS, E0 = .003, .08; D0 = E0 / (1 + E0); SOFT = 1e-6                                                      # SOFT: a trace of energy below D0, so that a flux nobody feels has a value at all
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def slope(d): b = 1 + EPS - d; hi = (-b + np.sqrt(b * b + 4 * EPS * d)) / (2 * EPS); return np.where(hi > E0, hi, np.maximum((d - D0) / EPS, 0))
def ell(E): m = np.maximum(E, E0); return D0 * np.minimum(E, E0) + (m - E0) - np.log((1 + m) / (1 + E0)) + EPS * E * E / 2
def energy(d, dent=0.):
    """W, W', W'' of the flux's size"""
    e = slope(d); w = e * d - ell(e); j = np.where(e > E0, 1 / (1 / (1 + np.maximum(e, E0)) ** 2 + EPS), np.where(e > 0, 1 / EPS, 0.)); w, e, j = w + SOFT * d * d / 2, e + SOFT * d, j + SOFT
    if dent: c, s = .5, .05; g = dent * float(slope(np.array(c)) * c - ell(slope(np.array(c)))) * np.exp(-((d - c) / s) ** 2); x = (d - c) / s ** 2; w, e, j = w - g, e + 2 * x * g, j + (2 / s ** 2 - 4 * x * x) * g
    return w, e, j


class Box:
    def __init__(b, seed, strength, n=25, dent=0., expand=0.):
        b.n, b.S, b.dent = n, strength, dent; r = np.random.default_rng(seed); x = np.arange(n) * 2 * np.pi / n; X, Y = np.meshgrid(x, x, indexing="ij"); w = lambda d: (d + np.pi) % (2 * np.pi) - np.pi; rho = np.full((n, n), .1); J = np.zeros((2, n, n))
        for _ in range(6): c, s, v = r.uniform(0, 2 * np.pi, 2), r.uniform(.6, .9), r.normal(size=2) * .2; g = r.uniform(.3, 1.) * np.exp(-(w(X - c[0]) ** 2 + w(Y - c[1]) ** 2) / 2 / s ** 2); rho += g; J += v[:, None, None] * g
        F = np.fft.fft(np.eye(n), axis=0); q = np.fft.fftfreq(n, 1 / n); D1 = np.real(np.fft.ifft(1j * q[:, None] * F, axis=0)); I = np.eye(n); b.Dx, b.Dy = np.kron(D1, I), np.kron(I, D1); b.L = b.Dx @ b.Dx + b.Dy @ b.Dy; m = n * n; one = np.ones((m, m)) / m; b.iL = np.linalg.inv(b.L + one) - one; b.m = m
        b.rho = rho.ravel(); b.nu = b.rho.mean(); chi = b.iL @ (b.nu - b.rho); b.P0 = np.stack([b.Dx @ chi, b.Dy @ chi]); j = J.reshape(2, -1); jm = j.mean(1); v2 = (j ** 2).sum(0) / b.rho ** 2      # an even stream of ordinary matter the other way balances the momentum on the whole
        jt = j - jm[:, None]; div = b.Dx @ jt[0] + b.Dy @ jt[1]; u = b.iL @ div; V = np.stack([2 * (b.iL @ jt[0]) - .5 * (b.Dx @ (b.iL @ u)), 2 * (b.iL @ jt[1]) - .5 * (b.Dy @ (b.iL @ u))]); a, c, d, e = b.Dx @ V[0], b.Dx @ V[1], b.Dy @ V[0], b.Dy @ V[1]; t = (a + e) * 2 / 3
        kxx, kyy, kzz, kxy = 2 * a - t, 2 * e - t, -t, c + d; b.mom = max(np.abs(b.Dx @ kxx + b.Dy @ kxy - 2 * jt[0]).max(), np.abs(b.Dx @ kxy + b.Dy @ kyy - 2 * jt[1]).max()); b.KK = kxx ** 2 + kyy ** 2 + kzz ** 2 + 2 * kxy ** 2 + expand ** 2 / 3
        b.A = b.KK + b.rho * (1 + v2) / np.sqrt(np.maximum(1 - v2, .05)) + .5 * (1 + (jm @ jm) / .25)
        b.Pm = np.eye(m) - one
    def flux(b, q, mean): return b.P0 + np.stack([b.Dy @ q, -(b.Dx @ q)]) + mean[:, None]
    def parts(b, z):
        N, q, mean = z[:b.m], z[b.m:2 * b.m], z[2 * b.m:]; P = b.flux(q, mean); d = np.sqrt((P ** 2).sum(0)) + 1e-14; w, e, j = energy(d, b.dent); n = P / d; V = N * e * n * b.S; Y = b.iL @ (b.Dx @ V[0] + b.Dy @ V[1]); return N, P, d, w, e, j, n, V, Y
    def res(b, z):
        """clock's rate (even up to a number, mean 1), flux, mean flux"""
        N, P, d, w, e, j, n, V, Y = b.parts(z); T = -(b.L @ N) + N * (b.A + 2 * b.S * (d * e - w)) + 3 * b.nu * Y; return np.concatenate([T - T.mean() + N.mean() - 1, b.Dy @ V[0] - b.Dx @ V[1] + z[b.m:2 * b.m].mean(), V.mean(1)])
    def jac(b, z):
        N, P, d, w, e, j, n, V, Y = b.parts(z); m = b.m; H = b.S * N * (e / d * (np.eye(2)[:, :, None] - n[:, None] * n[None]) + j * n[:, None] * n[None]); C = (b.Dy, -b.Dx); G = [np.concatenate([np.diag(b.S * e * n[a]), sum(H[a, c][:, None] * C[c] for c in (0, 1)), H[a].T], 1) for a in (0, 1)]             # dV/dz
        dT = np.concatenate([-b.L + np.diag(b.A + 2 * b.S * (d * e - w)), sum((2 * b.S * N * d * j * n[c])[:, None] * C[c] for c in (0, 1)), (2 * b.S * N * d * j * n).T], 1) + 3 * b.nu * (b.iL @ (b.Dx @ G[0] + b.Dy @ G[1])); M = np.concatenate([dT - dT.mean(0), b.Dy @ G[0] - b.Dx @ G[1], G[0].mean(0)[None], G[1].mean(0)[None]]); M[:m, :m] += 1 / m; M[m:2 * m, m:2 * m] += 1 / m; return M
    def merit(b, z): return np.abs(b.res(z)).max()
    def fluxmin(b, N, q, mean, tol=1e-10):
        """given the clock's rate: the flux of least energy, Newton with a line search on the energy itself"""
        en = lambda q, k: float((N * energy(np.sqrt((b.flux(q, k) ** 2).sum(0)) + 1e-14, b.dent)[0]).mean()); f = en(q, mean)
        for _ in range(25 if b.dent else 200):
            z = np.concatenate([N, q, mean]); r = b.res(z)[b.m:]; M = b.jac(z)[b.m:, b.m:]; s = np.linalg.solve(M, -r); t = 1.
            while t > 1e-6:
                g = en(q + t * s[:-2], mean + t * s[-2:])
                if g <= f + 1e-15: break
                t /= 2
            q, mean = q + t * s[:-2], mean + t * s[-2:]; f = g
            if np.abs(r).max() < tol * b.S or t <= 1e-6: break
        return q, mean
    def solve(b, z, tol=1e-10):
        """D1: the flux of least energy is found inside for every clock tried (from the flux the start gives), Newton with a line search on the clock's rate alone. Returns state, misfit of all equations, steps, halvings"""
        m = b.m; N = z[:m]; q, mean = b.fluxmin(N, z[m:2 * m], z[2 * m:]); z = np.concatenate([N, q, mean]); nr = lambda z: np.sqrt((b.res(z)[:m] ** 2).mean()); f = nr(z); cut = 0
        for k in range(12 if b.dent else 60):
            if b.merit(z) < tol * max(1, b.S): break
            J = b.jac(z); X = np.linalg.solve(J[m:, m:], J[m:, :m]); s = np.linalg.solve(J[:m, :m] - J[:m, m:] @ X, -b.res(z)[:m]); d = -X @ s; t = 1.
            while t > (.02 if b.dent else 1e-4):
                N = z[:m] + t * s
                if N.min() > 0:
                    q, mean = b.fluxmin(N, z[m:2 * m] + t * d[:m], z[2 * m:] + t * d[m:]); y = np.concatenate([N, q, mean]); g = nr(y)
                    if g < f * (1 - .1 * t): break
                t /= 2; cut += 1
            if t <= (.02 if b.dent else 1e-4): break
            z, f = y, g
        return z, b.merit(z), k, cut
    def starts(b, seed):
        r = np.random.default_rng(100 + seed); X = np.arange(b.n) * 2 * np.pi / b.n; X, Y = np.meshgrid(X, X, indexing="ij")
        def rough(): return sum(r.normal() * np.cos(a * X + c * Y + r.uniform(0, 6.3)) for a in range(-6, 7) for c in range(0, 7) if a or c).ravel()
        N = rough(); N *= .6 / np.abs(N).max(); q = rough(); g = np.sqrt((b.Dy @ q) ** 2 + (b.Dx @ q) ** 2).mean(); q *= .6 * np.sqrt((b.P0 ** 2).sum(0)).mean() / g; k = r.normal(size=2) * .3; z = np.zeros(b.m); o = np.ones(b.m); return (("even", o, z, 0 * k), ("flux 60 per cent off and rough", o, q, k), ("clock 60 per cent uneven", o + N, z, 0 * k), ("both", o + N, -q, -k))


def box(seed, weak=False):
    say("OWH14, clock, flux and potential together on lumps that move, seed %d. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled (a0 = 1)" % seed); far = 0; low = []
    for S, ex in (((1e-2, 0), (1e-4, 0), (1e-6, 0)) if weak else ((1, 0), (10, 0), (100, 0), (1, 1.))):
        b = Box(seed, S, expand=ex); R = []; nm = "strength %g%s" % (S, ", expanding" if ex else "")
        for t, N, q, k in b.starts(seed): z, f, s, tu = b.solve(np.concatenate([N, q, k])); R.append((z, f)); say("  %-24s start %-30s misfit %.1e -> %.1e, %d steps, %d halvings" % (nm, t, b.merit(np.concatenate([N, q, k])), f, s, tu))
        assert all(np.isfinite(y).all() and np.isfinite(f) for y, f in R)
        z = R[0][0]; N, P, d, w, e, j, n, V, Y = b.parts(z); dif = []
        for y, f in R[1:]: o = b.parts(y); dif.append(max(np.abs(o[0] - N).max(), np.abs(o[7] - V).max() / np.abs(V).max(), np.abs(o[8] - Y).max() / np.abs(Y).max()))
        low_ = d < D0; J = b.jac(z); m = b.m; sv = np.linalg.svd(J, compute_uv=False)
        # what the clock's rate feels in all: flux and potential solved away; its transpose fixes the helper
        Mr = J[:m, :m] - 1 / m - J[:m, m:] @ np.linalg.solve(J[m:, m:], J[m:, :m]); s1 = np.linalg.svd(Mr, compute_uv=False); M0 = -b.L + np.diag(b.A); s0 = np.linalg.svd(M0 - M0.mean(0), compute_uv=False)
        say("  %-24s flux %.3f to %.2f, below D0 at %d of %d points; push's part of the clock's operator %.2g to %.2g, the rest %.2g to %.2g; N %.3f to %.3f; momentum condition to %.0e" % (nm, d.min(), d.max(), low_.sum(), m, (2 * S * (d * e - w)).min(), (2 * S * (d * e - w)).max(), b.A.min(), b.A.max(), N.min(), N.max(), b.mom))
        ok("E2, seed %d, %s" % (seed, nm), max(dif) < 1e-6 and max(f for _, f in R) < 1e-8 * max(1, S) and N.min() > 0, "four starts, one answer: apart by %.1e at most (clock's rate, push, potential)" % max(dif))
        ok("E3, seed %d, %s" % (seed, nm), s1[-1] < 1e-9 * s1[0] and s1[-2] > 1e-3 * s0[-2], "clock's rate (and, by the transpose, the helper): one zero (%.0e), the clock's pace; the next %.3g, with no push %.3g. Flux and potential given these: smallest %.1e of the largest" % (s1[-1], s1[-2], s0[-2], np.linalg.svd(J[m:, m:], compute_uv=False)[-1] / sv[0]))


def dent(seed):
    say("OWH14, sabotage: an energy with a dent (a tenth of its size at D = 0.5), same boxes. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); seen = []
    for seed in (seed,):
        b = Box(seed, 1, dent=.1); R = []
        for t, N, q, k in b.starts(seed): z, f, s, tu = b.solve(np.concatenate([N, q, k])); R.append((b.parts(z), f)); say("  seed %d, start %-30s misfit %.1e after %d steps, %d halvings" % (seed, t, f, s, tu))
        dif = max(np.abs(o[7] - R[0][0][7]).max() / np.abs(R[0][0][7]).max() for o, _ in R[1:]); none = max(f for _, f in R) > 1e-6; seen.append(dif > 1e-4 or none); say("    ends apart by %.1e; a start without an answer: %s" % (dif, "yes" if none else "no"))
    ok("SABOTAGE, dent", all(seen), "more than one answer, or none, in this box: %s" % ("yes" if all(seen) else "no"))


def count():
    import owh13 as W; W.algebra(); E, Q = W.E, W.Q; say("OWH14, counts in exact fractions with STA1's free flux. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    rnd = {E.G: 1, W.sp.pi: E.PI, E.ca: 0, E.lam: 0, E.k: Q(7, 3), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: 0, E.s0: Q(2, 7), E.p0: Q(3, 11), E.K: Q(5, 13), E.F0: Q(1, 17), E.nu: Q(2, 19)}
    for w, lam, want, nm in (("lam", Q(1, 1000), [0, 1, 1], "KNOWN ANSWER, count, lam = 0.001 and no helper"), ("forced", 0, [0, 1, 1], "SABOTAGE, theta merely forced to be even"), ("even", 0, [0, 0, 0], "E1, exact count, the new clock")):
        M = W.matrix(w, 2, 0, free=True); c = [E.count(M, {**rnd, E.lam: lam, E.sn: a, E.cs: b})[0] - 8 for a, b in ((0, 1), (Q(5, 13), Q(12, 13)), (1, 0))]; ok(nm, c == want, "extra motions along, between, across the flux: %s (wanted %s)" % (", ".join(map(str, c)), ", ".join(map(str, want))))


def patches(ft0):
    import owh13 as W; W.algebra(); T, O, E = W.T, W.O, W.E; H = (3e6, 1e6, 0); say("OWH14, patches with STA1's free flux: the new clock against the action on record (lam 0.001). Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    T.MM["fe"], T.MM["fl"] = W.matrix("even", 2, 0, free=True), W.matrix("lam", 2, 0, free=True); J = [(ft, x, an, wl) for ft in (ft0,) for x in T.PULLS for an, wl in ((1, 10), (5, 10), (89, 10), (1, 1), (89, 1), (45, 100))]
    R = {m: T.run([T.job(m, ft, float(O.flux(x)), an, wl, H, 1e-3 if m == "fl" else 0, " pull %g" % x) for ft, x, an, wl in J] + ([T.job("fl", "canonical", float(O.flux(.3)), 45, 10, H)] if m == "fl" else [])) for m in ("fe", "fl")}; k = R["fl"].pop(); w2 = [x[0] for x in k["ex"]] or [0]
    ok("KNOWN ANSWER", k["extra"] == 1 and abs(w2[0] / 6.311e12 - 1) < 2e-3, "STA1's extra motion at 0.3 a0, 10 kpc, 45 degrees: %.5g k^2 (6.311e12)" % w2[0])
    for a, b in zip(R["fe"], R["fl"]): say("  %-62s new clock: extra %d, gravity waves %d, matter %s | on record: extra %d, matter %s" % (a["tag"], a["extra"], a["gw"], ", ".join("%.7g" % x for x in a["mat"]), b["extra"], ", ".join("%.7g" % x for x in b["mat"])))
    for ft in (ft0,): q = [(a, b) for a, b in zip(R["fe"], R["fl"]) if a["tag"].startswith(ft)]; d = max(abs(x / y - 1) for a, b in q for x, y in zip(a["mat"], b["mat"])); ok("E1, " + ft, all(a["extra"] == 0 and a["gw"] == 2 and not a["ex"] and len(a["mat"]) == len(b["mat"]) for a, b in q) and d < 1e-3, "%d patches: %d with an extra motion, on record %d; matter the same to %.1e" % (len(q), sum(a["extra"] != 0 for a, b in q), sum(b["extra"] != 0 for a, b in q), d))


def law():
    import sympy as sp; sys.path.insert(0, os.path.join(HERE, "..", "STA1_a_push_that_redshifts")); import sta1_law as S, cct1_halo as C; say("OWH14, the law and the books. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    r = sp.Symbol("r", positive=True); N, B, q = (sp.Function(n)(r) for n in "NBq"); psi = sp.diff(r ** 2 * q, r) / (r ** 2 * B); L = N * B * r ** 2 * (3 - 9) * (psi / N) ** 2; e = S.el(L, q, (r,)); ok("E4, helper at rest", sp.simplify(e.subs(q, 0).doit()) == 0 and sp.simplify(S.el(L, N, (r,)).subs(q, 0).doit()) == 0 and sp.simplify(S.el(L, B, (r,)).subs(q, 0).doit()) == 0, "round and at rest K = 0, so the helper stands in the action by its square alone: 0 solves its equation and leaves all others as they were")
    S.law(); S.numbers()
    for l in S.LG: LG.append("   STA1's program: " + l.strip())
    v = [l for l in S.LG if l.startswith("PASS S1") or l.startswith("FAIL S1")]; ok("E4, the law", v and not S.bad, "STA1's S1 from the same static action, %d lines, none failed" % len(v))
    for ft in C.FOOT:
        z = []
        for Mb in (1e10, 1e11, 3e11):
            h = C.Halo(Mb, ft); x = np.geomspace(2e-3 * h.re, h.rt * .9999, 40001); f = h.at(x); s, P, rho = f["s"], f["P"], f["rho"]; c = lambda u: np.concatenate([[0], np.cumsum(.5 * (u[1:] + u[:-1]) * np.diff(x))]); Z = c(s); Z = Z[-1] - Z                                   # potential, 0 outside
            q = .01 * (rho * Z - s * P); t = c(q * x * x); tot = t[-1] / c(.01 * rho * Z * x * x)[-1]; q = q - .01 * rho * Z * tot; i = c(q * x * x); Psi = 4 * np.pi * np.abs(np.concatenate([[0], np.cumsum(.5 * (i[1:] / x[1:] ** 2 + i[:-1] / x[:-1] ** 2) * np.diff(x))])[-1] - np.concatenate([[0], np.cumsum(.5 * (i[1:] / x[1:] ** 2 + i[:-1] / x[:-1] ** 2) * np.diff(x))])); dep = Z.max(); z.append((Mb, tot, 2 * Psi.max() / dep))
        for a in z: say("  %s %.0e Msun: 1 per cent of the calm charge ends within a moment; energy given at the places and energy taken from the field differ by %.1e of either before the last digit is set right; the helper moves the metric by %.1e of the pull's depth, however short the moment" % (ft, a[0], a[1], a[2]))
        ok("E5, " + ft, max(abs(a[1]) for a in z) < 1e-2 and max(a[2] for a in z) < 1e-4, "the helper has an answer (the two sum to nothing), largest %.1e (allowed 1e-4)" % max(a[2] for a in z))


if __name__ == "__main__":
    w = sys.argv[1]; {"box": lambda: box(int(sys.argv[2]), len(sys.argv) > 3), "dent": lambda: dent(int(sys.argv[2])), "count": count, "patches": lambda: patches(sys.argv[2]), "law": law}[w](); say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: OWH14; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "owh14_%s.out" % "_".join(sys.argv[1:])), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
