#!/usr/bin/env python3
"""OWH15, beside the proof: the bounds of OWH15_Statement.lean and OWH15_Statement_2.lean on OWH14's solved boxes, and nature's sizes.
  python3 -B owh15_check.py [n]   -> owh15_check.out
Box units 4 pi G = c = a0 = 1; the push's strength S is a^2 of the statement; the box has side 2 pi, so C = 1.
points: the inequalities at a point that carry the proofs, on random pairs of pushes. boxes: the claim itself (one answer) on solved boxes, with theta (U1) and 3 n against 2 sqrt(eps) (V3).
The boxes fix clock and push alone, the energy condition is not asked of them, so V3's line is printed for its size only. nature: sizes. many: V6's bound on the own pulls of many halos.
Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_25", "OWH14_the_action_on_record_with_the_even_clock")); import owh14 as O
EPS, D0 = .003, .08 / 1.08; LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def lean(m, y, d, n): return 4 * y / m + np.sqrt((4 * y * d + 2 * y * n) / m)
def theta(m, M, y, d, n, eps=EPS): u = lean(m, y, d, n); return 2 * np.sqrt(M / (m * eps)) * u * np.sqrt(d * d + 2 * u * u) + 3 * n * (np.sqrt(1 / (2 * eps)) + np.sqrt(M / (2 * m * eps))) * u
def disp(e): return np.maximum(D0, e / (1 + e)) + EPS * e

def points(k=2000000):
    """the three inequalities at a point that carry the proof, on random pairs of pushes, very small, very large and nearly equal ones too"""
    r = np.random.default_rng(1); e = 10 ** r.uniform(-6, 4, (2, k)); e[1, ::3] = e[0, ::3] * (1 + 10 ** r.uniform(-9, 0, e[0, ::3].size)); e[1, ::7] = 0; v = r.normal(size=(2, 3, k)); v /= np.sqrt((v ** 2).sum(1))[:, None]; v[1, :, ::5] = v[0, :, ::5] + 1e-4 * v[1, :, ::5]; v /= np.sqrt((v ** 2).sum(1))[:, None]
    F = e[:, None] * v; P = disp(e)[:, None] * v; P[1, :, ::7] *= r.uniform(0, 1, P[1, :, ::7].shape[1]); dot = lambda a, b: (a * b).sum(0); dF, dP, mF = F[0] - F[1], P[0] - P[1], (F[0] + F[1]) / 2; tau = dot(dP, dF); Sig = (e * disp(e)).sum(0); sc = Sig + 1e-300
    wt = lambda e: D0 * np.minimum(e, .08) + np.where(e > .08, (e - .08) - np.log((1 + e) / 1.08), 0) + EPS * e * e / 2; w = wt(e[0]) - wt(e[1]); mx = np.sqrt(np.maximum(dot(P[0], P[0]), dot(P[1], P[1])))
    ok("steep", ((tau - EPS * dot(dF, dF)) / sc).min() > -1e-10, "(P-P')(F-F') >= eps |F-F'|^2: least margin %.1e" % ((tau - EPS * dot(dF, dF)) / sc).min())
    q = np.abs(dot(dP, mF)) ** 2 - tau * Sig / 2; ok("cross", (q / sc ** 2).max() < 1e-10, "((P-P')(F+F')/2)^2 <= (P-P')(F-F') (P F + P' F')/2: most over %.1e; sharpest ratio %.4f" % ((q / sc ** 2).max(), (dot(dP, mF) ** 2 / (tau * Sig / 2 + 1e-12 * sc ** 2)).max()))
    ok("size", ((disp(e) - D0) ** 2 - 2 * e * disp(e)).max() <= 1e-9, "(|P| - D0)^2 <= 2 P F"); ok("weight", ((np.abs(w) - mx * np.sqrt(dot(dF, dF))) / sc).max() < 1e-9, "|wt - wt'| <= max |P| |F-F'|")

    # V2: the same size of push in both, any two clocks
    N = r.uniform(.01, 5, (2, k)); G = e[0] * v; Q = disp(e[0]) * v; J = dot(Q[0] - Q[1], N[0] * G[0] - N[1] * G[1]); K = disp(e[0]) / e[0] * (N[0] + N[1]) / 2 * dot(G[0] - G[1], G[0] - G[1]); s = disp(e[0]) * e[0] * N.sum(0)
    ok("same size", (np.abs(J - K) / s).max() < 1e-12, "(P-P')(N F - N' F') = (|P|/|F|) (N+N')/2 |F-F'|^2 where |F| = |F'|, never negative: apart by %.0e" % (np.abs(J - K) / s).max())
    f = np.sort(10 ** r.uniform(-6, 4, (2, k)), 0); en = f * disp(f) - wt(f); ok("energy", ((en[1] - en[0]) / en[1]).min() > -1e-12, "the energy grows with the push"); ok("low", ((2 * wt(e) - EPS * e * e) / (e * e + 1e-300)).min() > -1e-12, "2 wt >= eps F^2")

def many():
    """V6 in nature: a = a0/c^2; per halo A = a P, B = a F; q0 from |P| F - 2 W if that is ever negative"""
    say("\nV6, a push for each halo: how strong may the strongest push be before (q0 + (A0 + 3 n0 C) B0) C^2 reaches 1")
    e = np.concatenate([[0], np.geomspace(1e-6, 1e6, 200001)]); wt = D0 * np.minimum(e, .08) + np.where(e > .08, (e - .08) - np.log((1 + e) / 1.08), 0) + EPS * e * e / 2; low = (e * disp(e) - 2 * (e * disp(e) - wt)); say("  |P| W' - 2 W is never below %.3f a0^2/(4 pi G) up to 1e6 a0 (0 at rest)" % low.min())
    c, H0 = 2.998e8, 2.27e-18
    for ft, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
        C = c / H0 / 2 / np.pi; aC = a0 / c ** 2 * C; n = 1.5 * .265 / (2 * np.pi) ** 2
        for name, s in (("the horizon today", 1), ("1.9 times that", 1.9), ("a box of 100 Mpc", 100 * 3.0857e22 * H0 / c)):
            lo, hi = 1., 1e9
            for _ in range(200):
                m = (lo * hi) ** .5; ok_ = (aC * s * disp(np.array(m)) + 3 * n * s * s) * aC * s * m < 1; lo, hi = (m, hi) if ok_ else (lo, m)
            say("  %-10s %-18s V6 covers it while no push anywhere passes %6.0f a0 (root of the sum of squares over the halos at a place)" % (ft, name, lo))
    lim = 2 * np.sqrt(EPS); t = 4.5 * .265 / (2 * np.pi) ** 2; z = np.geomspace(1, 1e5, 20001) - 1; R = 9.2e-5; O = .315 * 5.41 / 6.41 * (1 + z) ** 3 / (.315 * (1 + z) ** 3 + R * (1 + z) ** 4 + 1 - .315 - R)
    say("\nV3 for one box that grows with space: it is covered back to z = " + ", ".join("%.1f (%.1f c/H0 wide today)" % (lim / t / s / s - 1, s) for s in (1, .5, .1)) + "; largest calm share at any time %.3f, at z = %.0f" % (O.max(), z[O.argmax()]))
    say("a closed sphere is covered below a radius of %.2f c/H0: our whole universe is not covered" % (lim * 3 / (4.5 * .265)) ** .5)

def boxes(n):
    say("\nSolved boxes (OWH14's lumps that move), four starts each: one answer, and theta of the statement")
    for seed in (1, 2, 3):
        for S in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1.):
            b = O.Box(seed, S, n=n); R = [b.solve(np.concatenate([N, q, k])) for _, N, q, k in b.starts(seed)]; ps = [b.parts(z) for z, *_ in R]; N, P, d, w, e, j, nn, V, Y = ps[0]; Y = Y / np.sqrt(S); a = np.sqrt(S)
            ap = max(max(np.abs(o[0] - N).max(), np.abs(o[7] - V).max() / np.abs(V).max()) for o in ps[1:]); y = np.ptp(Y); th = theta(N.min(), N.max(), y, a * D0, a * b.nu); s1 = np.abs(np.gradient(N)).max()
            ok("box %d, strength %g" % (seed, S), max(r[1] for r in R) < 1e-8 and ap < 1e-6, "clock %.4f to %.4f, depth %.2e; U1: theta %.2e %s; V3: 3 n %.1e against %.3f; four starts end apart by %.0e" % (N.min(), N.max(), y, th, "covers it" if th < 1 else "does not cover it", 3 * a * b.nu, 2 * np.sqrt(EPS), ap))

def nature():
    say("\nNature's sizes. The slice is a closed box; C = side / 2 pi. y = whole depth of the push's potential over c^2, clock between 1/2 and 2 of its pace (far more than it is), Omega_calm 0.263 taken as all calm (more than it is)")
    c, Mpc, H0 = 2.998e8, 3.0857e22, 2.27e-18
    for ft, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
        a = a0 / c ** 2; an = 1.5 * .263 * (H0 / c) ** 2
        for nm, side, y in (("a galaxy, box of 1 Mpc", 1, 1e-6), ("a great cluster, 300 Mpc", 300, 4e-5), ("the horizon, c/H0", c / H0 / Mpc, 1e-4)):
            C = side * Mpc / 2 / np.pi; th = theta(.5, 2, y, a * D0 * C, an * C * C); say("  %-10s %-26s theta %.1e" % (ft, nm, th))
        C = c / H0 / 2 / np.pi; ys = np.geomspace(1e-6, 1, 4001); t = np.array([theta(.5, 2, y, a * D0 * C, an * C * C) for y in ys]); say("  %-10s depth at which theta reaches 1 in a box as large as the horizon: %.1e c^2" % (ft, ys[np.argmax(t > 1)]))
        say("  %-10s V3, any depth: 3 n = %.4f in a box as large as the horizon today, %.4f at most at any time, against 2 sqrt(eps) = %.4f; it holds today up to %.2f horizons" % (ft, 4.5 * .265 / (2 * np.pi) ** 2, 4.5 * .85 / (2 * np.pi) ** 2, 2 * np.sqrt(EPS), 2 * np.pi * np.sqrt(2 * np.sqrt(EPS) / 4.5 / .265)))
        L = np.geomspace(1, 1e3, 4001); t = np.array([theta(.5, 2, 1e-4, a * D0 * C * k, an * (C * k) ** 2) for k in L]); say("  %-10s size at which theta reaches 1 at depth 1e-4: %.1f horizons" % (ft, L[np.argmax(t > 1)]))

if __name__ == "__main__":
    say("OWH15, checks beside the proof. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); points(); nature(); many(); boxes(int(sys.argv[1]) if len(sys.argv) > 1 else 17)
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); open(os.path.join(H, "owh15_check.out"), "w").write("\n".join(LG) + "\n")
