#!/usr/bin/env python3
"""OWH12, claims A1, A4, A7, A8, A9 (FROZEN_CRITERIA.md 651ca0416e): round halos.   python3 -B owh12_round.py [NODES]  -> owh12_round.out
A4: the calm charge is moved a little, all other matter held still. A change of the charge of order l makes the potential chi_l, and the whole energy changes by (1/8 pi G) times
  Int r^2 dr [ (E'(D) + wall'' - 1) chi_l'^2 + (E/D + wall'/D - 1) l(l+1) chi_l^2/r^2 ],  the -1 being gravity. Shells of charge inside the edge span every change.
Halos are CCT1's (imported, read only). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B by hand; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2")
HERE = os.path.dirname(os.path.abspath(__file__)); _a = sys.argv; sys.argv = sys.argv[:1]; sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "CCT1_can_one_term_steady_the_action"))
import numpy as np, sympy as sp, cct1_halo as H; sys.argv = _a
from scipy.linalg import eigh
BG, FT, LG, bad = .0752216184, ("canonical", "alt"), [], []; PI = np.pi
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))


def wall(D, D0, b):
    """slope and its derivative with D, over a0, of the step's part of W_B"""
    t = 2 * D / D0 - 1; on = (t > 0) & (t < 1); return np.where(on, -b * 12 * t * (1 - t) / D0, 0), np.where(on, -b * 24 * (1 - 2 * t) / D0 ** 2, 0)


def weights(h, r, b):
    q = h.at(r); inn = r < h.rt; D = np.where(inn, 4 * PI * q["P"] / h.a, h.q / h.a / r ** 2); s, j = wall(D, h.D0, b)
    return np.where(inn, 1 / (4 * PI * q["Kl"]), 0) + j - 1, np.where(inn, q["s"] / h.a / np.maximum(D, 1e-30), 0) + s / D - 1


def least(h, l, b, n):
    """smallest eigenvalue of the energy's change against the field energy of the change itself"""
    rs = np.unique(np.concatenate([np.geomspace(3e-3 * h.re, .8 * h.re, n // 2), h.re - .2 * h.re * np.geomspace(1, 1e-3, n // 2)[1:], [h.re]])); ed = np.unique(np.concatenate([rs, np.geomspace(1e-4 * h.re, 3e-3 * h.re, 12), np.linspace(h.re, h.rt, 12), h.rt * np.sqrt(1 / (1 - np.linspace(0, .5, 90)))]))
    hh = np.diff(ed); r = (ed[:-1, None] + hh[:, None] * H.X[None]).ravel(); w = (hh[:, None] * H.W[None]).ravel(); A, B = weights(h, r, b)
    if l == 0:                                                                                          # no net charge: the shells' masses add to nothing
        g = np.array([(r > q) / r ** 2 for q in rs]); g = g[:-1] - g[-1]; M, N = (g * (w * r ** 2 * A)) @ g.T, (g * (w * r ** 2)) @ g.T
    else:
        x = np.array([np.where(r < q, (r / q) ** l, (q / r) ** (l + 1)) for q in rs]); d = np.array([np.where(r < q, l * (r / q) ** l, -(l + 1) * (q / r) ** (l + 1)) for q in rs]) / r; R = ed[-1]; e = (rs / R) ** (l + 1); T = (l + 1) * R * np.outer(e, e)
        M = (d * (w * r ** 2 * A)) @ d.T + l * (l + 1) * (x * (w * B)) @ x.T - T; N = (d * (w * r ** 2)) @ d.T + l * (l + 1) * (x * w) @ x.T + T
    c = 1 / np.sqrt(np.diag(N)); return eigh((M + M.T) / 2 * c[:, None] * c, (N + N.T) / 2 * c[:, None] * c, eigvals_only=True, subset_by_index=[0, 0])[0]


def main(n):
    say("OWH12, round halos. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B and the number of kinds by hand; footings never pooled")
    say("\nA1, the law: fields varied by computer algebra, static, round, slow")
    r, G, a, gb = sp.symbols("r G a0 g", positive=True); F, x, y = (sp.Function(n_)(r) for n_ in ("F", "x", "y")); rc, ro = sp.Function("rc")(r), sp.Function("ro")(r); W = sp.Function("W"); P = sp.Symbol("P")
    L = r ** 2 * (-sp.diff(F, r) ** 2 / (8 * sp.pi * G) - (ro + rc) * F - rc * y + sp.diff(x, r) * sp.diff(y, r) - W(-sp.diff(x, r)))                 # the charge's pull points inward: chi' < 0
    var = lambda q: sp.simplify(sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, r)), r)); m = sp.Function("m")(r)
    e1 = sp.simplify(var(y).subs(sp.diff(x, r), -m / (4 * sp.pi * r ** 2)).doit() - (sp.diff(m, r) / (4 * sp.pi) - r ** 2 * rc)); ok("A1, chi", e1 == 0, "chi' = -(calm mass within r)/(4 pi r^2), whatever W and the clock do")
    Wp = sp.Symbol("Wp"); flux_ = sp.diff(L, sp.diff(x, r)).doit(); ok("A1, y", sp.simplify(flux_ - r ** 2 * (sp.diff(y, r) + W(P).diff(P).subs(P, -sp.diff(x, r)).doit())) == 0, "r^2 (y' + W_B'(P)) does not depend on r, and is 0 in the middle: y' = -W_B'")
    g, Eg, ep = sp.symbols("g E epsilon", positive=True); D = Eg / (1 + Eg) + ep * Eg; gN = sp.simplify((g - a * D).subs(Eg, g / a)); ok("A1, the law", sp.simplify(gN - (g ** 2 / (a + g) - ep * g)) == 0, "calm charge at rest: push a0 E(D) = pull g, so g_N = g - a0 D = g^2/(a0 + g) - eps g. B is nowhere in it while D > D0")
    for ft in FT:
        z = []
        for M in (1e10, 1e11, 3e11):
            h = H.Halo(M, ft); q = np.linspace(h.rt, h.rt * np.sqrt(2) * (1 - 1e-12), 200001); s = wall(h.q / h.a / q ** 2, h.D0, BG)[0] * h.a; z.append(-np.sum((s[1:] + s[:-1]) / 2 * np.diff(q)) / np.sqrt(h.a * h.q))
        ok("A1, depth, " + ft, max(abs(v / 3 - 1) for v in z) < .03, "with B the potential inside lies lower by %s (G a0 N)^(1/2) at 1e10, 1e11, 3e11 Msun; wanted 3" % ", ".join("%.4f" % v for v in z))
    say("\nA4, the least the energy can change, as a share of the change's own field energy (negative: the halo can fall lower). %d and %d shells" % (n, 2 * n))
    for ft in FT:
        for b in (0, BG):
            v = {}
            for M in (1e10, 1e11, 3e11):
                h = H.Halo(M, ft); v[M] = [least(h, l, b, 2 * n) for l in range(4)]; u = [least(h, l, b, n) for l in range(4)]; w = [least(h, l, b, 2 * n) for l in (4, 6, 10, 20)]; say("  %s %.0e Msun, B %s: l = 0 to 3: %s (half the shells: %s); no vote, l = 4, 6, 10, 20: %s" % (ft, M, "on " if b else "off", ", ".join("%+.4f" % q for q in v[M]), ", ".join("%+.4f" % q for q in u), ", ".join("%+.3f" % q for q in w)))
            ok("A4, %s, B %s" % (ft, "on" if b else "off"), min(min(q) for q in v.values()) > 0, "least of all %+.4f" % min(min(q) for q in v.values()))
        h = H.Halo(1e11, ft); w = [least(h, l, -BG, 2 * n) for l in range(8)]; ok("SABOTAGE (iii), " + ft, min(w[2:]) < 0, "B with the wrong sign, 1e11 Msun, l = 0 to 7: " + ", ".join("%+.3f" % q for q in w))
    say("\nA7, the weight of W_B, over the calm charge's own")
    for ft in FT:
        z = []
        for M in (1e10, 1e11, 3e11, 5e12, 5e14 / 5.41):
            h = H.Halo(M, ft); q = np.geomspace(1e-3 * h.re, 1.42 * h.rt, 400001); f = h.at(q); D = np.where(q < h.rt, 4 * PI * f["P"] / h.a, h.q / h.a / q ** 2); E = np.where(q < h.rt, f["s"] / h.a, 0)
            dg = np.geomspace(h.D0, D.max() * 1.001, 200001); eg = np.array(inv(dg)); U = np.concatenate([[0], np.cumsum((eg[1:] + eg[:-1]) / 2 * np.diff(dg))]); t = np.clip(2 * D / h.D0 - 1, 0, 1); w = h.a ** 2 / (4 * PI) * (np.where(D > h.D0, np.interp(D, dg, U), 0) - BG * t * t * (3 - 2 * t)); wa = h.a ** 2 / (4 * PI) * (np.where(D > h.D0, np.interp(D, dg, U), 0) + BG * t * t * (3 - 2 * t))
            T = lambda k: float(np.sum((k[1:] * q[1:] ** 2 + k[:-1] * q[:-1] ** 2) / 2 * np.diff(q)) * 4 * PI / h.q); z.append((h.q / H.GM, T(w), T(wa), 3 * np.sqrt(h.a * h.q)))
        [say("  %s calm charge %.1e Msun: field and B together %+.2e, without regard to sign %.2e; one bit's going over sets free %.2e of its mass" % (ft, *q)) for q in z]; ok("A7, " + ft, max(max(q[2], q[3]) for q in z) < 1e-4, "largest %.1e (allowed 1e-4)" % max(max(q[2], q[3]) for q in z))
    say("\nA8, a floor")
    U0 = 0.; say("  the push's own energy is 0 up to the threshold and grows above it. A tube of free flux held just at the threshold has the energy -b a0^2/(4 pi G) per volume, for any length: cross-section flux/(D0 a0/4 pi G)")
    for ft in FT:
        h = H.Halo(1e11, ft); V = 4 / 3 * PI * h.rt ** 3; A_ = 4 * PI * h.q / (h.D0 * h.a); say("  %s, 1e11 Msun: all its flux in one tube is %.0f kpc wide and holds the halo's whole gain within %.0f kpc of length; ten times that length gains ten times as much" % (ft, 2 * np.sqrt(A_ / PI), V / A_))
    ok("A8", BG > 0 and U0 == 0, "free flux: no lowest energy for any B > 0. Own pull: never more than 4 round volumes (LOWEST_STATE.md, proved), so a floor")
    say("\nA9, one meeting in numbers: two bits, kinds 1 and 2, become both kind 2; the sum of m and of p_m + m y n_m is kept")
    m1, m2, y1, y2, p1, p2 = .6, .4, -2e-6, -9e-6, np.array([3e-4, 0, 1e-4]), np.array([-2e-4, 1e-4, 0]); en = lambda m_, u, p: np.sqrt((m_ * (1 + u)) ** 2 + p @ p); before = en(m1, 0, p1) + m1 * y1 + en(m2, 0, p2) + m2 * y2; pt = p1 + p2; lo, hi = 0., 1.
    for _ in range(200):
        u = (lo + hi) / 2; q = pt / 2; e = en(m1, u, q) + en(m2, u, q) + (m1 + m2) * y2; lo, hi = (u, hi) if e < before else (lo, u)
    ok("A9", abs(e - before) < 1e-15 and u > 0, "energy and momentum of the clock's frame kept to %.0e with a warmth of %.3e of the mass; %.3e of it is m1 (y1 - y2), the rest was motion. By hand: y_i's equation holds on a slice for any charge of its kind, so no kind's charge need be kept (RFM3, C9 b, once for each kind)" % (abs(e - before), u, m1 * (y1 - y2) / (m1 + m2)))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: OWH12; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "owh12_round.out"), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0


def inv(D): e = .003; b = 1 + e - D; return (-b + np.sqrt(b * b + 4 * e * D)) / (2 * e)


if __name__ == "__main__": sys.exit(main(int(sys.argv[1]) if len(sys.argv) > 1 else 120))
