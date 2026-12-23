#!/usr/bin/env python3
"""GSH1, after the fact: could an outside pull (the external field of the law's own action) make the gas-share miss? How strong would it have to be, and what would it do to the level? Changes no word.
python3 -B gsh1_outside.py   e = Newtonian outside pull over a0 in the law's function; the actual pull is e nu(e) a0. Form B's adopted rules have no outside pull; its action's static equation has.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, math; sys.dont_write_bytecode = True
import gsh1_edge_after as Q, gsh1_edge as E, numpy as np
A, P, L10, fit, sh = Q.A, Q.P, Q.L10, Q.fit, Q.sh; S = P.Out(); plain = P.law; MU, WT = np.polynomial.legendre.leggauss(16); nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-12))
def quad(e): return lambda b, r, a0: np.sqrt(b * nu(np.hypot(np.asarray(b) / r / a0, e)))
def angle(e):
    """the record's own prescription: pull along the radius, averaged over the direction of the outside pull"""
    def f(b, r, a0):
        y = np.asarray(b, float) / r / a0; g = np.zeros(np.shape(y))
        for m, w in zip(MU, WT): t = np.sqrt(y * y + e * e + 2 * y * e * m); g = g + 0.5 * w * nu(t) * (y + e * m)
        return np.sqrt(np.maximum(g, 1e-12) * r * a0)
    return f
t = A.sample(); G = Q.fresh(); SP = E.prep(E.sparc()); S.L.clear(); S(f"new discs of FASHI {len(t['v'])}, fresh rotation curves {len(G)}, SPARC {len(SP)}. Median Newtonian outside pull of SPARC galaxies in Chae et al. 2021 (their larger reading): e = 0.006, so 0.08 a0")
for ft in P.A0:
    a0 = P.A0[ft]
    for lab, rule in (("quadrature", quad), ("angle mean", angle)):
        for e in (0.0, 0.006, 0.02, 0.04, 0.06, 0.08, 0.15):
            if e == 0 and lab != "quadrature" or (lab == "angle mean" and ft == "alt"): continue
            P.law = rule(e) if e else plain; y = t["v"] - A.fore(t, "law", a0); a, b = E.misses(G, "law", a0); c, d = E.misses(SP, "law", a0); S(f"[{ft:9s}] {lab} e {e:.3f} (actual {e * nu(e) if e else 0:.2f} a0): FASHI middle miss {np.median(y):+.3f}, slope {A.beta(y, t['x'], t['mb']):+.3f} | fresh curves: edge {np.median(a):+.3f} slope {sh(*fit(a, G))}, inside {np.median(b):+.3f} slope {sh(*fit(b, G))}, edge minus inside {sh(*fit(a - b, G))} | SPARC: edge {np.median(c):+.3f} slope {sh(*fit(c, SP))}, edge minus inside {sh(*fit(c - d, SP))}")
P.law = plain; gx = lambda H: np.array([(g["st"] + g["gs"])[-1] / g["r"][-1] / P.A0["canonical"] for g in H]); S(f"Newtonian pull of the disc itself at its edge, over a0 (16, 50, 84 per cent): fresh {np.percentile(gx(G), (16, 50, 84)).round(3)}, SPARC {np.percentile(gx(SP), (16, 50, 84)).round(3)}; goes with gas share by {sh(*fit(L10(gx(G)), G))} dex per dex (fresh), {sh(*fit(L10(gx(SP)), SP))} (SPARC)")
def lik(res, k=1.0):
    """robust -2 ln L of misses with their own scatter: Student's t with 4 degrees of freedom, scatter free"""
    best = 1e9
    for s_ in np.geomspace(0.02, 0.2, 60): best = min(best, float((2 * np.log(s_) + 5 * np.log1p((res / s_) ** 2 / 4)).sum()))
    return best
S("Which describes the edges of measured curves better? -2 ln L against the plain law (below zero is better); an outside pull e, or a miss that goes with gas share, k dex per dex. A free level in every case, or none")
for ft in P.A0:
    a0 = P.A0[ft]
    for lab, H in (("fresh", G), ("SPARC", SP), ("both", G + SP)):
        x = np.array([g["x"] for g in H]); es = np.r_[0, np.geomspace(0.004, 0.2, 18)]; Y = []
        for e in es: P.law = quad(e) if e else plain; Y.append(E.misses(H, "law", a0)[0])
        P.law = plain; ks = np.linspace(-0.2, 0.1, 61); lv = np.linspace(-0.08, 0.08, 33)
        for free in (0, 1):
            L = lv if free else [0.0]; e_ = np.array([min(lik(y - l) for l in L) for y in Y]); k_ = np.array([min(lik(Y[0] - k * x - l) for l in L) for k in ks]); b = np.array([[min(lik(y - k * x - l) for l in L) for k in ks[::4]] for y in Y[::3]]); i, j = np.unravel_index(b.argmin(), b.shape); c = e_[0]; ok = es[e_ < e_.min() + 4]
            S(f"[{ft:9s}] {lab:5s} n {len(H)}, {'level free' if free else 'level fixed'}: outside pull best e {es[e_.argmin()]:.3f} ({e_.min() - c:+.1f}; within 2 errors {ok.min():.3f} to {ok.max():.3f}), gas share best k {ks[k_.argmin()]:+.3f} ({k_.min() - c:+.1f}), both e {es[::3][i]:.3f} k {ks[::4][j]:+.2f} ({b.min() - c:+.1f})")
open(os.path.join(Q.HERE, "gsh1_outside.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
