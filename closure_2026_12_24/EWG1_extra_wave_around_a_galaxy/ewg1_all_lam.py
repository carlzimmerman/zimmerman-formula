#!/usr/bin/env python3
"""EWG1, E1 for every lam and E3 (FROZEN_CRITERIA.md 27cac0bffa, DEPARTURES.md D2): short ripples in every direction on a halo that is truly at rest.
  python3 -B ewg1_all_lam.py -> ewg1_all_lam.out
Gravity and the plain weight and motion of all matter do not know the clock: call the times otherwise and nothing changes. So the ripple of the clock, tau = t + pi, meets only what does know it: the push, the charge's
coupling m (f y + kap) n_m dx^m, and lam theta^2. That is where the matter terms of the frozen patch in ewg1_every_direction.py cancel. Left out: the answer of metric and matter to the ripple, of relative size
G P^2/(K k^2) = 1e-14 and 4 pi G rho/|omega^2|. c = 1. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
import ewg1_round_galaxy as E2
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; PI = np.pi
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
def derive():
    t, x, z, e, w, k = sp.symbols("t x z e w k"); s0, P, K, F0, sn, cs, Y, kap, rc, rs, lam, G = sp.symbols("s0 P K F0 sn cs Y kap rho_c rho_s lam G", positive=True); u, pi = sp.Function("u")(t, z), sp.Function("pi")(t, z); X = (t, x, z); g = sp.diag(-1, 1, 1)
    cut = lambda q: sum(sp.expand(q).coeff(e, i) * e ** i for i in range(3)); tau = t + e * pi; d = [sp.diff(tau, a) for a in X]; q = sp.expand(d[0] ** 2 - d[1] ** 2 - d[2] ** 2) - 1; root = cut(1 - q / 2 + sp.Rational(3, 8) * q ** 2)       # 1/sqrt(-(d tau)^2)
    n = [cut(-a * root) for a in d]; nu = [-n[0], n[1], n[2]]; y = Y + s0 * (sn * x + cs * z) + e * u; dy = [sp.diff(y, a) for a in X]; along = cut(sum(a * b for a, b in zip(nu, dy))); D = [cut(dy[i] + n[i] * along) for i in range(3)]
    size = cut(-D[0] ** 2 + D[1] ** 2 + D[2] ** 2); v = sp.expand((size - s0 ** 2) / s0 ** 2); ds = cut(s0 * (v / 2 - v ** 2 / 8)); y0 = Y + e * u                                                                             # y itself is read at the ripple's own place
    L = F0 + P * ds + K * ds ** 2 / 2 + (rc * (y0 + kap) + rs * kap) * n[0] - lam * sum(sp.diff(nu[i], X[i]) for i in range(3)) ** 2 / (16 * sp.pi * G); L2 = sp.expand(sp.expand(L).coeff(e, 2).doit()).subs({sn: sp.sqrt(1 - cs ** 2)})
    q1, q2, p1, p2 = sp.symbols("q1 q2 p1 p2"); W = sp.exp(sp.I * (k * z - w * t)); V = sp.exp(-sp.I * (k * z - w * t)); av = sp.expand(sp.expand(L2.subs({u: q1 * W + q2 * V, pi: p1 * W + p2 * V}).doit())); av = av.coeff(W, 0) if av.has(W) else av
    av = sp.expand(sp.powsimp(sp.expand(av))); zero = {t: 0, z: 0}
    pick = lambda a, b: sp.simplify(sum(term for term in sp.Add.make_args(av) if sp.degree(term, a) == 1 and sp.degree(term, b) == 1).subs(zero)); M = sp.Matrix([[pick(q2, q1), pick(q2, p1)], [pick(p2, q1), pick(p2, p1)]]); M = sp.Matrix([[M[0, 0] / (q1 * q2), M[0, 1] / (q2 * p1)], [M[1, 0] / (p2 * q1), M[1, 1] / (p1 * p2)]])
    W2 = sp.Symbol("W2"); sol = sp.solve(sp.expand(M.det()).subs(w, sp.sqrt(W2)), W2); want = (K * cs ** 2 + P / s0 * (1 - cs ** 2)) * k ** 2 / (P * k * cs) ** 2 * (P * s0 * cs ** 2 - rc * (Y + kap) - rs * kap - lam * k ** 2 / (8 * sp.pi * G)) * k ** 2
    return len(sol) == 1 and sp.simplify(sol[0] - want / 1) == 0, sol, want
def omega2(a, E, rc, rs, y, kap, lam, cos, wave):
    """omega^2 in 1/s^2; a = a0 as 1/kpc, densities in Msun/kpc^3, wave in kpc. With the metric's answer lam stands as lam/(1 + 3 lam/2), as the full action of E1 gives"""
    P, s = a * E2.flux(E) / (4 * PI), a * E; K = E2.stiff(E) / (4 * PI) * cos ** 2 + P / s * (1 - cos ** 2); k = 2 * PI / wave; return K * k ** 2 / (P * cos) ** 2 * (P * s * cos ** 2 - E2.GM * (rc * (y + kap) + rs * kap) - lam / (1 + 1.5 * lam) * k ** 2 / (8 * PI)) * (E2.C_ / E2.KPC) ** 2
if __name__ == "__main__":
    say("EWG1, E1 for every lam, and E3"); good, sol, want = derive(); ok("by computer algebra", good, "one extra motion, omega^2 = K k^2/(P k_e)^2 [P s0 k_e^2 - (rho_calm (y + kap) + rho_stirred kap) k^2 - lam k^4/(8 pi G)], K = K_long cos^2 + (P/s0) sin^2, k_e = k cos: the part along the flux")
    say("    y is counted from its even value far outside, where the push is off; kap is the even field of RFM3, between -8.8e-7 and 0 today"); a = E2.FOOT["canonical"] / E2.C_ ** 2 * E2.KPC; c45, c80 = np.cos(np.radians(45)), np.cos(np.radians(80))
    say("\nthe same patch as ewg1_every_direction.py and the second worker (E = 0.3, calm 3e6, stirred 1e6 Msun/kpc^3)"); dif = []
    for lam, wl, c, them, who in ((1e-3, 100, 1, -7.8805e-15, "second worker"), (1e-3, 10, c45, -1.8113e-10, "second worker"), (1e-3, 1, c80, -3.370e-5, "second worker"), (1e-3, 10, 1, -7.8804e-11, "E1, full action"), (1e-3, 10, c80, -3.37e-9, "E1, full action"), (1e-3, 1, c45, -1.8113e-6, "E1, full action"), (1e-9, 100, 1, -7.927e-21, "second worker"), (1e-9, 10, c45, -1.814e-16, "second worker"), (1e-9, 1, c80, -3.375e-11, "second worker"), (1e-12, 10, c45, -1.81452e-19, "second worker")):
        o = omega2(a, .3, 3e6, 1e6, 0., 0., lam, c, wl); dif.append(abs(o / them - 1)); say("  lam %-6g wave %-4g kpc angle %2.0f:  %-12.5g  %s %-12.5g  ratio %.4f" % (lam, wl, np.degrees(np.arccos(c)), o, who, them, o / them))
    o = (omega2(a, .3, 3e6, 1e6, 1e-6, 0., 0., c45, 10) - omega2(a, .3, 3e6, 1e6, -1e-6, 0., 0., c45, 10)) / 2; them = (-1.70624e-21 - 1.61049e-21) / 2; dif.append(abs(o / them - 1)); say("  lam 0, 10 kpc, 45: what y = 1e-6 adds:  %.5g  second worker %.5g  ratio %.4f. (What is left at y = 0, a few e-23, is the falling of the worker's patch and is not there in a halo at rest)" % (o, them, o / them)); ok("the two ways agree", max(dif) < .1, "worst difference %.1f per cent, 10 allowed" % (100 * max(dif)))
    for ft in E2.FOOT:
        for Mb, rh in ((1e10, 3.), (1e11, 6.)):
            g = E2.Galaxy(Mb, ft, rh); say("\n%s, %g Msun of ordinary matter, calm charge at rest to %.1f kpc: lam = 0, ripples of 10 kpc. Time to grow by e in years, or r: rings with negative energy" % (ft, Mb, g.re)); say("  r/kpc   E = pull/a0   y        kap = 0: 0, 45, 80 degrees         kap = -8.8e-7: 0, 45, 80 degrees      largest angle to the flux that still rings (kap = 0)")
            for f_ in (.02, .1, .3, .5, .8, .98, 1.2):
                r = np.array([f_ * g.re]); b = {k_: float(np.ravel(v)[0]) for k_, v in g.at(r).items()}; rc = b["cal"] / (4 * PI * r[0] ** 2) / E2.GM; row = []
                for kap in (0., -8.8e-7):
                    for c in (1., c45, c80): o = omega2(g.a, b["x"], rc, 0., b["y"], kap, 0., c, 10.); row.append("%.3g" % (1 / np.sqrt(-o) / E2.YR) if o < 0 else "r")
                lim = b["cal"] * b["y"] / (4 * PI * r[0] ** 2) / (b["s"] * b["p"]); say("  %-7.2f %-12.3f  %-8.2g %-33s  %-37s  %s" % (r[0], b["x"], b["y"], "  ".join("%-9s" % q for q in row[:3]), "  ".join("%-9s" % q for q in row[3:]), "none" if lim >= 1 else "%.0f" % np.degrees(np.arccos(np.sqrt(lim)))))
            r = np.array([.9 * g.re]); b = {k_: float(np.ravel(v)[0]) for k_, v in g.at(r).items()}; top = b["p"] * b["s"] * 8 * PI
            say("  E3: at lam = 0 some direction grows at every place that holds calm charge with y + kap above 0, so no lam from 0 up keeps all ripples still. Along the flux at %.0f kpc, where lam = 0 does ring, lam must stay below %.0e for ripples of 1 kpc and %.0e for 1 pc" % (r[0], top / (2 * PI) ** 2, top / (2 * PI / 1e-3) ** 2))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: EWG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    open(os.path.join(HERE, "ewg1_all_lam.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
