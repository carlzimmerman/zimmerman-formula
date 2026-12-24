"""GPN1, a look with no vote, after the lanes: stars heavier than listed at every gas share (SWJ1: about 0.2 dex) and a smaller a0 (CIG2's light: 0.6). Does the discs' trend go away, and do small gas-rich discs allow it?
python3 -W ignore -B gpn1_heavy_stars.py -> gpn1_heavy_stars.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WOG1_does_gas_count")); import numpy as np
OWN = HERE; from wog1 import *; OUT = []; HERE = OWN
def P(s=""): print(s, flush=True); OUT.append(s)
F, A, S = widths(), widths(True), curves(); K = 3.0857e16 / 1e6 * 1e3      # m/s^2 to km^2/s^2/kpc
def look(t, a, s, e=.12): f = fore(t, a * 1e-10 * 3.0857e13, 1., e, s=s); return t["v"] - f
P("miss = log speed seen less the law's. discs' trend: slope on x (listed) at equal listed mass; levels: middle miss by listed ordinary mass"); P("%-22s %5s | %-7s %-7s | %-38s | %-30s | %s" % ("stars heavier by, dex", "a0", "FASHI", "ALFALFA", "FASHI middle miss, log M 9-9.5 9.5-10 10-10.5 10.5-11 11-11.5", "SPARC thirds of mass", "spread of the FASHI levels"))
L10_ = np.log10
for s in (0., .1, .2, .3):
    for a in (.4, .6, .8, .936, 1.131):
        y, z, q = look(F, a, s), look(A, a, s), look(S, a, s); al = np.ones(len(y), bool); b1 = Q.beta(y, F["x"], F["mb"]); b2 = Q.beta(z, A["x"], A["mb"]); lv = [np.median(y[(F["mb"] >= m) & (F["mb"] < m + .5)]) for m in (9., 9.5, 10., 10.5, 11.)]; th = np.percentile(S["mb"], (0, 33, 67, 100)); sp = [np.median(q[(S["mb"] >= u) & (S["mb"] <= v)]) for u, v in zip(th[:-1], th[1:])]
        P("%-22.1f %5.3f | %+.3f  %+.3f  | %s | %s | %.3f" % (s, a, b1, b2, " ".join("%+.3f" % v for v in lv), " ".join("%+.3f" % v for v in sp), np.std(lv)))
g = S["mg"] - S["ms"] > .3; P("SPARC discs with gas over twice the stars: %d; a0 that puts their middle on the law, for stars heavier by 0 / 0.1 / 0.2 / 0.3: %s" % (g.sum(), " / ".join("%.2f" % np.interp(0, [-np.median(look(S, a, s)[g]) for a in np.linspace(.3, 2.5, 45)], np.linspace(.3, 2.5, 45)) for s in (0., .1, .2, .3)))); h = S["mg"] - S["ms"] < -.6
P("SPARC discs with gas under a quarter of the stars: %d; the same: %s" % (h.sum(), " / ".join("%.2f" % np.interp(0, [-np.median(look(S, a, s)[h]) for a in np.linspace(.3, 2.5, 45)], np.linspace(.3, 2.5, 45)) for s in (0., .1, .2, .3))))
rg = np.random.default_rng(3)
def one(g, s): n = np.flatnonzero(g); A_ = np.linspace(.3, 3, 28); Y = np.array([look(S, a, s) for a in A_]); r = [np.interp(0, [-np.median(Y[k][i]) for k in range(28)], A_) for i in (rg.choice(n, len(n)) for _ in range(200))]; return np.std(r)
P("errors by drawing the discs again, stars as listed / 0.2 heavier: gas-rich %.2f / %.2f, star-rich %.2f / %.2f" % (one(g, 0), one(g, .2), one(h, 0), one(h, .2)))
P("GPN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "gpn1_heavy_stars.out"), "w").write("\n".join(OUT) + "\n")
