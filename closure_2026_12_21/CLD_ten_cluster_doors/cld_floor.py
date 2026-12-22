#!/usr/bin/env python3
"""CLD floor check: rule 5 as written can only be wrong from below. Is any cluster row, or all of them together, below the floor (5.41 x the baryons still held), on the CORRECTED rows of cld_combine.py?
Written after Carl's decision of 2026-12-21 (ba96ff6f2e) and after CLD01 (which tested JCF1's uncorrected rows: joint p 0.83 / 0.93 by row). Lines, fixed here before the run: a row FAILS at -2 sigma with every error in; jointly FAILS at p < 0.05.
Joint test: chi-square to the nearest point with every row at or above zero, p from draws at the floor itself (the hardest case).   python3 -I cld_floor.py -> cld_floor.out
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing, moves no gate word."""
import os, sys, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from concurrent.futures import ProcessPoolExecutor; import numpy as np; from scipy.optimize import nnls; import cld_combine as K
OUT = []; ALL = ("c03", "c06", "c07", "c09"); HEAVY = ("LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"); XN = K.CJ.XN if hasattr(K.CJ, "XN") else 5.2715
def P(s): print(s, flush=True); OUT.append(s)
def floor(rt, C, n=4000, seed=5):
    L = np.linalg.cholesky(np.linalg.inv(C)).T; t = nnls(L, L @ rt)[1] ** 2; g = np.random.default_rng(seed).multivariate_normal(np.zeros(len(rt)), C, n); s = np.array([nnls(L, L @ x)[1] ** 2 for x in g]); return t, float((s >= t).mean())
def heavy(o):
    i = [o["names"].index(k) for k in HEAVY]; Ci = np.linalg.inv(o["C"][np.ix_(i, i)]); w = Ci.sum(0) / Ci.sum(); return float(w @ o["rt"][i]), 1 / math.sqrt(Ci.sum())
def cell(job):
    t, m, foot, d, k = job; r = []
    for h in K.H:
        o = K.run(m, foot, h, **k); rt = o["rt"] + d; T, p = floor(rt, o["C"]); z = rt / o["err"]; j = int(np.argmin(z)); a, s = heavy(o); r.append((T, p, o["names"][j], z[j], a + d, s))
    return r, f"{t:58s} joint p {r[0][1]:.2f} / {r[1][1]:.2f}; lowest row {r[0][2]} {r[0][3]:+.1f} / {r[1][2]} {r[1][3]:+.1f} sigma; five heavy samples together {r[0][4]:+.3f} +- {r[0][5]:.3f} / {r[1][4]:+.3f} +- {r[1][5]:.3f} dex: {'FLOOR HOLDS' if min(x[1] for x in r) >= .05 and min(x[3] for x in r) > -2 else 'FALLS BELOW THE FLOOR'}"
if __name__ == "__main__":
    A = dict(on=ALL); JOBS = [("known answer: JCF1's rows as published (CLD01: 0.83 / 0.93)", "formb", "canonical", 0., dict(on=(), fixA=False, gal=False))] + [(f"form B {f}, every supported correction, 18 rows", "formb", f, 0., A) for f in ("canonical", "alt")] + [("standard cosmology, no baryon loss below 10 %, 18 rows", "lcdm", "canonical", 0., A), ("form B, without the galaxy motions", "formb", "canonical", 0., dict(A, gal=False)), ("form B, X-COP and the other JCF1 errors not corrected", "formb", "canonical", 0., dict(A, fixA=False)), ("form B, with CLD08's stars", "formb", "canonical", 0., dict(A, star=True))]
    for q in (1.10, 1.15, 1.25): d = -math.log10((1 + XN * q) / (1 + XN)); JOBS.append((f"   cold share {round((q - 1) * 100)} % too high ({-d:.3f} dex)", "formb", "canonical", d, A))
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(cell, JOBS))
    P("floor check on the corrected rows; h 0.672 / 0.686"); P(R[0][1]); a = R[0][0]; P("   " + ("PASS" if abs(a[0][1] - .83) < .03 and abs(a[1][1] - .93) < .03 else "FAIL")); [P(t) for _, t in R[1:7]]
    P("power: the same test with the prediction raised on every row"); [P(t) for _, t in R[7:]]
    for i, h in enumerate(K.H): a, s = R[1][0][i][4:]; u = a + 1.645 * s; P(f"   h {h}: heavy clusters allow at most {max(0., 1 - 1 / (((1 + XN) * 10 ** u - 1) / XN)) * 100:.0f} % of their baryons lost (95 %, one-sided, held against fallen in)")
    open(os.path.join(HERE, "cld_floor.out"), "w").write("\n".join(OUT) + "\n")
