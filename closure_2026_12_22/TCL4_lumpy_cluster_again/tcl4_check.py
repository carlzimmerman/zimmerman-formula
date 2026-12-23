"""TCL4 known answers (a) to (d), section 5 of FROZEN_CRITERIA.md (ed614c371e). python3 -W ignore -B tcl4_check.py -> tcl4_check.out; exit 1 on a FAIL.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q
LG, bad = [], 0
def P(ok, s):
    global bad; bad += not ok; s = ("PASS " if ok else "FAIL ") + s; print(s, flush=True); LG.append(s)
for k in Q.KD:
    for s in (11, 12): i = Q.field(k, s)[5]; w = [c[1] for c in Q.CONDS]; P(max(abs(a - b) for a, b in zip(i["got"], w)) < 1e-6, "(a) %s seed %d: mean excess in the two balls %.6f, %.6f; wanted %.6f, %.6f; the free draw had %.2f, %.2f, spread %.2f, %.2f" % (k, s, *i["got"], *w, *i["drawn"], *i["sigma"]))
L = Q.L3()
for k in Q.KD: a = L.lumpy(k, 2); b, _ = Q.start(k, 2, "old", ((1., 1.686),)); e = [float(np.abs(a[j] - b[j]).max() / np.abs(a[j]).max()) for j in (0, 1, 2)]; P(max(e) < 1e-9 and (a[3] == b[3]).all(), "(b) %s: with the old condition and fine part, places, speeds and masses of TCL3's start 2 within %.0e of the largest" % (k, max(e)))
rng = np.random.default_rng(5); N = 4000000
for k in Q.KD:
    r = np.geomspace(1e-3, 2000, 200001); r = np.interp(rng.random(N), np.r_[0, Q.shape(k, r)], np.r_[0, r]); u = rng.uniform(-1, 1, N)
    for s, d in ((1., 0.), (1., 50.), (1., 100.), (1.5, 50.), (1., 180.)): v = float((r * r / s / s + d * d - 2 * r / s * d * u < 1e4).mean()); f = Q.share_off(k, d, 100., s); P(abs(f / v - 1) < .01, "(c) %s: ordinary mass within 100 kpc of a place %g kpc off, body stretched by %.2f: formula %.6f, sampling %.6f" % (k, d, 1 / s, f, v))
import tcl4_grid as Y
D = os.path.dirname(Q.BIG) + "/tcl3/runs/"; J = json.load(open(Q.HERE + "/../TCL3_lumpy_cluster/tcl3_grade.json")); ob = Y.observed()
for f in Q.FT:
    for t in (0, 2): O = {k: [Q.read(json.load(open(D + "%s_%s_t%g_s%d.json" % (k, f, t, s))), f) for s in (1, 2)] for k in Q.KD}; K = [max(Q.ln(o["qt"][:, 1].mean()) for o in O[k]) for k in Q.KD]; z = Y.score(ob, f, *K); P(abs(z[0] - J["%s|%g" % (f, t)]["C"]) < .05, "(d) TCL3's runs, body as centre, %s, tau %s: C %.2f, its page %.2f" % (f, t or "none", z[0], J["%s|%g" % (f, t)]["C"]))
LG.append("TCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(Q.HERE + "/tcl4_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
