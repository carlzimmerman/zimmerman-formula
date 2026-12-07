#!/usr/bin/env python3
"""MAS2 diagnosis (POST RESULT, not graded): is the quadrature's in-body spike (Q3: 2.33 a0 at 4e-4 from a member's
centre, against the grid's 1.775) real in the softened-body model, or numerical?
(a) radial scan: max |extra| on spheres of radius r around member 0 of MAS1's E0 best, quadrature with the inner
    cutoff lowered 300x (rmin 1e-6), 150 directions per sphere;
(b) cross-engine at the same points: quadrature vs FFT engine v2 (n 160) at grid points within 0.3 of member 0, for
    eps 0.05 (as MAS1) and eps 0.15 (core resolved by the grid: 6 spacings).
Adopts nothing."""
import json, os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import mas2, mas1_d1

D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
c = D1["E0"]["cfg"]; pos = np.array(c["pos"]); m = np.array(c["m"])
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# (a)
SKIP_A = "--skip-a" in sys.argv
eps = np.full(6, 0.05)
q = mas2.Quad(1e-6, 2e3, 20, 2000)
qref = mas2.quads(pos, 1.0)
dirs = mas2.fib(150, np.eye(3))
x0 = pos[0]
P("(a) member 0 at", np.round(x0, 4), "m", round(m[0], 1), "eps 0.05; max over 150 directions on each sphere")
for r in (() if SKIP_A else (1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15)):
    vals = np.array([np.linalg.norm(q.extra(x0 + r * u, pos, m, eps)) for u in dirs])
    k = int(np.argmax(vals))
    v2 = np.linalg.norm(qref.extra(x0 + r * dirs[k], pos, m, eps))
    P(f"  r {r:<7g} max {vals.max():.4f}  min {vals.min():.4f}  (frozen-cutoff engine at the argmax {v2:.4f})  dir {np.round(dirs[k], 3).tolist()}")
if not SKIP_A:
    v_c = np.linalg.norm(q.extra(x0, pos, m, eps)); P(f"  centre: {v_c:.4f}")
# (b)
for e in (0.05, 0.15):
    eps = np.full(6, e)
    A, at, (X, Y, Z, ex, ey, ez) = mas1_d1.extra_field_v2([tuple(p) for p in pos], m, list(eps), None, 160, 4.0)
    d2 = (X - x0[0]) ** 2 + (Y - x0[1]) ** 2 + (Z - x0[2]) ** 2
    idx = np.argwhere(d2 <= 0.5 ** 2)
    rng = np.random.default_rng(1); sel = idx[rng.choice(len(idx), size=min(60, len(idx)), replace=False)]
    qq = mas2.Quad(1e-6, 2e3, 20, 2000)
    diffs = []; rows = []
    for i, j, k in sel:
        xg = np.array([X[i, j, k], Y[i, j, k], Z[i, j, k]])
        vf = np.array([ex[i, j, k], ey[i, j, k], ez[i, j, k]])
        vq = qq.extra(xg, pos, m, eps)
        diffs.append(np.linalg.norm(vq - vf)); rows.append((math.sqrt(d2[i, j, k]), np.linalg.norm(vf), np.linalg.norm(vq)))
    diffs = np.array(diffs); rows = np.array(rows)
    inner = rows[:, 0] < 2 * e
    fmt = lambda a: f"{a.max():.4f}" if a.size else "none"
    k = int(np.argmax(diffs))
    P(f"(b) eps {e}: {len(sel)} grid points within 0.5 of member 0: max |quad - FFT| {diffs.max():.4f}, median {np.median(diffs):.4f};"
      f" inside 2 eps ({int(inner.sum())} pts) max {fmt(diffs[inner])}, outside max {fmt(diffs[~inner])};"
      f" worst point at r {rows[k,0]:.3f}: FFT {rows[k,1]:.4f}, quad {rows[k,2]:.4f}")
TAGD = "mas2_diag_core_b" if SKIP_A else "mas2_diag_core"
json.dump({"lines": out}, open(os.path.join(HERE, TAGD + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAGD + ".out"), "w").write("\n".join(out) + "\n")
