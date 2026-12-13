#!/usr/bin/env python3
"""QW5_CARRIER_DYN W5 - the six W1 CENTRAL controls, on both footings separately.

The projection is the record's own: astra_63_push/population.py and response.py are
run UNCHANGED into a scratch directory outside the repository; nothing here
re-implements the surveys.  This script only (a) validates the rebuilt machinery
against the committed numbers and (b) projects dynamic carrier profiles through
the rebuilt linear response.

Machinery control (frozen): base chi2 and the committed shells.json table at
m = 0.9 and 1.0 must reproduce the committed chi2 to relative <= 1e-6 and all five
group z to <= 1e-6.  A row PASSES iff chi2(p >= 0.01 on 48 points) and all five
group |z| <= 2, on that footing alone.

Scored profiles:
  P1  the benchmark (mu = 198/Mpc) held family: no member reaches turnaround, so
      every member projects to a central mass; the family is the one-parameter
      ray  base + s * sum_b cols[b][:,0]  (s = carrier mass in units of X per body),
      and the best s is reported as an exclusion bound (the family's chi2 minimum).
  P2  the record-amplitude matched-donor member (mu from W3c, descriptive), its
      11-shell increments at the frozen node applied to every body.

Run: python3 -B scripts/qw5_score.py [scratch_dir_with_responses.npz]
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as CHI2

T0 = time.time()
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


SCORE = Path(sys.argv[1]) if len(sys.argv) > 1 else LANE / "_scratch" / "score"
NPZF = SCORE / "responses.npz"
assert NPZF.is_file(), f"missing {NPZF.name}; run population.py and response.py into the scratch dir first"
d = dict(np.load(NPZF))
KEYS = ["c|canonical", "c|alt", "m|canonical", "m|alt", "p|canonical", "p|alt"]
GROUPS = ["G100", "G200", "G300", "G1M", "G3M"]
C2MAX = float(CHI2.isf(0.01, 48))
DATA, COV, IDX = d["data"], d["cov"], d["idx"]
SHELLS_COMMITTED = json.loads((REPO / "astra_63_push" / "shells.json").read_text())
RESROW = json.loads((REPO / "astra_63_push" / "compensated_results.json").read_text())["rows"]
VAR = json.loads((REPO / "astra_63_push" / "variants.json").read_text())


def whitener(ix):
    return np.linalg.cholesky(COV[np.ix_(ix, ix)])


W_ALL = whitener(IDX)
W_GRP = {g: whitener(d[g]) for g in GROUPS}


def grade(model):
    r = np.linalg.solve(W_ALL, (DATA - model)[IDX])
    c = float(r @ r)
    z = {}
    for g in GROUPS:
        a = np.linalg.solve(W_GRP[g], model[d[g]])
        b = np.linalg.solve(W_GRP[g], (DATA - model)[d[g]])
        z[g] = float(a @ b / np.linalg.norm(a))
    return dict(chi2=c, p=float(CHI2.sf(c, 48)), z=z,
                passed=bool(CHI2.sf(c, 48) >= 0.01 and max(abs(v) for v in z.values()) <= 2.0))


def model_of(key, weights_by_body):
    """base + sum_b cols[b][:, :n] . w_b  (w_b in units of one X M_b per body)."""
    cols = d[key + "cols"]
    base = d[key + "base"]
    n = weights_by_body.shape[1]
    add = np.einsum("brj,bj->r", cols[:, :, :n], weights_by_body)
    return base + add


P("=" * 100)
P("QW5_CARRIER_DYN  W5 machinery control (rebuilt response vs the committed record)")
P("=" * 100)
BASE_EXP = {}
ok_ctrl = True
for key in KEYS:
    base = d[key + "base"]
    g = grade(base)
    exp = RESROW[key]["static"]  # not the chi2; use variants.json
    c_exp = VAR[key]["base"]["chi2"]
    z_exp = VAR[key]["base"]["group_z"]
    dc = abs(g["chi2"] - c_exp) / max(abs(c_exp), 1.0)
    dz = max(abs(g["z"][k] - z_exp[k]) for k in GROUPS)
    ok = dc <= 1e-6 and dz <= 1e-6
    ok_ctrl &= ok
    BASE_EXP[key] = dict(chi2=c_exp, group_z=z_exp)
    P(f"   base {key:12s} chi2 {g['chi2']:.8f} vs committed {c_exp:.8f} (rel {dc:.2e}) ; max dz {dz:.2e} "
      f"{'PASS' if ok else 'FAIL'}")
P("")
P("committed shells.json table (uniform, per mass bin) at m = 0.9 and 1.0:")
global W_CTRL
W_CTRL = {}
for key in KEYS:
    lg = d[key + "lg"]
    cuts = d["cuts"]
    tbl = np.array(SHELLS_COMMITTED) / 0.8
    j = np.searchsorted(cuts, lg)
    j = np.clip(j, 0, len(tbl) - 1)
    rows = tbl[j]
    w11 = np.concatenate([rows, np.zeros((rows.shape[0], 6))], axis=1)
    for m in (0.9, 1.0):
        g = grade(model_of(key, m * w11))
        c_exp = (VAR[key]["chi2_polynomial"][0] * m * m + VAR[key]["chi2_polynomial"][1] * m
                 + VAR[key]["chi2_polynomial"][2])
        dc = abs(g["chi2"] - c_exp) / abs(c_exp)
        W_CTRL[(key, m)] = g
        ok_ctrl &= dc <= 1e-6
        P(f"   {key:12s} m={m:.1f} chi2 {g['chi2']:.8f} vs committed {c_exp:.8f} (rel {dc:.2e}) "
          f"{'PASS' if dc <= 1e-6 else 'FAIL'}")
P(f"W5 control :: {'PASS' if ok_ctrl else 'FAIL'}")
P("")

# ------------------------------------------------------------------ P1 the benchmark family
P("=" * 100)
P("QW5_CARRIER_DYN  W5 P1 the benchmark (mu = 198/Mpc) held family - central-mass ray")
P("=" * 100)
P("At the benchmark stiffness no member reaches 0.12 x_ta (W3: it dies at u* = 4.4936/eta), so every")
P("member projects to a central mass. The family's projection is the ray base + s*sum_b cols[b][:,0].")
results_P1 = {}
from scipy.optimize import nnls
for key in KEYS:
    cols = d[key + "cols"]
    v = cols[:, :, 0].sum(axis=0)                      # 60-vector per unit s
    base = d[key + "base"]
    grid = np.concatenate([[0.0], np.geomspace(1e-6, 1e4, 260)])
    best = None
    for s in grid:
        g = grade(base + s * v)
        if best is None or g["chi2"] < best[1]["chi2"]:
            best = (float(s), g)
    s, g = best
    # the whole cone: any nonnegative per-body amplitude, not just one ray
    V = cols[:, :, 0]                                  # (n,60)
    M = np.linalg.solve(W_ALL, V[:, IDX].T)            # (48,n)
    yv = np.linalg.solve(W_ALL, (DATA - base)[IDX])
    nrm = np.linalg.norm(M, axis=0)
    good = np.isfinite(nrm) & (nrm > 0) & np.all(np.isfinite(M), axis=0)
    sv = np.zeros(M.shape[1])
    if np.any(good):
        from scipy.optimize import lsq_linear
        res = lsq_linear(M[:, good] / nrm[good], yv, bounds=(0.0, np.inf), method="bvls",
                         tol=1e-12, max_iter=400)
        sv[good] = res.x / nrm[good]
    gc = grade(base + V.T @ sv)
    results_P1[key] = dict(s_opt=s, chi2=g["chi2"], p=g["p"], z=g["z"], passed=g["passed"],
                           cone_chi2=gc["chi2"], cone_p=gc["p"], cone_z=gc["z"], cone_passed=gc["passed"],
                           cone_n_active=int(np.sum(sv > 0)),
                           cone_max_amp=float(np.max(sv)), cone_sum_amp=float(np.sum(sv)))
    P(f"   {key:12s} ray: best s={s:.6e} chi2_min={g['chi2']:.6f} ; CONE (NNLS over all 189 per-body "
      f"amplitudes): chi2_min={gc['chi2']:.6f} p={gc['p']:.3e} max|z|={max(abs(z) for z in gc['z'].values()):.4f} "
      f"(active {int(np.sum(sv>0))}) -> {'PASS' if gc['passed'] else 'FAIL'}")
P("")
P("   reference base chi2 (no carrier):")
for key in KEYS:
    P(f"      {key:12s} {BASE_EXP[key]['chi2']:.6f}")
P("")

# ------------------------------------------------------------------ P2 the record-amplitude member
P("=" * 100)
P("QW5_CARRIER_DYN  W5 P2 the record-amplitude matched-donor member (descriptive mu from W3c)")
P("=" * 100)
SOL = json.loads((LANE / "QW5_CARRIER_DYN_results.json").read_text())
rm = SOL.get("record_member")
results_P2 = {}
if rm is None:
    P("   no record-amplitude member in the frozen eta grid -> NOT EVALUATED")
else:
    w11_node = np.array(rm["shells"]) / 59.486123673272104      # per unit X, at the frozen node
    P(f"   mu = {rm['mu_per_Mpc']:.6f}/Mpc ; node shell increments/X = "
      f"{np.array2string(w11_node, precision=6, max_line_width=200)}")
    P(f"   sum of increments = {w11_node.sum():.3e} (matched donors: zero)")
    for key in KEYS:
        cols = d[key + "cols"]
        n = cols.shape[0]
        w = np.tile(np.concatenate([w11_node, np.zeros(6)]), (n, 1))
        g = grade(model_of(key, w))
        results_P2[key] = dict(chi2=g["chi2"], p=g["p"], z=g["z"], passed=g["passed"])
        P(f"   {key:12s} chi2={g['chi2']:.6f} p={g['p']:.3e} max|z|={max(abs(z) for z in g['z'].values()):.4f} "
          f"-> {'PASS' if g['passed'] else 'FAIL'}")
    P("")
    P("   same profile WITHOUT the debit (diagnostic; the record's own negative control notes that omitting")
    P("   the debit also clears its score line):")
    for key in KEYS:
        cols = d[key + "cols"]
        n = cols.shape[0]
        wpos = np.where(w11_node > 0, w11_node, 0.0)
        w = np.tile(np.concatenate([wpos, np.zeros(6)]), (n, 1))
        g = grade(model_of(key, w))
        P(f"   {key:12s} chi2={g['chi2']:.6f} max|z|={max(abs(z) for z in g['z'].values()):.4f} "
          f"-> {'PASS' if g['passed'] else 'FAIL'}")

out = dict(lane="QW5_CARRIER_DYN", wave="2026-12-12", control_pass=bool(ok_ctrl), chi2_max=C2MAX,
           base={k: BASE_EXP[k] for k in KEYS}, P1=results_P1, P2=results_P2,
           seconds=round(time.time() - T0, 2))
(LANE / "QW5_SCORE_results.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
P("")
P(f"run {time.time()-T0:.1f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
(LANE / "QW5_SCORE.out").write_text("\n".join(LOG) + "\n")
print("written QW5_SCORE_results.json and QW5_SCORE.out")
