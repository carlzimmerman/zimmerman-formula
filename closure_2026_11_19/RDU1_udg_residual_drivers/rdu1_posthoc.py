#!/usr/bin/env python3
"""RDU1 post-hoc checks (AMENDMENTS.md A2; reported, not graded).  Reads rdu1_table.csv only.
    python3 -I rdu1_posthoc.py -> rdu1_posthoc.out
Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, csv, math
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
T = list(csv.DictReader(open(os.path.join(HERE, "rdu1_table.csv"))))
def f(x):
    try: return float(x)
    except ValueError: return float("nan")
H = [t for t in T if t["H"] == "1"]; S = [t for t in T if t["H"] == "0"]
OUT = []
def P(s=""): print(s); OUT.append(s)
def arr(rows, k): return np.array([f(t[k]) for t in rows])
d = arr(H, "D_canonical"); lM = arr(H, "P1"); dS = arr(S, "D_canonical")
P("RDU1 post hoc (A2), canonical footing (alt moves every number by < 0.01 relative to S).")
# 1. clamped effect sizes
for k in ("M5", "M2", "M6", "M3"):
    x = arr(H, k); X = np.column_stack([np.ones(len(d)), x, lM]); b = np.linalg.lstsq(X, d, rcond=None)[0]
    xr = np.percentile(x, 90 if b[1] > 0 else 10)
    sh = b[1] * xr + b[0] + b[2] * np.median(lM) - np.median(d)
    P(f"1. {k}: slope {b[1]:+.3f} per unit at fixed log M_b; x_ref clamped to H {'p90' if b[1] > 0 else 'p10'} = {xr:.3f}: shift {sh:+.3f} dex")
# 2. coupling to W50
lw = arr(H, "M10")
for k, lab in (("M1", "log SNR"), ("M2", "W50/W20"), ("M3", "e_W50/W50")):
    P(f"2. Spearman({lab}, log W50) inside H: {stats.spearmanr(arr(H, k), lw).correlation:+.3f}")
W50 = 10 ** lw; W20 = W50 / arr(H, "M2")
P(f"   W20 - W50 inside H: median {np.median(W20 - W50):.1f} km/s, Spearman with W50 {stats.spearmanr(W20 - W50, W50).correlation:+.2f}")
# 3. distance terciles
D = arr(H, "D"); q = np.percentile(D, [33.3, 66.7])
S_l = arr(S, "P1"); S_d = dS
for lab, m in (("near", D <= q[0]), ("mid", (D > q[0]) & (D <= q[1])), ("far", D > q[1])):
    mt = []
    for i in np.where(m)[0]:
        sel = np.abs(S_l - lM[i]) <= 0.3
        if sel.sum(): mt.append(d[i] - np.median(S_d[sel]))
    P(f"3. HUD D {lab:4s} ({D[m].min():.0f}-{D[m].max():.0f} Mpc, n {m.sum()}): median Delta {np.median(d[m]):+.3f}, "
      f"median log M_b {np.median(lM[m]):.2f}, minus SPARC at the same M_b (+-0.3): {np.median(mt):+.3f}")
z = arr(H, "M6")
for lab, m in (("flow zone cz < 6000", z == 0), ("Hubble cz >= 6000", z == 1)):
    P(f"3. {lab}: n {m.sum()}, median Delta {np.median(d[m]):+.3f}")
# 4. joint OLS without P6b
keys = ["P2", "P3", "P4", "P5", "P6", "P7_canonical", "M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9", "P1"]
X = np.column_stack([arr(H, k) for k in keys]); ok = np.all(np.isfinite(X), 1)
Xs = (X[ok] - X[ok].mean(0)) / X[ok].std(0); X1 = np.column_stack([np.ones(ok.sum()), Xs])
b = np.linalg.lstsq(X1, d[ok], rcond=None)[0]; r = d[ok] - X1 @ b
rng = np.random.default_rng(4); bs = []
for _ in range(2000):
    ix = rng.integers(0, ok.sum(), ok.sum()); bs.append(np.linalg.lstsq(X1[ix], d[ok][ix], rcond=None)[0])
lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
P(f"4. joint OLS without P6b (standardised, n {ok.sum()}, R^2 {1 - r.var() / d[ok].var():.2f}); terms with CI excluding 0: " +
  "; ".join(f"{k} {b[i + 1]:+.3f} [{lo[i + 1]:+.2f},{hi[i + 1]:+.2f}]" for i, k in enumerate(keys) if lo[i + 1] > 0 or hi[i + 1] < 0))
# best possible HUD subset: top tercile of W50/W20, nearest tercile
m = (arr(H, "M2") >= np.percentile(arr(H, "M2"), 66.7)) & (D <= q[0])
P(f"5. HUDs both in the nearest distance tercile and the boxiest W50/W20 tercile: n {m.sum()}, median Delta {np.median(d[m]):+.3f}")
open(os.path.join(HERE, "rdu1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
