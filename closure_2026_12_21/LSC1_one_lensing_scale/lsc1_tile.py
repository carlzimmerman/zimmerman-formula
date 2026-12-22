#!/usr/bin/env python3
"""LSC1, not in the frozen list: is the per-tile PSF-leakage reading (X7's bracket, M3A1's C4e) a real correction, or does the per-tile fit subtract part
of the clusters' own shear?   python3 -I lsc1_tile.py -> lsc1_tile.out, lsc1_tile.json
Idea: the cross shear D_x of a cluster is shape noise, no lensing. A true leakage template L_x knows nothing of that noise: slope of L_x on D_x = 0. A fit
that soaks up its own galaxies gives a positive slope, the absorbed fraction, and must then take the same fraction of the tangential signal D_t.
Stored per-cluster stacks only (read only). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
SETS = {"KiDS-1000": os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"), "KiDS-Legacy": os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_measure_percluster.npz")}
rng = np.random.default_rng(20261221); NB = 4000; BD = {"0.46-1.42 Mpc": [3, 4, 5], "1.42-3 Mpc": [6, 7]}; P("LSC1: what the per-tile leakage fit takes out of the KiDS cluster stacks (h 0.686 set, M_sun/pc^2)")
def slope(x, y, w):
    f = lambda i: (w[i] * x[i] * y[i]).sum(-1) / (w[i] * x[i] ** 2).sum(-1); return float(f(np.arange(len(x)))), float(np.std(f(rng.integers(0, len(x), (NB, len(x))))))
for n, p in SETS.items():
    X = np.load(p, allow_pickle=True); E = X["E"][:, 2]; ok = E < 1e8; W = np.where(ok, 1 / E ** 2, 0); mg = np.asarray(X["Mgas500"], float); T = np.digitize(mg, np.quantile(mg, [1 / 3, 2 / 3])); RES[n] = {}
    for bn, b in BD.items():
        ww = W[:, b].sum(1); k = ww > 0; m = lambda a: np.where(k, (W * a)[:, b].sum(1) / np.where(k, ww, 1), 0); Dt, Dx, L = m(X["D"][:, 2]), m(X["Dx"][:, 2]), {(q, c): m(X[q][:, 1, c]) for q in ("leakP", "leakT") for c in (0, 1)}; r = {}
        P(f"\n{n}, {bn}, {int(k.sum())} clusters")
        for lab, x, y in (("cross: per-tile template on cross-shear noise", Dx, L["leakT", 1]), ("  control, per-patch template", Dx, L["leakP", 1]), ("  control, templates of other clusters", Dx, L["leakT", 1][rng.permutation(len(Dx))])): r[lab.strip()] = slope(x[k], y[k], ww[k]); P(f"  slope {lab:48s} {r[lab.strip()][0]:+.4f} +- {r[lab.strip()][1]:.4f}  ({r[lab.strip()][0] / r[lab.strip()][1]:+.1f} sigma)")
        s = r["cross: per-tile template on cross-shear noise"]; st = lambda v, q: (float((ww[q] * v[q]).sum() / ww[q].sum()), float(np.std([(ww[i] * v[i]).sum() / ww[i].sum() for i in (rng.choice(np.where(q)[0], q.sum()) for _ in range(1000))])))
        for t, tn in ((0, "light"), (1, "middle"), (2, "heavy")):
            q = k & (T == t); d, lt, lx = st(Dt, q), st(L["leakT", 0], q), st(L["leakT", 1], q); rest = st(L["leakT", 0] - s[0] * Dt, q); r[tn] = dict(signal=d, leak_t=lt, leak_x=lx, rest=rest)
            P(f"  {tn:6s} clusters: signal {d[0]:6.2f} +- {d[1]:.2f}; per-tile 'leakage' tangential {lt[0]:+.2f} +- {lt[1]:.2f}, cross {lx[0]:+.2f} +- {lx[1]:.2f}; expected from self-subtraction {s[0] * d[0]:+.2f}; left over {rest[0]:+.2f} +- {rest[1]:.2f}")
        RES[n][bn] = r
a = [RES[n][b]["cross: per-tile template on cross-shear noise"] for n in RES for b in BD]; c = [RES[n]["1.42-3 Mpc"]["heavy"]["rest"] for n in RES]
W = "SELF-SUBTRACTION" if all(x[0] / x[1] >= 3 for x in a) and all(abs(x[0] / x[1]) <= 2 for x in c) else "SELF-SUBTRACTION, WITH A REMAINDER" if all(x[0] / x[1] >= 3 for x in a) else "NOT SHOWN"
P(f"\nREADING: {W}"); RES["reading"] = W; json.dump(RES, open(os.path.join(HERE, "lsc1_tile.json"), "w"), indent=1); open(os.path.join(HERE, "lsc1_tile.out"), "w").write("\n".join(OUT) + "\n")
