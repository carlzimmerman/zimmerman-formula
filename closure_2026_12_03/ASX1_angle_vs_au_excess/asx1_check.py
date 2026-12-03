#!/usr/bin/env python3
"""ASX1 second path (criteria section 6): independent recompute of the cell r_b (plain numpy, own bootstrap seed 4242,
200 resamples) and both slopes (numpy lstsq with group dummies) from the catalogues and the main run's Newton cell means.
Pass: slopes within 0.25 sigma_stat of the main path, errors within 20 %.  POST HOC, information only; adopts nothing.
  python3 -B asx1_check.py --scr <scratch> [--V <sample V copy>]"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
S_EDGES = np.array([0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]); T_EDGES = np.array([0.0, 2.0, 3.0, 5.0, 8.0, 13.0, 20.0, 40.0, 80.0, 1e9])
VTCAP, NMIN = 6.0, 150


def vtilde(rows):
    G, MSUN, KAU = 6.674e-11, 1.989e30, 1.496e14
    v = np.array([float(r["v_perp_kms"]) for r in rows]); s = np.array([float(r["sep_kAU"]) for r in rows])
    M = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    return s, v * 1e3 / np.sqrt(G * M * MSUN / (s * KAU))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); ap.add_argument("--V", default=""); a = ap.parse_args()
    res = json.load(open(os.path.join(HERE, "asx1_results.json")))
    newt = np.load(os.path.join(a.scr, "asx1_cells_newton.npz"))
    cats = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")}
    if a.V:
        cats["V"] = a.V
    mod = np.load(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_model_thermal_0.3_100_4x1250000.npz"))
    skX, vtX = mod["sk"], mod["vt"]
    mm = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < VTCAP)]) for lo, hi in zip(S_EDGES[:-1], S_EDGES[1:])])
    rng = np.random.default_rng(4242)
    rows_a, rows_b = [], []
    for t, p in cats.items():
        rows = list(csv.DictReader(open(p)))
        s, vt = vtilde(rows); th = np.array([float(r["theta_arcsec"]) for r in rows])
        js, kt = np.digitize(s, S_EDGES) - 1, np.digitize(th, T_EDGES) - 1
        N = newt[f"{t}_H0"]; Nsd = newt[f"{t}_H0sd"]
        for j in range(6):
            for k in range(9):
                m = (js == j) & (kt == k) & (vt < VTCAP)
                if m.sum() < NMIN:
                    continue
                v = vt[m]
                r = np.median(v) / mm[j] - 1
                bs = np.array([np.median(rng.choice(v, len(v))) for _ in range(200)])
                e = math.sqrt((bs.std(ddof=1) / mm[j]) ** 2 + Nsd[j, k] ** 2 / 64)
                d = r - N[j, k]
                rows_a.append((d, e, math.log10(np.median(th[m]) / 10), f"{t}s{j}"))
                rows_b.append((d, e, math.log10(np.median(s[m]) / 2), f"{t}t{k}"))
    out = {}
    for nm, rws in (("alpha", rows_a), ("beta", rows_b)):
        y = np.array([r[0] for r in rws]); e = np.array([r[1] for r in rws]); x = np.array([r[2] for r in rws])
        g = sorted(set(r[3] for r in rws))
        X = np.column_stack([np.array([[1.0 if r[3] == gg else 0.0 for gg in g] for r in rws]), x])
        Xw, yw = X / e[:, None], y / e
        b, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        cov = np.linalg.inv(Xw.T @ Xw)
        chi2 = float(np.sum((yw - Xw @ b) ** 2)); dof = len(y) - X.shape[1]
        sg = math.sqrt(cov[-1, -1]) * math.sqrt(max(1, chi2 / dof))
        out[nm] = (float(b[-1]), sg)
    pm = res["primary"]
    ok_a = abs(out["alpha"][0] - pm["alpha"]) < 0.25 * pm["s_alpha_stat"] and abs(out["alpha"][1] / pm["s_alpha_stat"] - 1) < 0.2
    ok_b = abs(out["beta"][0] - pm["beta"]) < 0.25 * pm["s_beta_stat"] and abs(out["beta"][1] / pm["s_beta_stat"] - 1) < 0.2
    txt = (f"ASX1 second path: alpha {out['alpha'][0]:+.4f} +- {out['alpha'][1]:.4f} (main {pm['alpha']:+.4f} +- {pm['s_alpha_stat']:.4f}): "
           f"{'PASS' if ok_a else 'FAIL'}; beta {out['beta'][0]:+.4f} +- {out['beta'][1]:.4f} (main {pm['beta']:+.4f} +- {pm['s_beta_stat']:.4f}): "
           f"{'PASS' if ok_b else 'FAIL'}. Adopts nothing.")
    print(txt)
    open(os.path.join(HERE, "asx1_check.out"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
