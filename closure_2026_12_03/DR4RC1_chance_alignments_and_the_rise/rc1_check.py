#!/usr/bin/env python3
"""DR4RC1 second path (criteria section 6): Q2's dose-response trend recomputed with separate code.

Own vtilde in SI from the catalogues (v_perp_kms, masses, separations), own R join for V's rows flagged R_new (DR4UX2's
work/ux2_sample_V.csv), own within-bin terciles (scipy.stats.rankdata), own medians against DR4UX1's modmed_W, own Newton
means from the sky arrays, own bootstrap (seed 4242, 200), own inverse-variance pooling.  Imports nothing from rc1_run.py,
DR4ZX1 or ASX1.  Pass: |difference| < 0.003 for U, V, U + V and sigma within 20 % of the main path.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  python3 -I -B rc1_check.py
"""
import csv, json, math, os
import numpy as np
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
G_SI, MSUN_KG, AU_M = 6.6743e-11, 1.98841e30, 1.495978707e11
E = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
UX2 = os.path.join(ROOT, "closure_2026_12_03/DR4UX2_far_pool_30_100_kau/work/ux2_sample_V.csv")


def main():
    mm = np.array(json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation/ux1_results.json")))["modmed_W"])[:12]
    extra = {(r["source_id1"], r["source_id2"]): float(r["R_chance"]) for r in csv.DictReader(open(UX2))}
    res = {}
    for t in "UV":
        rows = list(csv.DictReader(open(CAT[t])))
        s = np.array([float(r["sep_kAU"]) for r in rows])
        m = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
        vt = np.array([float(r["v_perp_kms"]) for r in rows]) * 1e3 / np.sqrt(G_SI * m * MSUN_KG / (s * 1e3 * AU_M))
        R = np.array([extra.get((r["source_id1"], r["source_id2"]), np.nan) if r.get("R_new") == "1" else float(r["R_chance"]) for r in rows])
        b = np.digitize(s, E) - 1
        ter = np.full(len(s), -1)
        for j in range(5, 12):
            ix = np.where((b == j) & np.isfinite(R))[0]
            rk = rankdata(R[ix], method="ordinal") - 1
            ter[ix] = np.minimum(rk * 3 // len(ix), 2)
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        Ss, Sv = z["H0_s"].astype(float), z["H0_v"].astype(float)
        rng = np.random.default_rng(4242)
        W = []
        for k in range(3):
            d, v = [], []
            for j in range(5, 12):
                x = vt[(ter == k) & (b == j) & (vt < 6.0)]
                r = np.median(x) / mm[j] - 1
                bs = np.array([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(200)]) / mm[j]
                nr = []
                for q in range(Ss.shape[0]):
                    bq = np.digitize(Ss[q], E) - 1
                    y = Sv[q][(ter == k) & (bq == j) & (Sv[q] < 6.0)]
                    nr.append(np.median(y) / mm[j] - 1)
                nr = np.array(nr)
                d.append(r - nr.mean()); v.append(bs.var(ddof=1) + nr.var(ddof=1) / len(nr))
            d, v = np.array(d), np.array(v)
            w = 1 / v
            W.append((np.sum(w * d) / np.sum(w), 1 / math.sqrt(np.sum(w))))
        tr = W[2][0] - W[0][0]; st = math.hypot(W[2][1], W[0][1])
        res[t] = (tr, st)
    w = np.array([1 / res[t][1] ** 2 for t in "UV"])
    res["U+V"] = (float(np.sum(w * np.array([res[t][0] for t in "UV"])) / np.sum(w)), float(1 / math.sqrt(np.sum(w))))
    main_ = json.load(open(os.path.join(HERE, "rc1_results.json")))["Q2"]
    ok = True
    out = ["DR4RC1 second path (Q2 trend). kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."]
    for t in ("U", "V", "U+V"):
        mt, ms = main_[t]["trend"], main_[t]["s"]
        good = abs(res[t][0] - mt) < 0.003 and abs(res[t][1] / ms - 1) < 0.2
        ok &= good
        out.append(f"  {t}: second path {res[t][0]:+.4f} +- {res[t][1]:.4f}; main {mt:+.4f} +- {ms:.4f}: {'PASS' if good else 'FAIL'}")
    out.append(f"SECOND PATH: {'PASS' if ok else 'FAIL'}")
    print("\n".join(out))
    open(os.path.join(HERE, "rc1_check.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
