#!/usr/bin/env python3
"""DR4UX2 second path (criteria section 7): V's pooled far value (30-100 kAU, four bins) recomputed with independent code.

Reads only V's catalogue CSV (columns sep_kAU, v_perp_kms, M1_msun, M2_msun) and, from ux2_results.json, the model medians per
bin, V's Newton means and the error of those 64-sky means.  Its own vtilde (SI constants written here), plain numpy medians,
its own bootstrap (300 resamples, seed 4243), sigma^2 = own bootstrap^2 + (64-sky SD)^2 / 64, its own inverse-variance pool.
Pass: pool value within 0.003 and error within 20 % of the main path.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  python3 -I -B ux2_check.py
"""
import csv, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G_SI, MSUN_KG, AU_M = 6.6743e-11, 1.98841e30, 1.495978707e11
FAR = [(30.0, 40.0), (40.0, 50.0), (50.0, 70.0), (70.0, 100.0)]


def main():
    res = json.load(open(os.path.join(HERE, "ux2_results.json")))
    rows = list(csv.DictReader(open(os.path.join(HERE, "work", "ux2_sample_V.csv"))))
    s = np.array([float(r["sep_kAU"]) for r in rows])
    v = np.array([float(r["v_perp_kms"]) for r in rows])
    m = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    vt = v * 1e3 / np.sqrt(G_SI * m * MSUN_KG / (s * 1e3 * AU_M))
    mm = np.array(res["modmed_I"])[12:16]
    Nm = np.array(res["Newton"]["V"])[12:16]
    Nsd_mean = np.array(res["perspective_sd_mean"]["V"])
    rng = np.random.default_rng(4243)
    rb, eb = [], []
    for j, (lo, hi) in enumerate(FAR):
        x = vt[(s >= lo) & (s < hi) & (vt < 6.0)]
        rb.append(np.median(x) / mm[j] - 1)
        eb.append(np.std([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(300)], ddof=1) / mm[j])
    D = np.array(rb) - Nm
    sg = np.sqrt(np.array(eb) ** 2 + Nsd_mean ** 2)
    w = 1 / sg ** 2
    val, err = float(np.sum(w * D) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))
    ref = res["pools"]["V"]["far"]
    dv, re = val - ref[0], err / ref[1]
    ok = abs(dv) < 0.003 and abs(re - 1) < 0.2
    out = [f"V far pool: second path {val:+.4f} +- {err:.4f}; main {ref[0]:+.4f} +- {ref[1]:.4f}; diff {dv:+.5f}, error ratio {re:.3f}",
           "per-bin r_b second path: " + " ".join(f"{x:+.4f}" for x in rb) + "; main: " + " ".join(f"{x:+.4f}" for x in res["measured"]["V"][12:16]),
           f"SECOND PATH {'PASS' if ok else 'FAIL'}. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."]
    print("\n".join(out))
    open(os.path.join(HERE, "ux2_check.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
