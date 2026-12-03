#!/usr/bin/env python3
"""DR4UX1 second path (criteria section 6): sample V's close and mid pools and the rise recomputed with independent code.

Reads only the sample-V CSV (columns sep_kAU, v_perp_kms, M1_msun, M2_msun) and, from ux1_results.json, the model medians
per bin and the Newton mock means / SDs.  Its own vtilde (SI constants written here), its own medians, its own bootstrap
(200 resamples, seed 4242), its own weighting.  Pass: pool values within 0.002 and errors within 20 % of the main path.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  python3 -I -B ux1_check.py <sample V csv>
"""
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G_SI, MSUN_KG, AU_M = 6.6743e-11, 1.98841e30, 1.495978707e11
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]


def main():
    res = json.load(open(os.path.join(HERE, "ux1_results.json")))
    rows = list(csv.DictReader(open(sys.argv[1])))
    s = np.array([float(r["sep_kAU"]) for r in rows])
    v = np.array([float(r["v_perp_kms"]) for r in rows])
    m = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    vt = v * 1e3 / np.sqrt(G_SI * m * MSUN_KG / (s * 1e3 * AU_M))
    mm = np.array(res["modmed_W"]); Nm = np.array(res["Newton"]["mean"]); Nsd = np.array(res["Newton"]["sd"])
    rng = np.random.default_rng(4242)
    rb, eb = [], []
    for j, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        x = vt[(s >= lo) & (s < hi) & (vt < 6.0)]
        rb.append(np.median(x) / mm[j] - 1)
        eb.append(np.std([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(200)], ddof=1) / mm[j])
    D = np.array(rb) - Nm
    sg = np.sqrt(np.array(eb) ** 2 + Nsd ** 2 / 64)

    def pool(idx):
        w = 1 / sg[idx] ** 2
        return float(np.sum(w * D[idx]) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))
    c, mi = pool(list(range(5))), pool(list(range(5, 12)))
    rise = (mi[0] - c[0], math.hypot(c[1], mi[1]))
    ref = res["pools_V"]
    out = []
    ok = True
    for name, mine, theirs in (("close", c, ref["close"]), ("mid", mi, ref["mid"]), ("rise", rise, ref["rise"])):
        dv, re = mine[0] - theirs[0], mine[1] / theirs[1]
        good = abs(dv) < 0.002 and abs(re - 1) < 0.2
        ok &= good
        out.append(f"{name}: second path {mine[0]:+.4f} +- {mine[1]:.4f}; main {theirs[0]:+.4f} +- {theirs[1]:.4f}; diff {dv:+.5f}, "
                   f"error ratio {re:.3f} -> {'PASS' if good else 'FAIL'}")
    out.append(f"per-bin max |r_b second - main| {np.max(np.abs(np.array(rb) - np.array(res['measured']['rb']))):.2e}")
    out.append(f"SECOND PATH {'PASS' if ok else 'FAIL'}. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
    print("\n".join(out))
    open(os.path.join(HERE, "ux1_check.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
