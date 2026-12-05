#!/usr/bin/env python3
"""DR4FM1 inventory (before the criteria): builds the configuration of samples U and V with the data's relative proper
motions set to zero (no velocity is formed), and counts pairs by window, distance, split half, RUWE and angular separation.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402


def main():
    t0 = time.time()
    out = {"hdr": F.HDR}
    for t in F.TAGS:
        F.build_config(t)
        out["rss_after_" + t] = F.rss_gb()
    cf = F.load_config()
    for t in F.TAGS:
        g = cf[t]
        s, d = g["c"]["sep_kAU"], g["c"]["d_pc"]
        r = {}
        r["n_all"] = int(g["n"])
        r["d_range"] = [float(d.min()), float(d.max())]
        r["close_0.3_2"] = int(g["close"].sum())
        r["wide_2_30"] = int(g["wide"].sum())
        r["other_30_100"] = int(((s >= 30) & (s < 100)).sum())
        r["train"] = int(g["train"].sum()); r["held"] = int(g["held"].sum())
        r["close_by_dslice"] = [int((g["close"] & (d >= a) & (d < b)).sum()) for a, b in F.DSL]
        r["wide_by_dslice"] = [int((g["wide"] & (d >= a) & (d < b)).sum()) for a, b in F.DSL]
        rb = F.ruwe_bin(g["ruwe_max"])
        r["close_ruwe_bins"] = [int((g["close"] & (rb == b)).sum()) for b in range(4)]
        r["close_theta_bins"] = [int((g["close"] & (np.searchsorted(np.asarray(F.TH_EDGES), g["th"], "right") == a)).sum())
                                 for a in range(3)]
        r["close_sep_bins"] = [int((g["close"] & (s >= a) & (s < b)).sum()) for a, b in zip(F.SEP_CLOSE[:-1], F.SEP_CLOSE[1:])]
        r["wide_sep_bins"] = [int((g["wide"] & (s >= a) & (s < b)).sum()) for a, b in zip(F.SEP_WIDE[:-1], F.SEP_WIDE[1:])]
        r["close_ipd_gt0_share"] = float(np.mean((np.maximum(g["x"]["ipd1"], g["x"]["ipd2"]) > 0)[g["close"]]))
        r["columns_star"] = sorted(g["star"].keys())
        r["columns_extra"] = sorted(g["x"].keys())
        out[t] = r
    out["mag_edges"] = [float(x) for x in cf["mag_edges"][1:-1]]
    H = F.CM.H
    out["check_T_F"] = {k: float(v) for k, v in H.T_F.items()}
    out["check_A0"] = {"canonical": float(F.wbp.A0_CAN), "alt": float(F.wbp.A0_ALT)}
    out["rss_gb_max"] = F.rss_gb()
    out["wall_s"] = time.time() - t0
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(F.HERE, "fm1_inventory.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
