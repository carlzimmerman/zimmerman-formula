#!/usr/bin/env python3
"""SHK4 (copy of SHK3 shk3_kth.py, itself a copy of SHK1's shk1_kth.py; 11.5 added): the frozen key threshold k_th per (footing, mass) from a supply's BASE runs (FROZEN_CRITERIA.md, Threshold):
k_th = 0.5 x the charge-weighted 2nd percentile of K = (gamma - 1) e rho^(-2/3) over zones inside R_sh(t0), R_sh = largest
radius of a zone with (gamma - 1) e >= 0.05 r |g| (VSH1's hot rule). Also reported: the fraction of zones OUTSIDE R_sh
(pre-shock gas) with K >= k_th. Usage: python3 -I -B shk1_kth.py RUNDIR TAG. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk4_fluid as F                                                    # noqa: E402
rundir, tag = sys.argv[1], sys.argv[2]
out = {}; lines = []
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45, 11.5):
        fn = os.path.join(rundir, f"base_{fo}_{lM:g}_N400.npz")
        if not os.path.exists(fn):
            continue
        z = np.load(os.path.join(rundir, f"base_{fo}_{lM:g}_N400.npz"))
        r = z["r"]; rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); dM = z["dM"]; e = z["e"]; rho = z["rho"]; Qc = float(z["Qc"])
        cum = np.cumsum(dM); Qrc = np.interp(rc, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum]))
        g = (F.Mb(rc) + Qrc) / rc**2
        hot = (F.GAM - 1) * e >= 0.05 * rc * g
        Rsh = float(rc[hot].max()) if hot.any() else 0.0
        K = (F.GAM - 1) * e * rho ** (-2.0 / 3.0)
        ins = rc <= Rsh
        o = np.argsort(K[ins]); cw = np.cumsum(dM[ins][o]) / np.sum(dM[ins])
        K2 = float(K[ins][o][np.searchsorted(cw, 0.02)])
        kth = 0.5 * K2
        outside = ~ins
        frac_pre = float(np.sum(dM[outside & (K >= kth)]) / max(np.sum(dM[outside]), 1e-300)) if outside.any() else 0.0
        out[f"{fo}|{lM:g}"] = dict(R_sh=Rsh, K_p2=K2, k_th=kth, preshock_charge_frac_above_kth=frac_pre, n_inside=int(ins.sum()))
        lines.append(f"[{fo} {lM}] R_sh {Rsh:.2f} (zones inside {int(ins.sum())}); K 2nd pct {K2:.4e}; k_th {kth:.4e}; pre-shock charge with K >= k_th: {frac_pre:.3f}")
lines.append("kappa = 1/2 FITTED; not theory closed.")
print("\n".join(lines))
json.dump(out, open(os.path.join(HERE, f"shk4_kth_{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"shk4_kth_{tag}.out"), "w").write("\n".join(lines) + "\n")
