#!/usr/bin/env python3
"""SHK2 (copy of SHK1's shk1_kth.py, adapted): the frozen key threshold k_th per (footing, mass) from this lane's
no-cooling BASE runs (runs/base_<fo>_<m>_N400_nocool.npz): k_th = 0.5 x the charge-weighted 2nd percentile of
K = (gamma - 1) e rho^(-2/3) over zones inside R_sh(t0) (VSH1's hot rule). KA-KTH: 9.4 / 10.45 against SHK1's
shk1_kth_S1.json (copy) to 1e-12 relative. Writes shk2_kth_1150.json (all three masses) and shk2_kth.out.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk2_fluid as F                                                    # noqa: E402
rundir = os.path.join(HERE, "runs")
ref = json.load(open(os.path.join(HERE, "shk1_kth_S1_copy.json")))
out = {}; lines = []; ok = True
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45, 11.5):
        p = os.path.join(rundir, f"base_{fo}_{lM:g}_N400_nocool.npz")
        if not os.path.exists(p):
            lines.append(f"[{fo} {lM}] missing"); ok = False if lM != 11.5 else ok; continue
        z = np.load(p)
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
        rel = None
        if f"{fo}|{lM:g}" in ref:
            rel = abs(kth / ref[f"{fo}|{lM:g}"]["k_th"] - 1); ok &= rel <= 1e-12
        out[f"{fo}|{lM:g}"] = dict(R_sh=Rsh, K_p2=K2, k_th=kth, rel_vs_SHK1=rel)
        lines.append(f"[{fo} {lM}] R_sh {Rsh:.2f}; k_th {kth:.6e}" + (f"; vs SHK1 rel {rel:.1e}" if rel is not None else " (new: 11.5)"))
lines.append(f"KA-KTH (9.4 / 10.45 reproduce SHK1 to 1e-12) -> {'PASS' if ok else 'FAIL'}. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(lines))
json.dump(dict(rows=out, KA_KTH=bool(ok)), open(os.path.join(HERE, "shk2_kth.json"), "w"), indent=1)
json.dump(out, open(os.path.join(HERE, "shk2_kth_1150.json"), "w"), indent=1)
open(os.path.join(HERE, "shk2_kth.out"), "w").write("\n".join(lines) + "\n")
