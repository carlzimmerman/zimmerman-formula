# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA12 POST-RESULT information only (after the frozen word NOT EVALUABLE; no word changes): why the cross-section x 10
twin (T6) does not bite.  DS2 M-Du none, zero scatter: base vs sigma x 10 on real half A, graded by G* (free and fixed
Upsilon), and how far the model halo curve moves at the data radii (Upsilon 0.5).  Writes pa12_info.json / .out.
    python3 -I -B pa12_info.py
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
sys.argv = [sys.argv[0], "NONE"]
import pa12 as Q
if __name__ == "__main__":
    out = []
    with Pool(8) as p:
        res = {}
        for lab, s in (("base", Q.SETS["DS2"]), ("sigma_x10", (30.0, 200.0))):
            res[lab] = p.map(Q.Jw, [(nm, s, "M", "Du", "none", [(0.0, 0.0)], None, None, 1.0, 0.0, 0.0) for nm in Q.NM], chunksize=1)
    r = {}
    for lab in res: r[lab] = Q.gstar(Q.NM, {nm: x["g"][0] for nm, x in zip(Q.NM, res[lab])})
    dg = [float(np.median(np.abs(np.log10(np.maximum(a["g"][0][:, Q.I50], 1e-300) / np.maximum(b["g"][0][:, Q.I50], 1e-300)))))
          for a, b in zip(res["base"], res["sigma_x10"])]
    dtot = [float(np.median(np.abs(np.log10((Q.GAL[nm]["GB"][:, Q.I50] + a["g"][0][:, Q.I50]) / (Q.GAL[nm]["GB"][:, Q.I50] + b["g"][0][:, Q.I50])))))
            for nm, a, b in zip(Q.NM, res["base"], res["sigma_x10"])]
    info = dict(base=r["base"], sigma_x10=r["sigma_x10"], rel_move_fixed=abs(r["sigma_x10"]["rms_fixed"] / r["base"]["rms_fixed"] - 1),
                median_gal_dlog_halo_g=float(np.median(dg)), median_gal_dlog_total_g=float(np.median(dtot)), frac_gal_total_over_0p03=float(np.mean(np.array(dtot) > 0.03)),
                unsolved_x10=int(sum((x["status"] >= 2).sum() for x in res["sigma_x10"])))
    for k, v in info.items(): out.append(f"{k}: {v}"); print(out[-1])
    json.dump(dict(banner=Q.BAN, **info), open("pa12_info.json", "w"), indent=1)
    open("pa12_info.out", "w").write(Q.BAN + "\n" + "\n".join(out) + "\n")
