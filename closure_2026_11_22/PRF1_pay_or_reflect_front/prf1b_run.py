#!/usr/bin/env python3
"""PRF1 runner. Usage: nice -n 10 python3 -I -B prf1_run.py [workers]"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import Pool
import prf1b_shells as S
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
CELLS = [(fo, m) for fo in ("canonical", "alt") for m in (9.0, 9.4, 10.45, 10.9, 11.2)]
def xe_pred(xt):
    lo, hi = 0.5, xt
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mid * (1 + float(S.Qlaw(mid))) < xt: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)
def one(c):
    d = S.run(c)
    d["G_PAY"] = bool(d["unpaid_per_held"] == d["unpaid_per_held"] and d["unpaid_per_held"] <= 0.10)
    d["G_RAR"] = bool(all(abs(x) <= 0.05 for x in d["rar_dex"][:3]))
    d["forms_pays"] = bool(d["stops"] and d["health"] and d["G_PAY"] and d["G_RAR"])
    rw = RRG["%s|z0.0|k2|%s" % (d["footing"], d["logMb"])]
    d["xe_pred_ta"] = xe_pred(rw["x_ta"]); d["xe_pred_zv"] = xe_pred(rw["x_zv"]); return d
if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    cs = []
    for fo, m in CELLS:
        rw = RRG["%s|z0.0|k2|%s" % (fo, m)]
        cs.append(dict(footing=fo, logMb=m, k=2, W="frontW0P", F="F0", A=0.0, nsh=500, x_ta=rw["x_ta"], x_k=rw["x_k"], X_s=rw["X_s"]))
    cs.sort(key=lambda c: -c["x_ta"])
    with Pool(nw) as p: R = p.map(one, cs)
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"PRF1 A1 closed-form cost (criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}); frontW0P, no sink, N_sh 500.")
    for fo in ("canonical", "alt"):
        rows = sorted([d for d in R if d["footing"] == fo], key=lambda d: d["logMb"]); n = sum(d["forms_pays"] for d in rows)
        P(f"[{fo}] {n}/{len(rows)} -> {'FORMS AND PAYS' if n == len(rows) else 'PARTIAL' if n else 'FAILS'}")
        for d in rows:
            g = ("S" if d["stops"] else "-") + ("h" if d["health"] else "!") + ("P" if d["G_PAY"] else "$") + ("R" if d["G_RAR"] else "r")
            P(f"   {d['logMb']:5.2f}: R_edge/x_k {d['R_edge'] / d['x_k']:.2f} (R_e95 {d['R_e95'] / d['x_k']:.2f}; predicted x_e/x_k from x_ta {d['xe_pred_ta'] / d['x_k']:.2f}, from x_zv {d['xe_pred_zv'] / d['x_k']:.2f}) "
              f"| held {d['held_charge']:.1f} reflections {d['n_reflect']} unpaid/q {d['unpaid_per_held']:.3f} | f_osc {d['f_osc']:.3f} D_k {d['D_k']:.2f} lay {d['layout_dex']:.3f} dust {d['dust_inside_xk']:.2f} "
              f"| RAR dex at 0.1/0.25/0.5/0.7/1 x_k " + " ".join(f"{x:+.3f}" for x in d["rar_dex"]) + f" | clip {d['clip_frac']:.1e} drift {d['E_drift']:.1e} | {g}")
    open(os.path.join(HERE, "prf1b.out"), "w").write("\n".join(L) + "\n"); json.dump(R, open(os.path.join(HERE, "prf1b.json"), "w"), indent=1, default=float)
