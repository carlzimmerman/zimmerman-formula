#!/usr/bin/env python3
"""ICF1 runner. Usage: nice -n 10 python3 -I -B icf1_run.py [workers] [twins]"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
import icf1_shells as S
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
CELLS = [(fo, m) for fo in ("canonical", "alt") for m in (9.0, 9.4, 10.45, 10.9, 11.2)]
def cfg(fo, lM, W, F, A):
    rw = RRG["%s|z0.0|k2|%s" % (fo, lM)]
    return dict(footing=fo, logMb=lM, k=2, W=W, F=F, A=A, nsh=500, x_ta=rw["x_ta"], x_k=rw["x_k"], X_s=rw["X_s"])
def one(c):
    d = S.run(c); d["G_PAY"] = bool(d["unpaid_per_held"] == d["unpaid_per_held"] and d["unpaid_per_held"] <= 0.10)
    d["forms_icf"] = bool(d["forms"] and d["G_PAY"]); return d
if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 8; twins = len(sys.argv) > 2
    arms = [("frontW0", "F0", 0.0), ("frontW0", "F0", 0.0)] if twins else [("frontW0E", "F0", 0.0), ("frontW0LE", "F0", 0.0), ("apoE", "F0", 0.0), ("frontW0E", "F1", 0.1)]
    if twins: arms = [("frontW0", "F0", 0.0), ("apoE", "F0", 0.0)]
    cs = [cfg(fo, m, W, F, A) for (W, F, A) in arms for (fo, m) in CELLS]
    cs.sort(key=lambda c: -c["x_ta"])
    with Pool(nw) as p: R = p.map(one, cs)
    tag = "twins" if twins else "main"
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"ICF1 {tag} (criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}); N_sh 500; energies in M_b v_f^2.")
    for (W, F, A) in arms:
        for fo in ("canonical", "alt"):
            rows = sorted([d for d in R if d["W"] == W and d["F"] == F and d["footing"] == fo], key=lambda d: d["logMb"])
            n = sum(d["forms_icf"] for d in rows)
            word = "FORMS WITHOUT A SINK" if (n == len(rows) and F == "F0") else ("FORMS (with F1 0.1)" if n == len(rows) else "PARTIAL" if n else "FAILS")
            P(f"[{fo}] {W} {F} {A:g}: {n}/{len(rows)} -> {word}")
            for d in rows:
                g = ("S" if d["stops"] else "-") + ("H" if d["holds"] else "-") + ("L" if d["lay_ok"] else "-") + ("h" if d["health"] else "!") + ("P" if d["G_PAY"] else "$")
                P(f"   {d['logMb']:5.2f}: D_k {d['D_k']:.3f} (last {d['D_k_last_mean']:.3f}+-{d['D_k_last_sd']:.3f}) f_osc {d['f_osc']:.3f} lay {d['layout_dex']:.3f} dust {d['dust_inside_xk']:.2f} "
                  f"held {d['held_charge']:.1f} clip {d['clip_frac']:.1e} drift {d['E_drift']:.1e} | cost {d['cost_total']:.2f} paid {d['cost_paid_by_infall']:.2f} unpaid/q {d['unpaid_per_held']:.3f} | {g}")
    open(os.path.join(HERE, f"icf1_{tag}.out"), "w").write("\n".join(L) + "\n"); json.dump(R, open(os.path.join(HERE, f"icf1_{tag}.json"), "w"), indent=1, default=float)
