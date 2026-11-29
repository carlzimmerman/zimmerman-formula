#!/usr/bin/env python3
"""CFT1 Part B runner. Usage: nice -n 5 python3 -I -B cft1_run.py [workers]"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
import cft1_shells as S
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
CELLS = [(fo, m) for fo in ("canonical", "alt") for m in (9.0, 9.4, 10.45, 10.9, 11.2)]
ARMS = [("frontW0C", "F0", 0.0), ("frontW0C", "F1", 0.1)]
def one(c):
    d = S.run(c)
    d["G_PAY"] = bool(d["unpaid_per_held"] == d["unpaid_per_held"] and d["unpaid_per_held"] <= 0.10)
    d["G_RAR"] = bool(all(abs(x) <= 0.05 for x in d["rar_dex"][:3]))
    d["ok"] = bool(d["stops"] and d["holds"] and d["lay_ok"] and d["health"] and d["G_PAY"] and d["G_RAR"]); return d
if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    cs = []
    for (W, F, A) in ARMS:
        for fo, m in CELLS:
            rw = RRG["%s|z0.0|k2|%s" % (fo, m)]
            cs.append(dict(footing=fo, logMb=m, k=2, W=W, F=F, A=A, nsh=500, x_ta=rw["x_ta"], x_k=rw["x_k"], X_s=rw["X_s"]))
    cs.sort(key=lambda c: -c["x_ta"])
    with Pool(nw) as p: R = p.map(one, cs)
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"CFT1 Part B (criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}); frontW0C, N_sh 500; energies in M_b v_f^2.")
    for (W, F, A) in ARMS:
        for fo in ("canonical", "alt"):
            rows = sorted([d for d in R if d["F"] == F and d["footing"] == fo], key=lambda d: d["logMb"]); n = sum(d["ok"] for d in rows)
            P(f"[{fo}] {W} {F} {A:g}: {n}/{len(rows)} -> {'FORMS AND PAYS' if n == len(rows) else 'PARTIAL' if n else 'FAILS'}")
            for d in rows:
                g = ("S" if d["stops"] else "-") + ("H" if d["holds"] else "-") + ("L" if d["lay_ok"] else "-") + ("h" if d["health"] else "!") + ("P" if d["G_PAY"] else "$") + ("R" if d["G_RAR"] else "r")
                P(f"   {d['logMb']:5.2f}: D_k {d['D_k']:.3f} f_osc {d['f_osc']:.3f} lay {d['layout_dex']:.3f} dust {d['dust_inside_xk']:.2f} held {d['held_charge']:.1f} | "
                  f"unpaid/q {d['unpaid_per_held']:.4f} farfield/q {d['farfield_per_held']:.3f} | RAR " + " ".join(f"{x:+.3f}" for x in d["rar_dex"]) + f" | clip {d['clip_frac']:.1e} drift {d['E_drift']:.1e} | {g}")
    open(os.path.join(HERE, "cft1_partB.out"), "w").write("\n".join(L) + "\n"); json.dump(R, open(os.path.join(HERE, "cft1_partB.json"), "w"), indent=1, default=float)
