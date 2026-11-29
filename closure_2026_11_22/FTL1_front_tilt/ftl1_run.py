#!/usr/bin/env python3
"""FTL1 runner (FROZEN_CRITERIA.md). Usage: nice -n 19 python3 -I -B ftl1_run.py [workers]"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import Pool
import ftl1_shells as S
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
SNAP = [(2.8, 0.1675), (2.5, 0.1892), (2.2, 0.2159), (1.0, 0.4237), (0.3, 0.7435), (0.0, 0.9999)]
H7 = {"canonical": 0.722, "alt": 0.725}; H9 = {"canonical": 1.004, "alt": 1.050}
def cfg(fo, lM, W, A):
    rw = RRG["%s|z0.0|k2|%s" % (fo, lM)]
    return dict(footing=fo, logMb=lM, k=2, W=W, F="F1", A=A, nsh=500, x_ta=rw["x_ta"], x_k=rw["x_k"], X_s=rw["X_s"], snap=SNAP)
def one(c):
    d = S.run(c); d.pop("_snaps", None); return d
if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    cs = [cfg(fo, lM, W, A) for fo in ("canonical", "alt") for lM in (9.4, 10.9) for W in ("frontW0", "frontW0L") for A in (0.3, 1.0, 3.0)]
    cs += [cfg("canonical", 10.9, "apo", 1.0), cfg("canonical", 9.4, "apo", 1.0)]
    with Pool(nw) as p: R = p.map(one, cs)
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"FTL1 (criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}). f = R_set95 / R_fold.")
    words = {}
    for d in R:
        sn = {round(x["z"], 1): x for x in d["snaps"]}
        f = {z: (sn[z].get("R_set95", float("nan")) / sn[z]["R_fold"]) if z in sn else float("nan") for z in (2.8, 2.5, 2.2, 1.0, 0.3, 0.0)}
        fs = {z: (sn[z].get("R_settled", float("nan")) / sn[z]["R_fold"]) if z in sn else float("nan") for z in (2.8, 2.5, 2.2, 1.0, 0.3, 0.0)}
        fhi = np.nanmax([f[2.8], f[2.5], f[2.2]]) if not all(np.isnan([f[2.8], f[2.5], f[2.2]])) else float("nan")
        h7 = bool(fhi == fhi and fhi <= H7[d["footing"]]) or (fhi != fhi)        # no held charge at z > 2.2 counts as met (nothing stands)
        h9 = bool(f[0.3] == f[0.3] and f[0.3] >= H9[d["footing"]])
        w = "MEETS H7/H9" if h7 and h9 else "FAILS AT H7" if h9 else "FAILS AT H9" if h7 else "FAILS BOTH"
        if d["W"] != "apo": words.setdefault((d["W"], d["footing"]), []).append(w)
        P(f"  {d['W']:9s} A {d['A']:<4g} [{d['footing']}] {d['logMb']}: f " + " ".join(f"z{z}:{f[z]:.2f}" for z in (2.8, 2.5, 2.2, 1.0, 0.3, 0.0))
          + f" | tilt {f[0.3] / fhi if fhi == fhi else float('nan'):.2f} | settled-version z2.5 {fs[2.5]:.2f} z0.3 {fs[0.3]:.2f} | D_k {d['D_k']:.2f} forms {d['forms']} | {w}")
    for k, v in sorted(words.items()): P(f"[{k[1]}] {k[0]}: " + ", ".join(f"{x} x{v.count(x)}" for x in sorted(set(v))))
    open(os.path.join(HERE, "ftl1.out"), "w").write("\n".join(L) + "\n"); json.dump(R, open(os.path.join(HERE, "ftl1.json"), "w"), indent=1, default=float)
