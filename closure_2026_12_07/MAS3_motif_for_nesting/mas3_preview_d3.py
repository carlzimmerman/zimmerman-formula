#!/usr/bin/env python3
"""MAS3 PREVIEW (POST RESULT, not a word): the member-picture proxy at depth 3 (lambda 0.1) for each guard's overall best
motif, while their graded depth-3 rows run. Check row first: MAS1's motif at depth 3, where MAS2 D3 graded 2.911.
The proxy matched the frozen N 8 depth-3 graded row's own peak member to 0.004 (2.8532 vs 2.8575). Decides nothing:
the D1 words come only from the graded rows (MAS3_D1.md). Kappa = 1/2 FITTED. Adopts nothing."""
import os, json, numpy as np
from multiprocessing import Pool
import mas3 as M
d1 = M.d1; HERE = os.path.dirname(os.path.abspath(__file__)); out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def main():
    pool = Pool(M.NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
    J = {}
    c = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))["E0"]["cfg"]
    rows = [("MAS1 motif (check, graded 2.911)", np.array(c["pos"]), np.array(c["m"]), None)]
    for k in (5, 3):
        Jk = json.load(open(os.path.join(HERE, f"mas3_d1_k{k}.json"))); b = Jk["search"][f"{k}|8"]; g = Jk["graded"][f"{k}|8"]
        rows.append((f"k {k} best N 8", np.array(b["pos"]), np.array(b["m"]), g["A2"]))
    P(f"MAS3 PREVIEW (proxy at depth 3, lambda 0.1; not a word); {M.NPROC} workers")
    for lab, mp, mm, A2 in rows:
        p3 = M.proxy(pool, *d1.hierarchy_d1(mp, mm, 0.1, 3, M.S)[:3])
        s = f"  {lab}: P(3) {p3:.4f}"
        if A2 is not None:
            s += f"; graded A(2) {A2:.4f}; preview step 2->3 {p3 - A2:+.4f} (line 0.64)"
        P(s); J[lab] = {"P3": p3, "A2": A2}
        json.dump(J, open(os.path.join(HERE, "mas3_preview_d3.json"), "w"), indent=1)
        open(os.path.join(HERE, "mas3_preview_d3.out"), "w").write("\n".join(out) + "\n")
    pool.close()
if __name__ == "__main__":
    main()
