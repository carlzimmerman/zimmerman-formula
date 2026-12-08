#!/usr/bin/env python3
"""MAS3 finish (process change, not a departure): the full run (mas3.py) was stopped by PID at 00:35 UTC on 2026-12-08
during the overall best motif's lambda 0.1 depth-3 row, on a machine-load request (load 57, swap 10.1 of 11.3 GB), with
K1, the search and the per-N graded rows already printed and saved in mas3.json. This script reads those from mas3.json
and runs the same remaining block as mas3.py lines 108-127 (same functions, same rows, same word logic) with fewer
workers, saving after every row (checkpoint; rerun resumes from the saved rows). Outputs mas3_finish.json / .out.
kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas3 as M

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def main():
    J = json.load(open(os.path.join(HERE, "mas3.json")))
    FJ = os.path.join(HERE, "mas3_finish.json")
    F = json.load(open(FJ)) if os.path.exists(FJ) else {}
    def save():
        json.dump(F, open(FJ, "w"), indent=1, default=float)
        open(os.path.join(HERE, "mas3_finish.out"), "a").write("\n".join(out) + "\n"); out.clear()
    Nb = max((3, 4, 6, 8), key=lambda n: J["search"][str(n)]["g"]); b = J["search"][str(Nb)]
    mp, mm = np.array(b["pos"]), np.array(b["m"])
    P(f"MAS3 finish; {M.NPROC} workers; overall best motif N {Nb} (proxy g {b['g']:+.4f}), from mas3.json")
    G = J["graded"][str(Nb)]
    rows = {"0.1": {"1": G["rows"][0], "2": G["rows"][1]}, "0.03": {"1": G["rows"][0]}}
    for k, v in F.get("rows", {}).items():
        lam, d = k.split("|"); rows[lam][d] = v
    F.setdefault("rows", {})
    for lam, D in (("0.1", 3), ("0.03", 2), ("0.03", 3)):
        if str(D) in rows[lam]:
            P(f"  (resumed) lambda {lam} D {D}: A = {rows[lam][str(D)]['A']:.4f}"); continue
        r = M.graded(f"best N {Nb} lambda {lam} D {D}", mp, mm, float(lam), D)
        rows[lam][str(D)] = r; F["rows"][f"{lam}|{D}"] = r; save()
    a = {lam: [rows[lam][str(d)]["A"] for d in (1, 2, 3)] for lam in rows}
    ok = all(rows[l][str(d)]["Q4_pass"] and rows[l][str(d)]["Q7_pass"] for l in rows for d in (1, 2, 3)) and G["K2"] <= 0.02
    s1, s2 = a["0.1"][1] - a["0.1"][0], a["0.1"][2] - a["0.1"][1]
    word = ("FASTER MOTIF FOUND" if (s1 >= 0.64 and s2 >= 0.64) else "NO FASTER MOTIF FOUND") if (ok and J["K1"]["d"] <= 0.005) else "NOT EVALUABLE"
    F.update(N=Nb, word=word, steps_0p1=[s1, s2], K2=G["K2"])
    for lam in ("0.1", "0.03"):
        st = (a[lam][2] - a[lam][0]) / 2
        P(f"  lambda {lam}: A(1/2/3) = {a[lam][0]:.4f} / {a[lam][1]:.4f} / {a[lam][2]:.4f}; steps {a[lam][1]-a[lam][0]:+.4f}, {a[lam][2]-a[lam][1]:+.4f}; "
          f"levels for 10 a0 at this gain {3 + (10 - a[lam][2]) / st:.1f}; A_out(3) {rows[lam]['3'].get('A_out', float('nan')):.4f}")
    P(f"\nWORD: {word}  (lambda 0.1 steps {s1:+.4f}, {s2:+.4f}; line 0.64 both; MAS2 best +0.518 / +0.542; K2 on this motif {G['K2']:.4f})")
    save()

if __name__ == "__main__":
    main()
