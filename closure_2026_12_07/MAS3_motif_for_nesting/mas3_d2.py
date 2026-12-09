#!/usr/bin/env python3
"""MAS3 D2 (POST RESULT; MAS3_D2.md committed alone first, 81e348ad13): the two D1 guarded best motifs (N 8, k 5 and
k 3, as saved) graded at lambda 0.03, depths 1-3 (MAS2 D3 peak search; K2, K4, K5, Q4, Q7). One motif per process:
env MAS3_D2_K = 5 or 3; MAS2_NPROC workers. Checkpointed after every row (mas3_d2_k{K}.json); a rerun resumes.
--mutant: the K2 gate dropped, on the frozen N 8 motif's saved lambda 0.03 steps (no compute); exits 1 when it is
caught. kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mas3 as M
d1 = M.d1
LINE = 0.64; LAM = 0.03; MUT = "--mutant" in sys.argv
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def min_sep_lam(mp, mm, lam, D):
    pos, m, eps, size = d1.hierarchy_d1(mp, mm, lam, D, M.S)
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2); np.fill_diagonal(d, np.inf)
    return float(np.min(d.min(1) / eps))

def word(s1, s2, ok):
    return "NOT EVALUABLE" if not ok else ("FASTER AT LAMBDA 0.03" if (s1 >= LINE and s2 >= LINE) else "NOT FASTER AT LAMBDA 0.03")

def mutant():
    F = json.load(open(os.path.join(HERE, "mas3_finish.json")))["rows"]; G = json.load(open(os.path.join(HERE, "mas3.json")))["graded"]["8"]
    A1, A2, A3 = G["A1"], F["0.03|2"]["A"], F["0.03|3"]["A"]; s1, s2 = A2 - A1, A3 - A2
    wm = word(s1, s2, True); wt = word(s1, s2, G["K2"] <= 0.02)
    P(f"MAS3 D2 MUTANT (K2 gate dropped) on the frozen N 8 motif: steps {s1:+.4f} / {s2:+.4f}; mutant word {wm}; "
      f"true word (K2 {G['K2']:.4f}) {wt} -> {'CAUGHT' if wm != wt else 'NOT CAUGHT'}")
    json.dump({"s1": s1, "s2": s2, "mutant": wm, "true": wt}, open(os.path.join(HERE, "mas3_d2_MUTATE.json"), "w"), indent=1)
    open(os.path.join(HERE, "mas3_d2_MUTATE.out"), "w").write("\n".join(out) + "\n")
    sys.exit(1 if wm != wt else 0)

def main():
    k = int(os.environ["MAS3_D2_K"]); FJ = os.path.join(HERE, f"mas3_d2_k{k}.json")
    J = json.load(open(FJ)) if os.path.exists(FJ) else {}
    D1 = json.load(open(os.path.join(HERE, f"mas3_d1_k{k}.json")))
    b = D1["search"][f"{k}|8"]; mp, mm = np.array(b["pos"]), np.array(b["m"]); A1_d1 = D1["graded"][f"{k}|8"]["A1"]
    def dump():
        json.dump(J, open(FJ, "w"), indent=1, default=float)
        open(os.path.join(HERE, f"mas3_d2_k{k}.out"), "a").write("\n".join(out) + "\n"); out.clear()
    P(f"MAS3 D2; guard k {k} best N 8 motif; lambda {LAM}; {M.NPROC} workers")
    if "K4" not in J:
        seps = [min_sep_lam(mp, mm, LAM, D) for D in (1, 2, 3)]
        J["K4"] = {"seps": seps, "pass": min(seps) >= k}; dump()
    P(f"K4: min separations depth 1/2/3 {', '.join(f'{s:.2f}' for s in J['K4']['seps'])} eps vs guard {k} -> {'PASS' if J['K4']['pass'] else 'FAIL'}")
    if "P2" not in J:
        pool = Pool(M.NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
        J["P2"] = M.proxy(pool, *d1.hierarchy_d1(mp, mm, LAM, 2, M.S)[:3]); pool.close(); dump()
    for D in (1, 2, 3):
        key = f"D{D}"
        if key not in J:
            J[key] = M.graded(f"k {k} best N 8 lambda {LAM} D {D}", mp, mm, LAM, D); dump()
        else:
            P(f"  (resumed) D {D}: A = {J[key]['A']:.4f}")
        if D == 1:
            d5 = abs(J["D1"]["A"] - A1_d1)
            P(f"K5: lambda {LAM} depth-1 A {J['D1']['A']:.4f} vs D1's {A1_d1:.4f}: |d| {d5:.4f} (line 0.0005) -> {'PASS' if d5 <= 0.0005 else 'FAIL -> GRADER FAILED'}")
            if d5 > 0.0005:
                dump(); sys.exit(1)
    A = [J[f"D{D}"]["A"] for D in (1, 2, 3)]; s1, s2 = A[1] - A[0], A[2] - A[1]
    k2 = abs(A[1] - J["P2"]); q = all(J[f"D{D}"]["Q4_pass"] and J[f"D{D}"]["Q7_pass"] for D in (1, 2, 3))
    ok = q and k2 <= 0.02 and J["K4"]["pass"]; w = word(s1, s2, ok)
    lv = 3 + (10 - A[2]) / s2 if s2 > 0 else float("inf")
    J.update(steps=[s1, s2], K2=k2, word=w, levels_10a0=lv)
    P(f"K2: proxy P(2) {J['P2']:.4f} vs graded {A[1]:.4f}: |d| {k2:.4f} -> {'PASS' if k2 <= 0.02 else 'FAIL'}")
    P(f"k {k}: lambda {LAM} A(1/2/3) = {A[0]:.4f} / {A[1]:.4f} / {A[2]:.4f}; steps {s1:+.4f}, {s2:+.4f}; "
      f"A_out(3) {J['D3']['A_out']:.4f}; levels for 10 a0 at the second step {lv:.1f}")
    P(f"\nk {k} D2 word: {w}  (line {LINE} on both lambda {LAM} steps)"); dump()

if __name__ == "__main__":
    mutant() if MUT else main()
