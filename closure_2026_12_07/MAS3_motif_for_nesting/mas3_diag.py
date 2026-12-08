#!/usr/bin/env python3
"""MAS3 diagnosis (POST RESULT, information; no word): why does K2 fail on the N 8 motif (proxy P(2) vs graded A(2),
|d| 0.176) when it passes on N 3, 4, 6 (<= 0.005)? Two readings: (a) the proxy is wrong (a close neighbour inside the
+-eps samples), or (b) the graded search missed a higher peak near the proxy's member (then A is a lower bound).
Reads mas3.json. Steps: member separations in eps for every N's best motif; proxy per member at depth 2 (lambda 0.1);
for the proxy's top member: the member picture from 6 points at r = 0.3, 1, 3 eps (C stability); the D3 peak search
restricted to that member (same engine as the graded rows). Light: run with MAS2_NPROC=2. Outputs mas3_diag.json/.out.
kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas3 as M
d1 = M.d1

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def per_member_C(pool, pos, m, eps, r_over_eps, axes):
    """mean of P F at x_j +- r eps_j u over the given axes (own term cancels by symmetry); returns 1 + |C_j| per member."""
    rmin, rmax = d1.rmin_d1(pos, eps), d1.rmax_d1(pos)
    pts = []
    for j in range(len(pos)):
        for u in axes:
            pts += [(pos[j] + r_over_eps * eps[j] * u).tolist(), (pos[j] - r_over_eps * eps[j] * u).tolist()]
    k = max(1, min(len(pts) // 2, 4 * M.NPROC)); chunks = [pts[i::k] for i in range(k)]
    res = pool.map(M._vecs, [(pos.tolist(), m.tolist(), eps.tolist(), rmin, rmax, c) for c in chunks])
    V = np.zeros((len(pts), 3))
    for i, r in enumerate(res):
        V[i::k] = np.array(r)
    V = V.reshape(len(pos), len(axes), 2, 3)
    Cax = V.mean(2)                          # per member, per axis
    C = Cax.mean(1)
    return 1 + np.linalg.norm(C, axis=1), np.max(np.linalg.norm(Cax - C[:, None, :], axis=2), axis=1)

def main():
    J = json.load(open(os.path.join(HERE, "mas3.json"))); D = {}
    P(f"MAS3 diagnosis; {M.NPROC} workers")
    P("\n== Closest member pair of each N's best motif (motif units; eps = 0.05 at every level) ==")
    for N in ("3", "4", "6", "8"):
        p = np.array(J["search"][N]["pos"]); dm = min(np.linalg.norm(p[i] - p[j]) for i in range(len(p)) for j in range(i))
        D[f"sep_{N}"] = dm / 0.05
        P(f"  N {N}: closest pair {dm:.4f} = {dm / 0.05:.2f} eps; graded K2 {J['graded'][N]['K2']:.4f}")
    b = J["search"]["8"]; mp, mm = np.array(b["pos"]), np.array(b["m"])
    pos, m, eps, size = d1.hierarchy_d1(mp, mm, 0.1, 2, M.S)
    pool = Pool(M.NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
    ex = [np.array([1.0, 0, 0])]; ax3 = list(np.eye(3))
    P1, _ = per_member_C(pool, pos, m, eps, 1.0, ex)
    order = np.argsort(-P1)
    P(f"\n== N 8, depth 2, lambda 0.1: proxy (x-axis, r = eps) per member; max {P1[order[0]]:.4f} at member {order[0]} "
      f"(the graded row: A 2.2906, peak near member 63) ==")
    P("  top 8: " + ", ".join(f"{j}: {P1[j]:.4f}" for j in order[:8]))
    D["proxy_x"] = P1.tolist(); D["top"] = order[:8].tolist()
    P("\n== Member picture with 3 axes at r = 0.3 / 1 / 3 eps (stability of C), top 4 proxy members and member 63 ==")
    D["picture"] = {}
    for r in (0.3, 1.0, 3.0):
        Pr, sp = per_member_C(pool, pos, m, eps, r, ax3)
        D["picture"][str(r)] = {"P": Pr.tolist(), "spread": sp.tolist()}
        P(f"  r {r:>3} eps: " + ", ".join(f"{j}: {Pr[j]:.4f} (spread {sp[j]:.3f})" for j in list(order[:4]) + [63]))
    pool.close(); pool.join()
    for j in list(order[:2]):
        nd = d1.nn_dist(pos, j) / eps[j]
        P(f"\n== D3 peak search restricted to member {j} (nearest neighbour {nd:.2f} eps) ==")
        r = d1.peak_row(f"N 8 D 2 member {j} only", pos, m, eps, [int(j)])
        D[f"restricted_{j}"] = r
    json.dump(D, open(os.path.join(HERE, "mas3_diag.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mas3_diag.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
