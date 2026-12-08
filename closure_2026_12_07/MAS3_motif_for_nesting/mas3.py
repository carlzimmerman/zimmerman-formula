#!/usr/bin/env python3
"""MAS3: which motif gains the most extra acceleration per level of nesting? Criteria MAS3_CRITERIA.md (frozen,
bbe641ef9d). Engine: MAS2's D3 (mas2_d3.py, read-only; it patches MAS2 D1's engine). Units G = a0 = 1, unscreened,
isolated. --proxy-mutant: proxy with the difference instead of the mean; must FAIL K2 (exit 1). env MAS2_NPROC workers.
kappa = 1/2 FITTED. Adopts nothing."""
import sys, os, json, math, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "MAS2_many_masses_and_nested_scales"))
import mas2_d3 as d3                       # patches d1: cutoff 1e-7 eps, exclusion 1e-5 eps, D3 peak search
d1 = d3.d1; mas2 = d1.mas2

MUT = "--proxy-mutant" in sys.argv
TAG = "mas3_MUTATE" if MUT else "mas3"
S = 1e4; SEED = 20261209; NPROC = d1.NPROC
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def dump(J):
    json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")

def _vecs(args):
    pos, m, eps, rmin, rmax, pts = args
    q = mas2.Quad(rmin, rmax, 10, 300)
    pos, m, eps = np.array(pos), np.array(m), np.array(eps)
    return [q.extra(np.array(p), pos, m, eps).tolist() for p in pts]

def proxy(pool, pos, m, eps, mut=False):
    """1 + max_j |C_j|, C_j = mean of P F at x_j +- eps_j x_hat (the member's own radial term cancels exactly)."""
    rmin, rmax = d1.rmin_d1(pos, eps), d1.rmax_d1(pos)
    ex = np.array([1.0, 0, 0]); pts = []
    for j in range(len(pos)):
        pts += [(pos[j] + eps[j] * ex).tolist(), (pos[j] - eps[j] * ex).tolist()]
    k = max(1, min(len(pts) // 2, 2 * NPROC)); chunks = [pts[i::k] for i in range(k)]
    res = pool.map(_vecs, [(pos.tolist(), m.tolist(), eps.tolist(), rmin, rmax, c) for c in chunks])
    V = np.zeros((len(pts), 3))
    for i, r in enumerate(res):
        V[i::k] = np.array(r)
    C = (V[0::2] - V[1::2]) / 2 if mut else (V[0::2] + V[1::2]) / 2
    return 1 + float(np.max(np.linalg.norm(C, axis=1)))

def gain(pool, mp, mm, mut=False):
    p1 = proxy(pool, *d1.hierarchy_d1(mp, mm, 0.1, 1, S)[:3], mut=mut)
    p2 = proxy(pool, *d1.hierarchy_d1(mp, mm, 0.1, 2, S)[:3], mut=mut)
    return p2 - p1, p1, p2

def rand_motif(rng, N):
    pos = []
    while len(pos) < N:
        p = rng.uniform(-1, 1, 3)
        if p @ p <= 1: pos.append(p)
    return np.array(pos), 10 ** rng.uniform(-1, 0, N)

def graded(label, mp, mm, lam, D):
    pos, m, eps, size = d1.hierarchy_d1(mp, mm, lam, D, S)
    return d1.peak_row(label, pos, m, eps, list(range(len(pos))))

def main():
    J = {"mutate": MUT}
    D1J = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    c = D1J["E0"]["cfg"]; m1p, m1m = np.array(c["pos"]), np.array(c["m"])
    pool = Pool(NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
    P(f"MAS3 {'MUTATE ' if MUT else ''}run; {NPROC} workers")
    if MUT:
        g, p1, p2 = gain(pool, m1p, m1m, mut=True); pool.close()
        d = abs(p2 - 2.3691); J.update(P2=p2, K2=d)
        P(f"MUTANT proxy at MAS1 motif depth 2: {p2:.4f} vs graded 2.3691: |d| {d:.4f} -> {'K2 FAIL (caught, as required)' if d > 0.02 else 'K2 PASS (not caught)'}")
        dump(J); sys.exit(1 if d > 0.02 else 0)
    # K1
    P("\n== K1 ==")
    r = graded("MAS1 motif lambda 0.1 D 2", m1p, m1m, 0.1, 2)
    J["K1"] = {"A": r["A"], "d": abs(r["A"] - 2.3691)}
    P(f"K1: {r['A']:.4f} vs 2.3691: |d| {J['K1']['d']:.4f} (line 0.005) -> {'PASS' if J['K1']['d'] <= 0.005 else 'FAIL -> GRADER FAILED'}")
    g0 = gain(pool, m1p, m1m); P(f"MAS1 motif proxy: P(1) {g0[1]:.4f}, P(2) {g0[2]:.4f}, g {g0[0]:+.4f}"); J["mas1_proxy"] = g0; dump(J)
    # search
    P("\n== Search (proxy g = P(2) - P(1), lambda 0.1) ==")
    rng = np.random.default_rng(SEED); J["search"] = {}
    for N in (3, 4, 6, 8):
        t0 = time.time(); starts = []
        for i in range(24):
            mp, mm = rand_motif(rng, N); starts.append((gain(pool, mp, mm)[0], mp, mm))
        if N == 6: starts.append((g0[0], m1p, m1m))
        starts.sort(key=lambda t: -t[0]); best = None
        for g, mp, mm in starts[:3]:
            cur = (g, mp, mm)
            for st in range(30):
                p2 = cur[1] + rng.normal(0, 0.1, cur[1].shape); nr = np.linalg.norm(p2, axis=1); p2[nr > 1] /= nr[nr > 1][:, None]
                m2 = cur[2] * 10 ** rng.normal(0, 0.15, cur[2].shape)
                g2 = gain(pool, p2, m2)[0]
                if g2 > cur[0]: cur = (g2, p2, m2)
            if best is None or cur[0] > best[0]: best = cur
        J["search"][str(N)] = {"g": best[0], "pos": best[1].tolist(), "m": best[2].tolist(), "top_random": starts[0][0]}
        P(f"  N {N}: best random g {starts[0][0]:+.4f}; after climbing {best[0]:+.4f}  [{time.time() - t0:.0f} s]"); dump(J)
    pool.close(); pool.join()
    # graded per N, depth 1-2, lambda 0.1
    P("\n== Graded (MAS2 D3 peak search) ==")
    J["graded"] = {}
    pool = Pool(NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
    for N in (3, 4, 6, 8):
        b = J["search"][str(N)]; mp, mm = np.array(b["pos"]), np.array(b["m"])
        r1 = graded(f"N {N} lambda 0.1 D 1", mp, mm, 0.1, 1); r2 = graded(f"N {N} lambda 0.1 D 2", mp, mm, 0.1, 2)
        p2 = gain(pool, mp, mm)[2]; k2 = abs(r2["A"] - p2)
        J["graded"][str(N)] = {"A1": r1["A"], "A2": r2["A"], "step": r2["A"] - r1["A"], "K2": k2, "rows": [r1, r2]}
        P(f"  N {N}: graded step {r2['A'] - r1['A']:+.4f}; K2 |A - P| {k2:.4f} {'PASS' if k2 <= 0.02 else 'FAIL -> NOT EVALUABLE'}"); dump(J)
    pool.close(); pool.join()
    Nb = max((3, 4, 6, 8), key=lambda n: J["search"][str(n)]["g"]); b = J["search"][str(Nb)]
    mp, mm = np.array(b["pos"]), np.array(b["m"])
    P(f"\n== Overall best motif: N {Nb} (proxy g {b['g']:+.4f}); depth 1-3, lambda 0.1 and 0.03 ==")
    rows = {"0.1": {"1": J["graded"][str(Nb)]["rows"][0], "2": J["graded"][str(Nb)]["rows"][1]}, "0.03": {}}
    rows["0.03"]["1"] = rows["0.1"]["1"]
    rows["0.1"]["3"] = graded(f"best N {Nb} lambda 0.1 D 3", mp, mm, 0.1, 3); dump(J)
    rows["0.03"]["2"] = graded(f"best N {Nb} lambda 0.03 D 2", mp, mm, 0.03, 2)
    rows["0.03"]["3"] = graded(f"best N {Nb} lambda 0.03 D 3", mp, mm, 0.03, 3)
    J["best"] = {"N": Nb, "rows": rows}
    a = {lam: [rows[lam][str(d)]["A"] for d in (1, 2, 3)] for lam in rows}
    ok = all(rows[l][str(d)]["Q4_pass"] and rows[l][str(d)]["Q7_pass"] for l in rows for d in (1, 2, 3)) and J["graded"][str(Nb)]["K2"] <= 0.02
    s1, s2 = a["0.1"][1] - a["0.1"][0], a["0.1"][2] - a["0.1"][1]
    word = ("FASTER MOTIF FOUND" if (s1 >= 0.64 and s2 >= 0.64) else "NO FASTER MOTIF FOUND") if (ok and J["K1"]["d"] <= 0.005) else "NOT EVALUABLE"
    J["word"] = word
    for lam in ("0.1", "0.03"):
        st = (a[lam][2] - a[lam][0]) / 2
        P(f"  lambda {lam}: A(1/2/3) = {a[lam][0]:.4f} / {a[lam][1]:.4f} / {a[lam][2]:.4f}; steps {a[lam][1]-a[lam][0]:+.4f}, {a[lam][2]-a[lam][1]:+.4f}; "
          f"levels for 10 a0 at this gain {3 + (10 - a[lam][2]) / st:.1f}; A_out(3) {rows[lam]['3'].get('A_out', float('nan')):.4f}")
    P(f"\nWORD: {word}  (lambda 0.1 steps {s1:+.4f}, {s2:+.4f}; line 0.64 both; MAS2 best +0.518 / +0.542)")
    dump(J)

if __name__ == "__main__":
    main()
