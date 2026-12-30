#!/usr/bin/env python3
"""D06 second half: repeat the carry-forward minimax search with the D05 pair term switched on.

Same space, grader and objective as w1_minimax.py, but every point is graded with
`w1_pairlib.grade_env` (the N3 pair term carried into p5, p6 and p7, faithful `ringdv`
geometry). To keep the run inside this wave's budget the carried-forward population is the
saved 20,000 random points **restricted to the promising region of the coarse grade**
(W_coarse <= 1.9, plus the 4 saved parameter sets and the plain minimax points) — the
restriction is disclosed and does not affect the kill line, which only asks whether *any*
carried-forward point meets all nine rows.

    python3 -B -W ignore w1_env_joint.py both

Writes w1_env_joint_{foot}.json and w1_env_joint.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EP = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
sys.path.insert(0, EP); sys.path.insert(0, HERE)
import evp1_lib as E
import w1_pairlib as W

ALL9 = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19"]
NW = int(os.environ.get("NW", "10")); CUT = float(os.environ.get("CUT", "1.9"))
FOOT = None
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

def unpack(u):
    u = np.clip(u, 0, 1)
    d = dict(X0=10 ** (np.log10(2) + u[0] * np.log10(150)), a=-.6 + 1.2 * u[1], b=2 * u[2],
             s0=0. if u[3] < .15 else 10 ** (-2 + 2 * (u[3] - .15) / .85), k=3 * u[4],
             p=15 ** u[5], w=1. if u[6] > .6 else .4 + u[6], q=float(u[7]), reads=int(u[8] > .5))
    if u[9] > .97: d["X0"] = np.inf
    if u[9] < .03: d["X0"] = 0.
    return d

def rows(u):
    g = W.grade_env(unpack(np.asarray(u, float)), FOOT, "N3", "ringdv")
    return [min(float(g[k]), 99.) if np.isfinite(g[k]) else 99. for k in ALL9] + [float(g["p1b"])]

def work(u):
    return rows(u)

def batch(U):
    with get_context("fork").Pool(NW) as Q:
        return np.array(Q.map(work, list(U), chunksize=max(1, len(U) // (4 * NW))))

for FOOT in ("canonical", "alt"):
    t0 = time.time()
    P("=" * 100)
    P(f"D06 joint search with the D05 pair term on [{FOOT}]  (N3, ringdv, p5/p6/p7 regraded)")
    P("=" * 100)
    Z = np.load(os.path.join(REPO, "_external_data", "evp1", f"search_{FOOT}.npz"))
    U0, V0 = Z["U"], Z["V"]
    Wc = V0[:, :9].max(1)
    sel = np.flatnonzero(Wc <= CUT)
    P(f"  saved random points {len(U0)}; carried into the joint grade (coarse W <= {CUT}): {len(sel)}")
    j1 = json.load(open(os.path.join(EP, f"evp1_search_{FOOT}.json")))
    j2 = json.load(open(os.path.join(EP, f"evp1_second_look_{FOOT}.json")))
    SV = [("search", j1["with row 1b, without part 7"]["set"]),
          ("second_look", j2["the same without row 1c (the page with addendum A1)"]["set"])]
    PM = json.load(open(os.path.join(HERE, f"w1_minimax_plain_{FOOT}.json")))["minimax_point"]
    def to_u(Ps):
        u = np.zeros(10); X = Ps["X0"]
        u[0] = 0. if not np.isfinite(X) else np.clip((np.log10(max(X, 1e-300)) - np.log10(2)) / np.log10(150), 0, 1)
        u[1] = (Ps["a"] + .6) / 1.2; u[2] = Ps["b"] / 2
        s0 = Ps["s0"]; u[3] = 0. if s0 == 0 else .15 + .85 * (math.log10(max(s0, 1e-4)) + 2) / 2
        u[4] = Ps["k"] / 3; u[5] = math.log(max(Ps["p"], 1e-9)) / math.log(15)
        u[6] = 1.0 if Ps["w"] >= 1 else Ps["w"] - .4; u[7] = Ps["q"]; u[8] = 1. if Ps["reads"] else 0.
        u[9] = 1.0 if not np.isfinite(X) else (0.0 if X == 0 else .5)
        return np.clip(u, 0, 1)
    extra_u = [to_u(PM)] + [to_u(p) for _, p in SV]
    Ug = np.vstack([U0[sel], np.array(extra_u)])
    V = batch(Ug)
    P(f"  [{time.time() - t0:.0f} s] regraded {len(Ug)} points on the full nine rows with the pair term")
    i = int(np.argmin(V[:, :9].max(1)))
    P(f"  W_min = {V[i, :9].max():.4f} at " + " ".join(f"{k}={V[i, j]:.3f}" for j, k in enumerate(ALL9))
      + f" | p1b={V[i, 9]:.3f}")
    P(f"  meeting all nine: {int((V[:, :9] <= 1).all(1).sum())};"
      f" meeting all except p7: {int((V[:, [0,1,2,3,4,5,7,8]] <= 1).all(1).sum())}")
    for tag, p in SV:
        j = len(Ug) - len(SV) + [t for t, _ in SV].index(tag)
        P(f"  saved '{tag}': " + " ".join(f"{k}={V[j, t]:.3f}" for t, k in enumerate(ALL9)))
    # a short minimax climb inside the joint grade
    rng = np.random.default_rng(20261231 + E.FEET.index(FOOT))
    starts = Ug[np.argsort(V[:, :9].max(1))[:10]]
    Wc2 = list(V[:, :9].max(1)[np.argsort(V[:, :9].max(1))[:10]])
    st = .12; C = [np.array(s, float) for s in starts]; AR = list(zip(Ug, V))
    for it in range(max(4, int(12 * float(os.environ.get("REDUCE", "1"))))):
        cand = np.vstack([np.clip(c + st * rng.normal(size=(12, 10)) * (rng.random((12, 10)) < .5), 0, 1) for c in C])
        Vc = batch(cand)
        moved = False
        for k in range(len(C)):
            v = Vc[k * 12:(k + 1) * 12]; w = v[:, :9].max(1); j = int(np.argmin(w))
            AR.append((cand[k * 12 + j].copy(), v[j].copy()))
            if w[j] < Wc2[k] - 1e-12:
                C[k], Wc2[k] = cand[k * 12 + j], float(w[j]); moved = True
        if not moved:
            st = max(st * .6, .01)
    VV = np.array([a[1] for a in AR]); j = int(np.argmin(VV[:, :9].max(1)))
    P(f"  after the joint climb: W_min = {VV[j, :9].max():.4f} at "
      + " ".join(f"{k}={VV[j, t]:.3f}" for t, k in enumerate(ALL9)))
    res = dict(foot=FOOT, n_carried=int(len(Ug)), W_min=float(V[i, :9].max()),
               W_min_after_climb=float(VV[j, :9].max()), minimax_vector=[float(x) for x in VV[j]],
               n_feasible=int((VV[:, :9] <= 1).all(1).sum()),
               n_all_but_p7=int((VV[:, [0, 1, 2, 3, 4, 5, 7, 8]] <= 1).all(1).sum()),
               saved={tag: [float(x) for x in V[len(Ug) - len(SV) + t]] for t, (tag, _) in enumerate(SV)},
               cut=CUT, seconds=float(time.time() - t0))
    json.dump(res, open(os.path.join(HERE, f"w1_env_joint_{FOOT}.json"), "w"), indent=1, default=float)
    P(f"[{time.time() - t0:.0f} s] done {FOOT}")
with open(os.path.join(HERE, "w1_env_joint.out"), "a") as fh:
    fh.write("\n".join(OUT) + "\n")
