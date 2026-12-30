#!/usr/bin/env python3
"""D06: corrected minimax / carry-forward search on EVP1 (FROZEN_CRITERIA.md section 1).

Every saved random point and every saved parameter set is regraded on the full nine-row grid
and carried forward; the local search minimises the frozen page's own objective, the largest
excess over a line, instead of EVP1's capped sum. Two modes:
    plain : the nine rows as the record computes them
    env   : the same nine rows with the D05 N3 pair term applied to p5, p6 and p7

    python3 -B -W ignore w1_minimax.py plain|env [canonical|alt]

Writes w1_minimax_<mode>_<foot>.json and appends to w1_minimax.out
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

MODE = sys.argv[1] if len(sys.argv) > 1 else "plain"
FOOT = sys.argv[2] if len(sys.argv) > 2 else "canonical"
NW = int(os.environ.get('NW', '12'))
ALL9 = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19"]
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

def unpack(u, hold=None):
    """exactly evp1.py's unit cube -> rule set"""
    u = np.clip(u, 0, 1)
    d = dict(X0=10 ** (np.log10(2) + u[0] * np.log10(150)), a=-.6 + 1.2 * u[1], b=2 * u[2],
             s0=0. if u[3] < .15 else 10 ** (-2 + 2 * (u[3] - .15) / .85), k=3 * u[4],
             p=15 ** u[5], w=1. if u[6] > .6 else .4 + u[6], q=float(u[7]), reads=int(u[8] > .5))
    if u[9] > .97: d["X0"] = np.inf
    if u[9] < .03: d["X0"] = 0.
    if hold: d.update(hold)
    return d

def rows(u):
    """nine-row vector (plus p1b as a tenth, reported only) on the full grid"""
    Pset = unpack(u)
    g = W.grade_env(Pset, FOOT) if MODE == "env" else E.grade(Pset, FOOT)
    v = [min(float(g[k]), 99.) if np.isfinite(g[k]) else 99. for k in ALL9] + \
        [min(float(g["p1b"]), 99.) if np.isfinite(g["p1b"]) else 99.]
    return v

def work(u):
    return rows(np.asarray(u, float))

def batch(U):
    with get_context("fork").Pool(NW) as Q:
        return np.array(Q.map(work, list(U), chunksize=max(1, len(U) // (4 * NW))))

if MODE == "env":            # build the pair-term kernels once, before any fork (shared copy-on-write)
    W.delta_p7({"X0": 10., "a": 0., "b": 0., "s0": 0., "k": 0., "p": 1., "reads": 0, "w": 1., "q": 1.}, FOOT, "N1", geom="ring0")
    W.delta_p7({"X0": 10., "a": 0., "b": 0., "s0": 0., "k": 0., "p": 1., "reads": 0, "w": 1., "q": 1.}, FOOT, "N1", geom="ringdv")

t0 = time.time()
P("=" * 100)
P(f"D06 carry-forward minimax search [{MODE}] footing {FOOT}")
P("=" * 100)
U0 = np.load(os.path.join(REPO, "_external_data", "evp1", f"search_{FOOT}.npz"))["U"]
P(f"  saved random sets: {len(U0)}; regrading every one of them on the full nine-row grid ...")

V = batch(U0)
assert V.shape == (len(U0), 10)
AR = [(U0[i], V[i]) for i in range(len(U0))]
P("  [%.0f s] done; worst excess over the nine rows: min %.4f, median %.4f"
  % (time.time() - t0, V[:, :9].max(1).min(), np.median(V[:, :9].max(1))))
n_feas = int((V[:, :9] <= 1).all(1).sum())
n_no7 = int((V[:, [0, 1, 2, 3, 4, 5, 7, 8]] <= 1).all(1).sum())
P(f"  random sets meeting all nine: {n_feas}; meeting every row except p7: {n_no7}")

# ---- every saved parameter set, carried forward
SAVED = []
j1 = json.load(open(os.path.join(EP, f"evp1_search_{FOOT}.json")))
j2 = json.load(open(os.path.join(EP, f"evp1_second_look_{FOOT}.json")))
for nm, d in list(j1.items()) + list(j2.items()):
    if isinstance(d, dict) and "set" in d:
        SAVED.append((nm, d["set"]))
def to_u(Pset):
    """invert unpack for the eight continuous keys + two switches"""
    u = np.zeros(10)
    X = Pset["X0"]
    u[0] = 0. if not np.isfinite(X) else np.clip((np.log10(max(X, 1e-300)) - np.log10(2)) / np.log10(150), 0, 1)
    u[1] = (Pset["a"] + .6) / 1.2; u[2] = Pset["b"] / 2
    s0 = Pset["s0"]; u[3] = 0. if s0 == 0 else .15 + .85 * (math.log10(max(s0, 1e-4)) + 2) / 2
    u[4] = Pset["k"] / 3; u[5] = math.log(max(Pset["p"], 1e-9)) / math.log(15)
    u[6] = 1.0 if Pset["w"] >= 1 else Pset["w"] - .4; u[7] = Pset["q"]; u[8] = 1. if Pset["reads"] else 0.
    u[9] = 1.0 if not np.isfinite(X) else (0.0 if X == 0 else .5)
    return np.clip(u, 0, 1)
SV = []
for nm, Pset in SAVED:
    v = rows(to_u(Pset))
    SV.append((nm, to_u(Pset), np.array(v)))
    AR.append((to_u(Pset), np.array(v)))
    P(f"  saved set '{nm[:48]}': worst {max(v[:9]):.4f}  over: "
      + (",".join(ALL9[k] for k in range(9) if v[k] > 1) or "none"))

# ---- minimax local search (objective = worst excess, as the frozen page specifies)
rng = np.random.default_rng(20261230 + E.FEET.index(FOOT) * 7 + (0 if MODE == "plain" else 1000))
def worst(v):
    return float(np.max(v[:9]))
def search(starts, iters, nb, st0, tag):
    U = [np.array(s, float) for s in starts]
    W = [worst(rows(u)) for u in U]
    st = st0; fail = [0] * len(U)
    P(f"\n  {tag}: {len(U)} starts, {iters} iterations x {nb} candidates, step {st0}")
    for it in range(iters):
        cand = []
        for i, u in enumerate(U):
            R = rng.normal(size=(nb, 10)) * (rng.random((nb, 10)) < .5)
            cand.append(np.clip(u + st * R, 0, 1))
        cand = np.vstack(cand)
        Vc = batch(cand)
        for i in range(len(U)):
            v = Vc[i * nb:(i + 1) * nb]
            w = v[:, :9].max(1); j = int(np.argmin(w))
            if w[j] < W[i] - 1e-12:
                U[i], W[i], fail[i] = cand[i * nb + j], float(w[j]), 0
                AR.append((cand[i * nb + j].copy(), v[j].copy()))
            else:
                fail[i] += 1
                if fail[i] >= 5:
                    st = max(st * .55, .003); fail[i] = 0
        if it % 8 == 0:
            P("    iter %2d: best %.4f  step %.4f  [%.0f s]" % (it, min(W), st, time.time() - t0))
    order = np.argsort(W)
    return [U[i] for i in order], [W[i] for i in order]

Vfull = np.array([a[1] for a in AR])
pool_idx = np.argsort(Vfull[:, :9].max(1))[:12]
starts = [AR[i][0] for i in pool_idx]
if len(SV):
    starts = starts[:8] + [s[1] for s in SV[:4]]
U1, W1 = search(starts, max(10, int(40 * float(os.environ.get("REDUCE", "1")))), 20, .18, "stage 1")
Vfull = np.array([a[1] for a in AR])
pool2 = np.argsort(Vfull[:, :9].max(1))[:12]
U2, W2 = search([AR[i][0] for i in pool2], max(8, int(25 * float(os.environ.get("REDUCE", "1")))), 20, .05, "stage 2")

# ---- report
Va = np.array([a[1] for a in AR]); Ua = np.array([a[0] for a in AR])
W = Va[:, :9].max(1)
i = int(np.argmin(W))
P("\n" + "=" * 100)
P(f"RESULT [{MODE}] {FOOT}: {len(Va)} distinct evaluations carried forward")
P("  minimax worst excess W_min = %.4f  (coarse record: %.4f)" % (W[i], 1.5503 if FOOT == "canonical" else 1.5193))
P("  at the minimax point: " + " ".join(f"{k}={Va[i,j]:.3f}" for j, k in enumerate(ALL9)) + f" | p1b={Va[i,9]:.3f}")
P("  rule set: " + json.dumps(unpack(Ua[i]), default=str))
P(f"  meeting all nine: {int((Va[:, :9] <= 1).all(1).sum())}; meeting all except p7: "
  f"{int((Va[:, [0,1,2,3,4,5,7,8]] <= 1).all(1).sum())}")
# marginal pair frontiers
pairs = {}
for base_row in (6, 5):
    for k in range(9):
        if k == base_row:
            continue
        mm = np.maximum(Va[:, base_row], Va[:, k])
        j = int(np.argmin(mm))
        pairs[f"minmax_{ALL9[base_row]}_{ALL9[k]}"] = dict(value=float(mm[j]),
                                                          at=[float(Va[j, base_row]), float(Va[j, k])])
P("  marginal frontiers min max(row_a,row_b) for p7 and for p6:")
for key in [f"minmax_p7_{k}" for k in ALL9 if k != "p7"] + [f"minmax_p6_{k}" for k in ALL9 if k != "p6"]:
    P(f"    {key:18s} {pairs[key]['value']:.4f}  at ({pairs[key]['at'][0]:.3f}, {pairs[key]['at'][1]:.3f})")
# Pareto frontier on the reduced set (points with W <= 2; capped for the O(M^2) check)
sel = np.flatnonzero(W <= 2.0)
if len(sel) > 4000:
    sel = sel[np.argsort(W[sel])[:4000]]
Q = Va[sel, :9]
dom = np.zeros(len(Q), bool)
for a in range(len(Q)):
    dom[a] = np.any((Q <= Q[a]).all(1) & (Q < Q[a]).any(1))
nd = sel[~dom]
P(f"  Pareto frontier (non-dominated on the nine rows) among the {len(sel)} points with W<=2: {len(nd)} points")
for j in np.argsort(W[nd])[:10]:
    k = nd[j]
    P("    " + " ".join(f"{ALL9[t]}={Va[k,t]:.3f}" for t in range(9)))
res = dict(mode=MODE, foot=FOOT, n_eval=int(len(Va)), W_min=float(W[i]),
           minimax_point=unpack(Ua[i]), minimax_vector=[float(x) for x in Va[i]],
           n_feasible=int((Va[:, :9] <= 1).all(1).sum()),
           n_all_but_p7=int((Va[:, [0, 1, 2, 3, 4, 5, 7, 8]] <= 1).all(1).sum()),
           pairs=pairs, frontier_size=int(len(nd)),
           frontier=[[float(Va[k, t]) for t in range(10)] for k in nd[np.argsort(W[nd])[:60]]],
           n_random=int(len(U0)), seconds=float(time.time() - t0),
           saved_sets={nm: [float(x) for x in v] for nm, u, v in SV})
json.dump(res, open(os.path.join(HERE, f"w1_minimax_{MODE}_{FOOT}.json"), "w"), indent=1, default=float)
P("[%.0f s] done" % (time.time() - t0))
with open(os.path.join(HERE, "w1_minimax.out"), "a") as fh:
    fh.write("\n".join(OUT) + "\n")
