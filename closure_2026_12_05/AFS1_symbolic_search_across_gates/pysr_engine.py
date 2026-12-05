#!/usr/bin/env python3
"""AFS1 engine (c): PySR 1.5.9 with its installed Julia, offline. FROZEN_CRITERIA.md section 4(c). One search per process,
serial and seeded; state saved after every slice of 20 iterations, so SIGTERM loses at most one slice; rerun resumes.
Worker pattern copied from rebuild_2026_10_22/SY1_free_constant_law_search/sy1.py (warm start, checkpoint copy, resume).
    python3 pysr_engine.py run MODE TAG WRAPPER FOOT SEED [--iters N] [--slice K] [--runs DIR]
    python3 pysr_engine.py toy                    smoke test on a toy problem (synthetic leaves, planted law)
MODE real / scrambled / planted (TAG P1N0, P1N1, P2N0, P2N1; '-' otherwise). Output runs/pysr/<task>/front.csv.
A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, shutil, signal, sys, time
sys.dont_write_bytecode = True
os.environ.update(JULIA_NUM_THREADS="1", PYTHON_JULIACALL_THREADS="1", PYTHON_JULIAPKG_OFFLINE="yes", PYTHONUNBUFFERED="1",
                  PYTHON_JULIACALL_HANDLE_SIGNALS="yes")
import numpy as np
from afs1_common import *
RUNS = os.path.join(HERE, "runs", "pysr"); MAXFLOATS = 2; MAXSIZE = 25; ITERS = 600; SLICE = 20
CONSTS = ("one", "two", "half")
LOSS = r"""
function afs1_loss(tree, dataset::Dataset{T,L}, options)::L where {T,L}
    pred, ok = eval_tree_array(tree, dataset.X, options)
    !ok && return L(Inf)
    y = dataset.y; w = dataset.weights; s = zero(T); sw_ = zero(T)
    @inbounds for i in eachindex(pred)
        p = pred[i]; isfinite(p) || return L(Inf)
        d = y[i] - p; s += w[i] * d * d; sw_ += w[i]
    end
    c = count(n -> n.degree == 0 && n.constant, hasfield(typeof(tree), :tree) ? getfield(tree, :tree) : tree)
    return L(s / sw_ + (c > %d ? T(1000) * (c - %d) : zero(T)))
end
""" % (MAXFLOATS, MAXFLOATS)
UNARY = ["square", "sw(x) = 1 / (1 + exp10(-clamp(x, -300, 300)))", "sp(x) = max(x, zero(x)) + log10(1 + exp10(-abs(x)))"]
def sym_sw(x, **_):
    import sympy as s; return s.Pow(s.Add(1, s.Pow(10, s.Mul(-1, x, evaluate=False), evaluate=False), evaluate=False), -1, evaluate=False)
def sym_sp(x, **_):
    import sympy as s; return s.Mul(s.log(s.Add(1, s.Pow(10, x, evaluate=False), evaluate=False), evaluate=False), s.Pow(s.log(10), -1, evaluate=False), evaluate=False)
def mappings(): return {"sw": sym_sw, "sp": sym_sp}   # module-level functions, so PySR's checkpoint pickles
STOP = dict(x=0)

def weights(cls):
    w = np.zeros(len(cls)); u = np.unique(cls)
    for c in u: m = cls == c; w[m] = 1.0 / (m.sum() * len(u))
    return w

def tname(mode, tag, wr, foot, seed): return f"{mode}_{tag}_{wr}_{foot}_s{seed}"
def data_for(mode, tag, wr, foot):
    d = load(foot, (0,)); y = target(d, wr, foot, mode, None if tag == "-" else tag)
    X = np.column_stack([d[k] for k in LEAVES] + [np.full(len(y), v) for v in (1.0, 2.0, 0.5)]); return X, y, weights(d["cls"])

def search(X, y, w, seed, d, iters=ITERS, slc=SLICE):
    from pysr import PySRRegressor
    os.makedirs(d, exist_ok=True); P = os.path.join(d, "progress.json"); S = os.path.join(d, "state.pkl"); run = os.path.join(d, "hof")
    prog = json.load(open(P)) if os.path.exists(P) else dict(iters=0, secs=0.0)
    kw = dict(binary_operators=["+", "-", "*", "/"], unary_operators=UNARY, extra_sympy_mappings=mappings(), loss_function=LOSS,
              maxsize=MAXSIZE, parallelism="serial", deterministic=True, random_state=seed, warm_start=True, niterations=slc,
              output_directory=d, run_id="hof", verbosity=0, progress=False, precision=64, update=False)
    if prog["iters"] and os.path.exists(S):
        shutil.copy(S, os.path.join(run, "checkpoint.pkl")); m = PySRRegressor.from_file(run_directory=run, extra_sympy_mappings=mappings())
        m.set_params(niterations=slc, warm_start=True, extra_sympy_mappings=kw["extra_sympy_mappings"])
    else: m = PySRRegressor(**kw)
    names = list(LEAVES) + list(CONSTS)
    signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("x", 1))
    while prog["iters"] < iters:
        if STOP["x"]: return 75
        t0 = time.time(); m.fit(X, y, weights=w, variable_names=names); prog["iters"] += slc; prog["secs"] += time.time() - t0
        shutil.copy(os.path.join(run, "checkpoint.pkl"), S + ".tmp"); os.replace(S + ".tmp", S)
        shutil.copy(os.path.join(run, "hall_of_fame.csv"), os.path.join(d, "front.tmp")); os.replace(os.path.join(d, "front.tmp"), os.path.join(d, "front.csv"))
        json.dump(prog, open(P + ".tmp", "w")); os.replace(P + ".tmp", P)
    json.dump(dict(prog, target=iters), open(os.path.join(d, "DONE"), "w")); return 0

def read_front(d):
    import csv
    p = os.path.join(d, "front.csv")
    if not os.path.exists(p): return []
    return [dict(cx=int(r["Complexity"]), loss=float(r["Loss"]), eq=r["Equation"]) for r in csv.DictReader(open(p))]

def toy():
    r = np.random.default_rng(2); n = 300; L = {k: r.normal(0, 1, n) for k in LEAVES}
    y = sw(L["lm"]) * sp(L["lx"]); X = np.column_stack([L[k] for k in LEAVES] + [np.full(n, v) for v in (1.0, 2.0, 0.5)]); w = np.full(n, 1.0 / n)
    d = os.path.join(WORK, "smoke", "pysr_toy"); shutil.rmtree(d, ignore_errors=True)
    rc = search(X, y, w, 1, d, iters=40, slc=20); print("rc", rc, json.load(open(os.path.join(d, "progress.json"))))
    best = min(read_front(d), key=lambda z: z["loss"]); print("toy best", best)
    v = eval_expr(best["eq"], dict(L, one=np.ones(n), two=2 * np.ones(n), half=0.5 * np.ones(n)))
    print("python re-evaluation rms vs truth:", float(np.sqrt(np.mean((v - y) ** 2))))

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "toy": toy(); sys.exit(0)
    _, mode, tag, wr, foot, seed = a[:6]; seed = int(seed)
    it = int(a[a.index("--iters") + 1]) if "--iters" in a else ITERS; sl = int(a[a.index("--slice") + 1]) if "--slice" in a else SLICE
    X, y, w = data_for(mode, tag, wr, foot); sys.exit(search(X, y, w, seed, os.path.join(RUNS, tname(mode, tag, wr, foot, seed)), it, sl))
