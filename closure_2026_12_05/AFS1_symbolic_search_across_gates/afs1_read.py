#!/usr/bin/env python3
"""AFS1 reader library: collects the engines' fronts and re-scores them on the SEARCH (and, in the real read only,
VALIDATION) rows. Never opens work/heldout. A hit is a description of data, not a theory; a null applies to this grammar,
these leaves and this run length only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import glob, json, os, re, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
NUM = re.compile(r"(?<![A-Za-z_0-9.])[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")

def n_floats(expr):
    """PySR fitted constants appear as numeric literals; the constant columns are one, two, half."""
    return len(NUM.findall(expr))

def enum_collect(foot, mode, top_good=2000):
    Z = np.load(os.path.join(WORK, "enum", f"L2_{foot}.npz"), allow_pickle=True); names = list(Z["names"])
    from enum_engine import expr_of
    best = {}; good = []; nexpr = 0; nch = 0
    for p in sorted(glob.glob(os.path.join(WORK, "enum", f"{foot}_{mode}", "chunk_*.json"))):
        J = json.load(open(p)); nexpr += J["n_expr"]; nch += 1
        for k, lst in J["best"].items():
            kind, nd = k.split("|"); b = best.setdefault((kind, int(nd)), [])
            b.extend((l, tuple(key), c) for l, key, c in lst)
        good.extend((g[0], g[1], tuple(g[2]), g[3], g[4]) for g in J["good"])
    out = {}
    for (kind, nd), lst in best.items():
        lst.sort(key=lambda z: z[0])
        for l, key, c in lst[:200]:
            e = expr_of(list(key), names); out[(kind, e)] = dict(engine="enum", kind=kind, expr=e, c=c if kind == "c" else 1.0, cx=nd, floats=1 if kind == "c" else 0, loss_ev=l, wrapper="W3")
    good.sort(key=lambda z: z[1])
    for kind, l, key, c, nd in good[:top_good]:
        e = expr_of(list(key), names); out.setdefault((kind, e), dict(engine="enum", kind=kind, expr=e, c=c if kind == "c" else 1.0, cx=nd, floats=1 if kind == "c" else 0, loss_ev=l, wrapper="W3"))
    return list(out.values()), dict(n_expr=nexpr, n_chunks=nch)

def pysr_collect(mode, tag, wrapper, foot):
    from pysr_engine import read_front, RUNS
    out = []; info = {}
    for d in sorted(glob.glob(os.path.join(RUNS, f"{mode}_{tag}_{wrapper}_{foot}_s*"))):
        pr = json.load(open(os.path.join(d, "progress.json"))) if os.path.exists(os.path.join(d, "progress.json")) else {}
        info[os.path.basename(d)] = dict(iters=pr.get("iters", 0), done=os.path.exists(os.path.join(d, "DONE")))
        for r in read_front(d):
            out.append(dict(engine="pysr", kind="pysr", expr=r["eq"], c=1.0, cx=r["cx"], floats=n_floats(r["eq"]), loss_pysr=r["loss"], wrapper=wrapper, seed=os.path.basename(d)))
    return out, info

def evaluate(cands, d, t, foot, filt=True):
    """Adds loss on (d, t); drops non-finite and (if filt) those failing the G3 S2 / G6 filters (section 8)."""
    L = {k: d[k] for k in LEAVES}; P = filter_points(foot); keep = []
    for c in cands:
        try: E = c["c"] * eval_expr(c["expr"], L)
        except Exception: continue
        if not np.all(np.isfinite(E)): continue
        if c.get("floats", 0) > 2: continue
        ef = lambda LL, c=c: c["c"] * eval_expr(c["expr"], {k: np.atleast_1d(v) for k, v in LL.items()})
        if filt and not solar_gc_filter(ef, foot, c["wrapper"], P): continue
        keep.append(dict(c, loss=class_loss(t - E, d["cls"])))
    return keep

def null_curve(entries):
    """N(k): best loss among entries of complexity <= k."""
    if not entries: return {}
    ks = sorted({e["cx"] for e in entries}); best = np.inf; N = {}
    by = {}
    for e in entries: by[e["cx"]] = min(by.get(e["cx"], np.inf), e["loss"])
    for k in range(1, max(ks) + 1):
        best = min(best, by.get(k, np.inf)); N[k] = best
    return N
def null_at(N, k):
    if not N: return np.inf
    kk = [x for x in N if x <= k]; return N[max(kk)] if kk else np.inf

def pareto(entries, key="loss"):
    fr = []; best = np.inf
    for e in sorted(entries, key=lambda z: (z["cx"], z[key])):
        if e[key] < best: fr.append(e); best = e[key]
    return fr
