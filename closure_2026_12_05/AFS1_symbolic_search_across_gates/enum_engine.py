#!/usr/bin/env python3
"""AFS1 engine (b): exhaustive enumeration (BF1's design, extended), FROZEN_CRITERIA.md section 4(b).
    python3 enum_engine.py l2 FOOT                       build and cache the level-2 set (deterministic, target-free)
    python3 enum_engine.py chunk FOOT MODE K             score L0-L2 (K = 0 also) and L3 rows i in [K*CH, (K+1)*CH)
    python3 enum_engine.py toy                           smoke test on a toy problem (synthetic leaves, planted law)
MODE: real, scrambled, P1N0, P1N1. Wrapper W3 only: E is the log boost on the law. Each expression gets the zero-float
loss and the one-float loss of c E (c by class-weighted least squares). Hard filters G3 S2 and G6 applied at the frozen
filter points (target-free). SIGTERM: the chunk is abandoned and redone on resume (at most one slice lost).
A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, signal, sys, time
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *

CAP = int(os.environ.get("AFS1_CAP", 15000)); CH = int(os.environ.get("AFS1_CH", 100)); TOPK = 200; NSP = 400
UN = dict(sq=sq, sw=sw, sp=sp); BI = ("+", "*", "-", "/")
FP_ORDER = ("Mars", "Saturn", "NGC 2419", "Pal 4", "Pal 14")
STOP = dict(x=0)
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("x", 1))

def ev_set(foot, d=None, seed=20261205):
    d = d if d is not None else load(foot, (0,)); i_sp = np.nonzero(d["cls"] == 0)[0]
    pick = np.sort(np.random.default_rng(seed).choice(i_sp, min(NSP, len(i_sp)), replace=False)) if len(i_sp) else i_sp
    idx = np.sort(np.r_[np.nonzero(d["cls"] != 0)[0], pick]); return d, idx

def filter_cols(foot):
    P = filter_points(foot); return P, {k: np.array([float(P[n]["L"][k][0]) for n in FP_ORDER]) for k in LEAVES}

def level2(L, nfp):
    """L: dict leaf -> vector (EV points then the filter points). Returns names, nodes, values (rows)."""
    n = len(next(iter(L.values()))); seen = set(); out = []
    def add(s, k, v, dst):
        if not np.all(np.isfinite(v[:n - nfp])) or np.max(np.abs(v[:n - nfp])) > 1e8: return
        v = np.where(np.isfinite(v), v, np.nan)
        sc = np.nanmax(np.abs(v[:n - nfp])) + 1e-300
        key = np.round(np.nan_to_num(v / sc, nan=7.77), 9).tobytes() + np.float64(np.round(np.log(sc), 6)).tobytes()
        if key in seen: return
        seen.add(key); dst.append((s, k, v))
    L0 = []
    for k in LEAVES: add(k, 1, L[k].astype(float), L0)
    for s, c in (("one", 1.0), ("two", 2.0), ("half", 0.5)): add(s, 1, np.full(n, c), L0)
    def close(prev, pool):
        new = []
        with np.errstate(all="ignore"):
            for s, k, v in prev:
                for u, fn in UN.items(): add(f"{u}({s})", k + 1, fn(v), new)
            for s1, k1, v1 in prev:
                for s2, k2, v2 in pool:
                    add(f"({s1} + {s2})", k1 + k2 + 1, v1 + v2, new); add(f"({s1} * {s2})", k1 + k2 + 1, v1 * v2, new)
                    add(f"({s1} - {s2})", k1 + k2 + 1, v1 - v2, new); add(f"({s2} - {s1})", k1 + k2 + 1, v2 - v1, new)
                    add(f"({s1} / {s2})", k1 + k2 + 1, v1 / v2, new); add(f"({s2} / {s1})", k1 + k2 + 1, v2 / v1, new)
        return new
    L1 = close(L0, L0); L2 = close(L1, L0 + L1); allx = L0 + L1 + L2
    tot = len(allx); allx.sort(key=lambda t: (t[1], t[0])); kept = allx[:CAP]
    cut_sizes = sorted({t[1] for t in allx[CAP:]}); maxfull = min(cut_sizes) - 1 if cut_sizes else max(t[1] for t in allx)
    return [t[0] for t in kept], np.array([t[1] for t in kept]), np.array([t[2] for t in kept]), dict(total_before_cap=tot, kept=len(kept), every_size_kept_up_to=int(maxfull), sizes_cut=cut_sizes[:5])

def build_l2(foot):
    d, idx = ev_set(foot); P, fc = filter_cols(foot)
    L = {k: np.r_[d[k][idx], fc[k]] for k in LEAVES}; names, nodes, V, info = level2(L, len(FP_ORDER))
    os.makedirs(os.path.join(WORK, "enum"), exist_ok=True)
    np.savez(os.path.join(WORK, "enum", f"L2_{foot}.npz"), names=np.array(names), nodes=nodes, V=V, idx=idx)
    info.update(n_ev=int(len(idx)), foot=foot); json.dump(info, open(os.path.join(WORK, "enum", f"L2_{foot}.json"), "w")); print(info)

def weights(cls):
    w = np.zeros(len(cls)); u = np.unique(cls)
    for c in u: m = cls == c; w[m] = 1.0 / (m.sum() * len(u))
    return w

def filt_ok(Efp, foot, P):
    """Efp: (m, 5) values at Mars, Saturn and the three globulars. W3 with the screen."""
    ok = np.all(np.isfinite(Efp), axis=1)
    for j, nm in enumerate(("Mars", "Saturn")):
        p = P[nm]; an = np.abs(p["gN"] * (10.0 ** np.clip(Efp[:, j], -300, 300) - 1)) + G * p["Msys"] / LSTAR ** 2
        ok &= an <= S2_BOUND[nm]
    ok &= np.all(np.abs(Efp[:, 2:]) <= 0.01, axis=1); return ok

class Scorer:
    def __init__(s, foot, t, w, nfp, P, filt=True):
        s.t, s.w, s.nfp, s.P, s.foot, s.filt = t, w, nfp, P, foot, filt; s.tw = w * t; s.tt = float(np.sum(w * t * t)); s.base = s.tt
        s.best = {}; s.thr = {}; s.good = []
    def score(s, H, nodes, keyfn):
        n = len(s.t); E = H[:, :n]; F = H[:, n:]
        with np.errstate(all="ignore"): fin = np.all(np.isfinite(E) & (np.abs(E) < 1e6), axis=1)
        E = np.where(fin[:, None], E, 0.0)
        with np.errstate(all="ignore"): a = E @ s.tw; b = (E * E) @ s.w
        bp = np.where(b > 0, b, 1.0)
        l0 = s.tt - 2 * a + b; c = np.where(b > 0, a / bp, 0.0); l1 = s.tt - np.where(b > 0, a * a / bp, 0.0)
        for kind, l, cc in (("z", l0, None), ("c", l1, c)):
            cand = fin & (l < max(s.thr.get((kind, int(k)), np.inf) for k in np.unique(nodes))) if len(s.thr) else fin
            m = np.nonzero(cand)[0]
            if not len(m): continue
            Fm = F[m] if cc is None else F[m] * cc[m][:, None]
            okf = filt_ok(Fm, s.foot, s.P) if s.filt else np.ones(len(m), bool)
            m = m[okf]
            if not len(m): continue
            keys = keyfn(m)
            for q, i in enumerate(m):
                k = int(nodes[i]); kk = (kind, k); lv = float(l[i])
                if lv <= 0.8 * s.base and len(s.good) < 20000: s.good.append((kind, lv, keys[q], float(cc[i]) if cc is not None else 1.0, k))
                if lv >= s.thr.get(kk, np.inf): continue
                lst = s.best.setdefault(kk, []); lst.append((lv, keys[q], float(cc[i]) if cc is not None else 1.0))
                if len(lst) >= 2 * TOPK:
                    lst.sort(key=lambda z: z[0]); del lst[TOPK:]; s.thr[kk] = lst[-1][0]
    def finish(s):
        for kk, lst in s.best.items(): lst.sort(key=lambda z: z[0]); del lst[TOPK:]

def chunk(foot, mode, K, outdir=None, Ldat=None):
    Z = Ldat or np.load(os.path.join(WORK, "enum", f"L2_{foot}.npz"), allow_pickle=True)
    names, nodes, V, idx = list(Z["names"]), Z["nodes"], Z["V"], Z["idx"]; nfp = len(FP_ORDER)
    d = load(foot, (0,)); t = target(d, "W3", foot, "real" if mode == "real" else ("scrambled" if mode == "scrambled" else "planted"), None if mode in ("real", "scrambled") else mode)[idx]
    w = weights(d["cls"][idx]); P = filter_points(foot); S = Scorer(foot, t, w, nfp, P, filt=not mode.startswith("P"))   # DEPARTURES D1: no filter on planted runs
    outdir = outdir or os.path.join(WORK, "enum", f"{foot}_{mode}"); os.makedirs(outdir, exist_ok=True)
    fn = os.path.join(outdir, f"chunk_{K:04d}.json")
    if os.path.exists(fn): return 0
    t0 = time.time(); nexpr = 0
    if K == 0: S.score(V, nodes, lambda m: [("L", int(i)) for i in m]); nexpr += len(names)
    n = len(names); STEP = 1500
    for i in range(K * CH, min((K + 1) * CH, n)):
        if STOP["x"]: return 75
        vi = V[i]
        with np.errstate(all="ignore"):
            for op in BI:
                j0 = i if op in "+*" else 0
                for j in range(j0, n, STEP):
                    blk = V[j:j + STEP]
                    H = vi + blk if op == "+" else vi * blk if op == "*" else vi - blk if op == "-" else vi / blk
                    S.score(H, nodes[i] + nodes[j:j + STEP] + 1, lambda m, op=op, j=j: [(op, i, int(j + q)) for q in m]); nexpr += len(blk)
                    if op in "-/":
                        H2 = blk - vi if op == "-" else blk / vi
                        S.score(H2, nodes[i] + nodes[j:j + STEP] + 1, lambda m, op=op, j=j: [(op + "r", i, int(j + q)) for q in m]); nexpr += len(blk)
    S.finish(); out = dict(foot=foot, mode=mode, K=K, n_expr=nexpr, secs=time.time() - t0, base=S.base,
               best={f"{k[0]}|{k[1]}": v for k, v in S.best.items()}, good=S.good)
    json.dump(out, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn); return 0

def expr_of(key, names):
    if key[0] == "L": return names[key[1]]
    op, i, j = key; a, b = names[i], names[j]
    if op.endswith("r"): a, b = b, a; op = op[0]
    return f"({a} {op} {b})"

def toy():
    """Smoke test: synthetic leaves, planted E = sw(lm) * sp(lx); must be recovered; SIGTERM path not exercised here."""
    global CAP, CH
    CAP, CH = 15000, 50; r = np.random.default_rng(1); n = 300
    L = {k: r.normal(0, 1, n + 5) for k in LEAVES}
    L["lm"][n:] = -20.0; L["lx"][n:] = 0.0
    names, nodes, V, info = level2(L, 5); t = (sw(L["lm"]) * sp(L["lx"]))[:n]
    cls = np.repeat(np.arange(3), n // 3); w = weights(cls)
    P = filter_points("canonical")
    S = Scorer("canonical", t, w, 5, P); S.score(V, nodes, lambda m: [("L", int(i)) for i in m]); S.finish()
    best = min((v for k, v in S.best.items() if k[0] == "z"), key=lambda z: z[0][0])[0]
    print("toy L2 info", info, "best zero-float", best[0], expr_of(best[1], names))
    assert best[0] < 1e-20 and "sw(lm)" in expr_of(best[1], names) and "sp(lx)" in expr_of(best[1], names); print("TOY OK")

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "l2": build_l2(a[1])
    elif a[0] == "chunk": sys.exit(chunk(a[1], a[2], int(a[3])))
    elif a[0] == "toy": toy()
