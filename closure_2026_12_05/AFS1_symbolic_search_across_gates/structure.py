#!/usr/bin/env python3
"""AFS1 engine (a): AI Feynman's structure tests on a smooth interpolant, FROZEN_CRITERIA.md section 4(a).
    python3 structure.py MODE FOOT        MODE real / scrambled / P1N0 ; output runs/structure/MODE_FOOT.json
    python3 structure.py toy              smoke test on synthetic leaves
Interpolant: MLPRegressor (64, 64), tanh, alpha 1e-4, max_iter 3000, seed 0, on SEARCH rows of the W3 target with every
class resampled to 400 rows (seed 20261205); R^2 on VALIDATION. Tests: relevance (refit without each leaf), additive
separability for four frozen splits (S <= 0.10), translational symmetry per leaf pair (T <= 0.10), compositionality
(gradient covariance, first eigenvalue share >= 0.95). A hit is a description of data, not a theory.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
from sklearn.neural_network import MLPRegressor
SPLITS = {"local|system": (["ly", "lphi", "lrho"], ["lx", "lm", "le"]), "ly|rest": (["ly"], None), "lm|rest": (["lm"], None), "lx|rest": (["lx"], None)}

def fit(X, y, seed=0):
    m = MLPRegressor((64, 64), activation="tanh", alpha=1e-4, max_iter=3000, random_state=seed); mu, sd = X.mean(0), X.std(0) + 1e-12
    m.fit((X - mu) / sd, y); return lambda Z: m.predict((Z - mu) / sd)

def resample(cls, seed=20261205, n=400):
    r = np.random.default_rng(seed); return np.concatenate([r.choice(np.nonzero(cls == c)[0], n, replace=True) for c in np.unique(cls)])

def r2(f, X, y): return float(1 - np.mean((y - f(X)) ** 2) / np.var(y))

def tests(Xs, ys, cs, Xv, yv, names):
    i = resample(cs); f = fit(Xs[i], ys[i]); out = dict(R2_val=r2(f, Xv, yv), R2_search=r2(f, Xs, ys), relevance={})
    for k, nm in enumerate(names):
        keep = [j for j in range(len(names)) if j != k]; g = fit(Xs[i][:, keep], ys[i])
        out["relevance"][nm] = out["R2_val"] - r2(g, Xv[:, keep], yv)
    r = np.random.default_rng(7); P = Xs[r.integers(0, len(Xs), 2000)]; Q = Xs[r.integers(0, len(Xs), 2000)]
    fp = f(P); scale = 2 * np.sqrt(np.mean((fp - fp.mean()) ** 2)) + 1e-12; out["separability"] = {}
    for sn, (A, B) in SPLITS.items():
        ia = [names.index(a) for a in A]; ib = [j for j in range(len(names)) if j not in ia] if B is None else [names.index(b) for b in B]
        X1 = P.copy(); X2 = Q.copy(); Xab = P.copy(); Xab[:, ib] = Q[:, ib]; Xba = Q.copy(); Xba[:, ib] = P[:, ib]
        S = float(np.sqrt(np.mean((f(X1) + f(X2) - f(Xab) - f(Xba)) ** 2)) / scale); out["separability"][sn] = dict(S=S, SEPARABLE=S <= 0.10)
    d = 0.1; out["symmetry"] = {}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            ea = np.zeros(len(names)); ea[a] = d; eb = np.zeros(len(names)); eb[b] = d
            den = np.sqrt(np.mean((f(P + ea) - fp) ** 2)) + 1e-12
            Tm = float(np.sqrt(np.mean((f(P + ea + eb) - fp) ** 2)) / den); Tp = float(np.sqrt(np.mean((f(P + ea - eb) - fp) ** 2)) / den)
            out["symmetry"][f"{names[a]},{names[b]}"] = dict(T_minus=Tm, depends_on_difference=Tm <= 0.10, T_plus=Tp, depends_on_sum=Tp <= 0.10)
    h = 1e-3; Gr = np.column_stack([(f(P + np.eye(len(names))[k] * h) - f(P - np.eye(len(names))[k] * h)) / (2 * h) for k in range(len(names))])
    C = Gr.T @ Gr / len(Gr); ev, evec = np.linalg.eigh(C); ev, evec = ev[::-1], evec[:, ::-1]
    out["compositionality"] = dict(eig_share=(ev / ev.sum()).tolist(), first_direction=dict(zip(names, evec[:, 0].round(3).tolist())), ONE_DIMENSIONAL=bool(ev[0] / ev.sum() >= 0.95))
    return out

def main(mode, foot):
    d = load(foot, (0, 1)); md = "planted" if mode.startswith("P") else mode; t = target(d, "W3", foot, md, mode if md == "planted" else None)
    X = np.column_stack([d[k] for k in LEAVES]); s = d["split"] == 0; v = d["split"] == 1
    out = dict(header=HEADER, mode=mode, foot=foot, **tests(X[s], t[s], d["cls"][s], X[v], t[v], list(LEAVES)))
    os.makedirs(os.path.join(HERE, "runs", "structure"), exist_ok=True); json.dump(out, open(os.path.join(HERE, "runs", "structure", f"{mode}_{foot}.json"), "w"), indent=1)

def toy():
    r = np.random.default_rng(4); n = 2000; X = r.normal(0, 1, (n, 6)); y = sw(X[:, 2]) * sp(X[:, 1]); cs = r.integers(0, 4, n)
    o = tests(X[:1500], y[:1500], cs[:1500], X[1500:], y[1500:], list(LEAVES))
    print("toy R2_val", round(o["R2_val"], 4), "relevance", {k: round(v, 3) for k, v in o["relevance"].items()})
    print("toy separability", {k: round(v["S"], 3) for k, v in o["separability"].items()}, "eig", np.round(o["compositionality"]["eig_share"][:3], 3))

if __name__ == "__main__":
    if sys.argv[1] == "toy": toy()
    else: main(sys.argv[1], sys.argv[2])
