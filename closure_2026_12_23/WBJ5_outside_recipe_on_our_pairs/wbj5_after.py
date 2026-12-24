#!/usr/bin/env python3
"""WBJ5, afterwards (no vote): close pairs (0.3 to 2 kAU, WBJ6) and wide pairs fitted together, with common kicks, mass scale and eccentricities, as the outside abstract describes.
  python3 -B wbj5_after.py DIR"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.optimize import minimize
from wbj5 import X, FIVE, FOOTS, Fork, HERE, join
U = np.array([1.0, 1.0, .05] + [.1] * 5); BD = [(.5, 2), (0, 2.5), (.85 / .05, 1.2 / .05)] + [(0, 9)] * 5


def fit(w, c, nw, nc, g=None):
    def val(p):
        q = p * U if g is None else np.r_[g, p * U[1:]]; return X.nll(nw, w.prob(q[0], q[1], q[2], q[3:], 0)) + X.nll(nc, c.prob(1.0, q[1], q[2], q[3:], 0)) + 1e5 * max(q[3:].sum() - .95, 0) ** 2
    S = [[1.0, 1.2, 1.02] + [.03] * 5, [1.3, 1.0, 1.0] + [.06] * 5]; k = 0 if g is None else 1
    r = min((minimize(val, (np.array(s) / U)[k:], method="L-BFGS-B", bounds=BD[k:], options=dict(maxiter=400, eps=1e-4, ftol=1e-11)) for s in S), key=lambda r: r.fun); return (r.x * U if g is None else np.r_[g, r.x * U[1:]]), float(r.fun)


def job(a):
    s, foot, d = a; w = X.Mix(os.path.join(d, "draws_%s.npz" % s), "pull", foot, FIVE); c = X.Mix(os.path.join(d, "draws_c%s.npz" % s), "false", kinds=FIVE, zones="s"); f = lambda m, D: m.data(D["vt"], D["gN"], D["sk"]); o = {}
    L = np.load(os.path.join(d, "long_c%s_N.npz" % s)); L = {k: L[k] for k in L.files}
    for case in ("N", "B" + foot):
        B = np.load(os.path.join(d, "long_%s_%s.npz" % (s, case))); B = {k: B[k] for k in B.files}; r = np.array([fit(w, c, f(w, {k: B[k][i] for k in B}), f(c, {k: L[k][i] for k in L}))[0] for i in range(24)]); o[case[0]] = [float(r[:, 0].mean()), float(r[:, 0].std(ddof=1)), float(r[:, 3:].sum(1).mean())]
    nw, nc = f(w, np.load(os.path.join(d, "real_%s.npz" % s))), f(c, np.load(os.path.join(d, "real_c%s.npz" % s))); p, L0 = fit(w, c, nw, nc); e = [.1 / np.sqrt(2 * max(fit(w, c, nw, nc, p[0] + t)[1] - L0, 1e-6)) for t in (-.1, .1)]
    o.update(G=float(p[0]), eG=float(np.mean(e)), al=float(p[1]), scale=float(p[2]), shares=np.round(p[3:], 3).tolist(), kicked=float(p[3:].sum()), dev_wide=X.deviance(nw, w.prob(p[0], p[1], p[2], p[3:], 0)), dev_close=X.deviance(nc, c.prob(1.0, p[1], p[2], p[3:], 0))); return s, foot, o


if __name__ == "__main__":
    J = {f: {} for f in FOOTS}
    for s, f, o in Fork(4).map(job, [(s, f, sys.argv[1]) for f in FOOTS for s in "UR"]):
        J[f][s] = o
    for f in FOOTS:
        for s in "UR":
            print(f, s, {k: (np.round(v, 3).tolist() if not isinstance(v, str) else v) for k, v in J[f][s].items()})
        J[f]["joint"] = j = join(J[f], f, {s: J[f][s]["B"][0] for s in "UR"}); print("  together", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in j.items()})
    json.dump(J, open(os.path.join(HERE, "wbj5_after.json"), "w"), indent=1)
