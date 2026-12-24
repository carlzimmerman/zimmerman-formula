#!/usr/bin/env python3
"""WBM7, why check K5 failed: strong-pull pairs only (0.5 to 2 thousand au), before any weak-pull speed was read.
  python3 -B diag_wbm7.py OUT NPROC      -> wbm7_diag.json     Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm7 as Y
X, W, GL = Y.X, Y.W, Y.GL; PC = (10, 25, 50, 75, 90)


def job(x):
    s, k, err, f = x; at, v = Y.corners("main", k)
    if s == "cN":
        return Y.made("cN", 700 + k, X.alpha_of(GL["cN"]["c"]["sep_kAU"], v, at), err=err, f=f)["vt"]
    return X.made(s, 700 + k, X.alpha_of(GL[s]["c"]["sep_kAU"], v, at), size="new", f=f)["vt"]


def main(out, nproc):
    Z = Y.setup(out, ("cN",)); GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); jobs = [("cN", k, e, f) for e, f in ((1.08, .179), (1.5, .179), (1.08, 0.), (1.08, .373)) for k in range(18)]; r = dict(zip(jobs, Y.run(job, jobs, nproc))); J = {}
    S = {(e, f): np.array([r["cN", k, e, f] for k in range(18)]) for e, f in ((1.08, .179), (1.5, .179), (1.08, 0.), (1.08, .373))}; c = {k: Z["cN_main|" + k] for k in W.COLS}; vt = W.arr(c)[1]; g = {k: Z["cN_geo|" + k] for k in ("sv", "sn", "dz", "b1", "G1", "G2", "d", "sep")}; g["theta"] = g["sep"] * 1000 / g["d"]
    g["mass"] = c["M1_msun"] + c["M2_msun"]; g["Gmax"] = np.maximum(g["G1"], g["G2"]); g["dG"] = g["Gmax"] - np.minimum(g["G1"], g["G2"]); g["lat"] = np.abs(g["b1"]); q = Z["cN_main|q"]

    def ratios(m, key=(1.08, .179), p=PC):
        return [round(float(np.percentile(vt[m], x) / np.percentile(S[key][:, m], x)), 3) for x in p]
    al = np.ones(len(vt), bool)
    for key in S:
        J["percentiles %s, errors x %.2f, hidden %.3f" % (PC, *key)] = ratios(al, key); lo, hi = g["sv"] < .06, g["sv"] > .12; J["  same, expected error below 0.06 / above 0.12, x %.2f, %.3f" % key] = [ratios(lo, key), ratios(hi, key)]
    for nm in ("sv", "mass", "d", "theta", "Gmax", "dG", "lat", "sn", "dz", "sep"):
        e = np.percentile(g[nm], np.linspace(0, 100, 6)); J["middle speed by " + nm] = [[round(float(e[i]), 3), ratios((g[nm] >= e[i]) & (g[nm] <= e[i + 1]), p=(50,))[0]] for i in range(5)]
    for i, (a, b) in enumerate(((0, .85), (.85, 1.1), (1.1, 5))):                      # two at a time
        for u, v in ((0, .05), (.05, .1), (.1, .15), (.15, .2)):
            m = (g["mass"] >= a) & (g["mass"] < b) & (g["sv"] >= u) & (g["sv"] < v); J["mass %.2f-%.2f, error %.2f-%.2f" % (a, b, u, v)] = [int(m.sum())] + ratios(m, p=(25, 50, 75))
    for k, v in J.items():
        print(k, v)
    json.dump(J, open(Y.j("wbm7_diag.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
