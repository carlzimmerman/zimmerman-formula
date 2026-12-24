#!/usr/bin/env python3
"""WBJ2, afterwards (no vote): the two halves of the far sample through WBJ3's fit of the whole spread of speeds.
  python3 -B wbj2_after.py DIR        DIR = WBJ3's draws and real values"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ3_hidden_share_from_speeds"))
import wbj_mix as X  # noqa: E402
d = sys.argv[1]; J = {}
for foot in ("canonical", "alt"):
    full = np.load(os.path.join(d, "draws_R.npz")); D = np.load(os.path.join(d, "real_R.npz")); D = {k: D[k] for k in D.files}; k = int(full["n_draws"]); Z = np.load(os.path.join(d, "../wbj1/cats.npz"))["R_raw|d_pc"]
    for name, m in (("near", Z < 375), ("far", Z >= 375)):
        t = os.path.join(d, "_half.npz"); mm = np.tile(m, k); np.savez(t, **{q: (full[q][mm] if full[q].ndim else full[q]) for q in full.files}); mx = X.Mix(t, "law", foot); n = mx.data(D["vt"][m], D["gN"][m], D["sk"][m]); b = X.fit(mx, n); b0 = X.fit(mx, n, x=0.0); b = min(b, X.fit(mx, n, start=dict(b0["start"], x=0.0)), key=lambda q: q["nll"])
        P = mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"]); z = np.digitize(D["gN"], X.ZG) - 1; med = []
        for i in np.flatnonzero(mx.keep):
            v = D["vt"][m & (z == i)]; j = int(np.argmin(abs(mx.grid))); y = b0["al"]; q = min(int(np.searchsorted(X.ALPH, y)) - 1, len(X.ALPH) - 2); u = (y - X.ALPH[q]) / (X.ALPH[q + 1] - X.ALPH[q]); T = (1 - u) * mx.C[j, q] + u * mx.C[j, q + 1]; C = (1 - b0["shares"][0]) * T[0] + b0["shares"][0] * T[1]; C = np.stack([np.interp(X.LF - np.log(b0["scale"]), X.LF, c) for c in C]); med.append([int(i), len(v), round(float(np.median(v)), 3), round(float(np.exp(np.interp(.5, C[i], X.LF))), 3), round(float(np.mean(v < .35)), 3), round(float(np.interp(np.log(.35), X.LF, C[i])), 3), round(float(np.mean(v > 1.1)), 3), round(float(1 - np.interp(np.log(1.1), X.LF, C[i])), 3)])
        o = dict(pairs=int(n.sum()), A=b["x"], eA=X.error(mx, n, b, .3), f=b["shares"][0], al=b["al"], scale=b["scale"], lost_newton=b0["nll"] - b["nll"], lost_boost=X.fit(mx, n, x=1.0)["nll"] - b["nll"], good=X.goodness(mx, n, b, 5), bins=med); J["%s|%s" % (foot, name)] = o
        print(foot, name, {q: (round(v, 3) if isinstance(v, float) else v) for q, v in o.items() if q != "bins"}); print("   bin, pairs, median seen / best Newton fit, share below 0.35 seen / fit, share above 1.1 seen / fit"); [print("   ", r) for r in med]
os.remove(os.path.join(d, "_half.npz")); json.dump(J, open(os.path.join(HERE, "wbj2_after.json"), "w"), indent=1)
