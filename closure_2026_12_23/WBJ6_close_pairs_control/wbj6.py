#!/usr/bin/env python3
"""WBJ6: WBJ5's recipe on close pairs, with a false boost beyond a separation (FROZEN_CRITERIA.md, 204e55631e). Engine: WBJ3's wbj_mix.py.
  python3 -B wbj6.py known DIR | real DIR        -> wbj6_known.json | wbj6.json       Information only; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ3_hidden_share_from_speeds"))
import wbj_mix as X  # noqa: E402
from wbj3 import Fork  # noqa: E402
FIVE = ("0.1", "0.2", "0.4", "0.8", "1.6")
ROWS = {"main": {}, "eccentricities thermal": dict(al=1.0), "no unrelated pairs": dict(chance=False), "pairs above 1.41 left out": dict(vmax=2 ** .5), "step at 0.55 kAU": dict(step=.55), "step at 1.4 kAU": dict(step=1.4), "published population, no boost": dict(kinds=("published",), x=1.0)}


def mix(s, d, kinds=FIVE, step=1.0):
    return X.Mix(os.path.join(d, "draws_%s.npz" % s), "false", kinds=kinds, step=step, zones="s")


def known_job(a):
    s, d = a; mx = mix(s, d); L = np.load(os.path.join(d, "long_%s_N.npz" % s)); R = []
    for v, g, k in zip(L["vt"], L["gN"], L["sk"]):
        n = mx.data(v, g, k); b = X.fit(mx, n); R.append([b["x"], X.error(mx, n, b, .05), sum(b["shares"]), b["al"], b["scale"]])
    R = np.array(R); m = R.mean(0); return s, dict(F=float(m[0]), sd=float(R[:, 0].std(ddof=1)), quoted=float(np.median(R[:, 1])), pull=float(R[:, 0].std(ddof=1) / np.median(R[:, 1])), kicked=float(m[2]), al=float(m[3]), scale=float(m[4]))


def real_job(a):
    s, name, d = a; kw = dict(ROWS[name]); mx = mix(s, d, kw.pop("kinds", FIVE), kw.pop("step", 1.0)); D = np.load(os.path.join(d, "real_%s.npz" % s)); n = mx.data(D["vt"], D["gN"], D["sk"], kw.get("vmax", 6.0)); b = X.fit(mx, n, **kw)
    o = dict(F=b["x"], eF=None if "x" in kw else X.error(mx, n, b, .05, **kw), shares=[round(q, 4) for q in b["shares"]], kicked=sum(b["shares"]), al=b["al"], scale=b["scale"], c=b["c"], n=n.sum(1).astype(int).tolist())
    if name in ("main", "published population, no boost"):
        o["good"] = X.goodness(mx, n, b, 3, **{k: v for k, v in kw.items()}); P = mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"]) * n.sum(1, keepdims=True); o["by_speed"] = [[round(float(X.VB[j]), 2), int(n[:, j].sum()), round(float(P[:, j].sum()), 1)] for j in range(n.shape[1])]
    return s, name, o


def say(F, e):
    z = abs(F - 1) / e; return "CONTROL CLEAN" if z < 2 else "CONTROL STRAINED" if z < 3 else "CONTROL FAILS"


def main(a):
    d = a[1]
    if a[0] == "known":
        J = dict(Fork(2).map(known_job, [(s, d) for s in ("cU", "cR")])); J["K1"] = all(abs(J[s]["F"] - 1) <= .03 and .7 <= J[s]["pull"] <= 1.4 for s in ("cU", "cR"))
        for k, v in J.items():
            print(k, v if k == "K1" else {q: round(x, 3) for q, x in v.items()})
        json.dump(J, open(os.path.join(HERE, "wbj6_known.json"), "w"), indent=1); return
    K = json.load(open(os.path.join(HERE, "wbj6_known.json"))); J = {"cU": {}, "cR": {}}
    for s, n, o in Fork(5).map(real_job, [(s, n, d) for n in ROWS for s in J]):
        J[s][n] = o
    for s in ("cU", "cR"):
        print("\n" + s)
        for n, r in J[s].items():
            if r["eF"]:
                r["word"] = say(r["F"], r["eF"])
            print("  %-32s F %.3f +- %s  %s  kicked %.3f %s al %.2f scale %.3f c %.4f %s" % (n, r["F"], r["eF"] and round(r["eF"], 3), r.get("word", ""), r["kicked"], r["shares"], r["al"], r["scale"], r["c"], r.get("good", "")))
        print("  pairs by separation", J[s]["main"]["n"], "\n  by speed, main", J[s]["main"]["by_speed"]); w = [r["word"] for r in J[s].values() if "word" in r]
        J[s]["final"] = "NO WORD (K1)" if not K["K1"] else "NO FIT" if J[s]["main"]["good"]["p"] < .01 else w[0] + ("" if len(set(w)) == 1 else ", FRAGILE"); print("  WORD:", J[s]["final"])
    json.dump(J, open(os.path.join(HERE, "wbj6.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
