#!/usr/bin/env python3
"""WBM9, afterwards, no vote (written after the weak pairs were read): why do the 3 nearest partners and all strong pairs, both balanced, give different answers? All ways tried are printed.
  nice -n 10 python3 -B wbm9_after.py        -> wbm9_after.json"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from wbm9_lib import Lane, FOOTS, HERE, SAM, A0, PROP, M5, share
from wbm9_check import Read


def balance(p, a, b, q, C):
    C = np.stack([c for c in C if c[a].std() > 0 and c[b].std() > 0], 1).astype(float); C = (C - C[a].mean(0)) / C[a].std(0); G = C[b]; lam = np.zeros(C.shape[1])
    for _ in range(500):
        u = G @ lam; w = q * np.exp(u - u.max()); w /= w.sum(); g = w @ G
        if np.max(abs(g)) < 1e-6:
            break
        d = np.linalg.solve((G * w[:, None]).T @ G - np.outer(g, g) + 1e-7 * np.eye(len(g)), g); lam -= d * min(1, 2 / max(1e-9, np.abs(G @ d).max()))
    return w, float(np.max(abs(g)))


def main():
    L = Lane(); v = {s: L.real(s, "all") for s in SAM}; J = {}; M = json.load(open(os.path.join(HERE, "wbm9_strong.json")))
    for f in FOOTS:
        R = Read(L, f); sk = {h: [{s: L.sky("@corrected", s, h + "_" + f)[k] for s in "UR"} for k in range(128)] for h in "NB"}; bs = {h: [R.raw(x) - R.b0 for x in sk[h]] for h in "NB"}; b = R.raw(v) - R.b0; keep = {}; J[f] = o = {}

        def basic(p):
            return [p[k] for k in PROP] + [t(p[k]) for k in ("xb", "xf") for t in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)]

        def second(p):
            z = [(p[k] - np.median(p[k])) / p[k].std() for k in PROP]; z = [np.clip(x, -4, 4) for x in z]; return basic(p) + [z[i] * z[j] for i in range(7) for j in range(i, 7)]

        def shares_of(p, a):
            c = []
            for k in PROP + ("xb", "xf"):
                e = np.quantile(p[k][a], [.1, .25, .4, .55, .7, .85]); c += [p[k] > x for x in e]
            return basic(p) + c
        WAYS = {"%d nearest" % k: (k, basic) for k in (1, 3, 5, 10, 30, 100)}; WAYS.update({"all, means and tails": (0, basic), "all, also squares and products": (0, second), "all, also seven steps of every property": (0, None), "3 nearest, also squares and products": (3, second), "3 nearest, not balanced": (3, 0)})
        for nm, (k, C) in WAYS.items():
            S = {}; info = {}
            for s in "UR":
                p = L.P[s]; y = p["gN"] / A0[f]; a, bb = np.flatnonzero(y < 1), np.flatnonzero(y > 4); q = np.zeros(len(y))
                if k:
                    _, j, w, _ = M5.match(p, y < 1, y > 4, s, k=k, cal=np.inf); np.add.at(q, j.ravel(), w.ravel()); bb = np.flatnonzero(q > 0); q = q[bb]
                else:
                    q = np.ones(len(bb))
                w, off = (q / q.sum(), 0) if C == 0 else balance(p, a, bb, q, C(p) if C else shares_of(p, a)); S[s] = dict(ni=a, di=bb, dw=w)
                avg = lambda x: round(float(w @ x[bb]), 3); spread = lambda k: round(float(np.sqrt(w @ (p[k][bb] - w @ p[k][bb]) ** 2) / p[k][a].std()), 2)
                info[s] = dict(effective=round(float(1 / (w ** 2).sum())), off=round(off, 5), ln_pull=avg(np.log(y)), ln_sep=avg(np.log(p["sep"])), ln_mass=avg(np.log(p["M"])), spreads={k: spread(k) for k in PROP})
            r = {s: L.ratio(v[s], L.delta(s, b), S[s]) for s in "UR"}; K = {h: {s: np.array([L.ratio(x[s], L.delta(s, c), S[s]) for x, c in zip(sk[h], bs[h])]) for s in "UR"} for h in "NB"}; z = share(f, r, K["N"], K["B"], "match"); d, n0, w = (z["all"][q] for q in ("D", "n0", "w")); A = {h: (sum(w[s] * K[h][s] for s in "UR") - n0) / d for h in "NB"}; keep[nm] = (z["all"]["A"], A)
            for t in z.values():
                [t.pop(q) for q in ("w", "D", "n0")]
            o[nm] = dict(share={t: [z[t]["A"], z[t]["err"], z[t]["stat"]] for t in z}, z=[z["all"]["zN"], z["all"]["zB"]], info=info)
        for nm, (a, A) in keep.items():
            a0, B0 = keep["3 nearest"]; e = max((A[h] - B0[h]).std(ddof=1) for h in "NB"); o[nm]["against 3 nearest"] = [round(a - a0, 3), round(float(e), 3)]; x = o[nm]; print(f[:3], "%-40s" % nm, "share %.2f +- %.2f (stat %.2f) near %.2f far %.2f" % (*x["share"]["all"], x["share"]["near"][0], x["share"]["far"][0]), "z", x["z"], " against 3 nearest %+.2f +- %.2f" % tuple(x["against 3 nearest"]), "| effective", [x["info"][s]["effective"] for s in "UR"], "off", max(x["info"][s]["off"] for s in "UR"), "ln pull", [x["info"][s]["ln_pull"] for s in "UR"], "ln mass", [x["info"][s]["ln_mass"] for s in "UR"], "spreads", [list(x["info"][s]["spreads"].values()) for s in "UR"], flush=True)
    json.dump(J, open(os.path.join(HERE, "wbm9_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
