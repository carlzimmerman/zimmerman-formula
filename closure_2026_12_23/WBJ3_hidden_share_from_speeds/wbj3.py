#!/usr/bin/env python3
"""WBJ3: the share of wide pairs with a hidden third star, and the boost, from the whole spread of their speeds (FROZEN_CRITERIA.md, 204e55631e).
  python3 -B wbj3.py known DIR    checks K1 and K2 on long-way skies (no real pair is read)   -> wbj3_known.json
  python3 -B wbj3.py real DIR     the real pairs                                             -> wbj3.json
DIR holds the draws, long skies and real values made by wbj_mix.py. Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
import wbj_mix as X
sys.path.insert(0, os.path.join(X.HERE, "..", "WBJ1_two_samples_ordinary_causes"))
from wbj1_grade import SYS, word  # noqa: E402
FOOTS = ("canonical", "alt"); FL = X.W.FLOOR; NP = 6
ROWS = {"main": {}, "eccentricities thermal": dict(al=1.0), "kicks x 0.7": dict(kfac=.7), "kicks x 1.4": dict(kfac=1.4), "share apart in the two fastest-accelerated bins": dict(apart=True),
        "no unrelated pairs": dict(chance=False), "pairs above 1.41 left out": dict(vmax=2 ** .5), "no parallax correction": dict(raw=True)}


def split(r):
    r = dict(r); return r.pop("kfac", 1.0), r.pop("raw", False), r


def known_job(a):
    s, foot, d = a; mx = X.Mix(os.path.join(d, "draws_%s.npz" % s), "law", foot); out = {}
    for case, A in (("N", 0.0), ("B" + foot, 1.0)):
        L = np.load(os.path.join(d, "long_%s_%s.npz" % (s, case))); R = []
        for v, g, k in zip(L["vt"], L["gN"], L["sk"]):
            n = mx.data(v, g, k); b = X.fit(mx, n); R.append([b["x"], X.error(mx, n, b, .3), b["shares"][0], b["al"], b["scale"], b["c"], X.deviance(n, mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"]))])
        R = np.array(R); out[case] = dict(truth=A, A=float(R[:, 0].mean()), sd=float(R[:, 0].std(ddof=1)), quoted=float(np.median(R[:, 1])), pull=float(R[:, 0].std(ddof=1) / np.median(R[:, 1])),
                                         f=float(R[:, 2].mean()), f_sd=float(R[:, 2].std(ddof=1)), al=float(R[:, 3].mean()), scale=float(R[:, 4].mean()), c=float(R[:, 5].mean()), deviance=float(R[:, 6].mean()))
    k2 = {}
    for case, x, f in (("N0", 0, 0), ("N", 0, X.W.F0), ("B" + foot, 1, X.W.F0)):
        p = os.path.join(d, "long_%s_%s.npz" % (s, case)); L = np.load(p); z = np.digitize(L["gN"], X.ZG) - 1; i = int(np.argmin(abs(mx.grid - x))); C = (1 - f) * mx.C[i, 2, 0] + f * mx.C[i, 2, 1]; r = []
        for q in np.flatnonzero(mx.keep):
            med = np.median(L["vt"][(z == q) & (L["vt"] < 6)]); r.append(float(np.exp(np.interp(.5, C[q], X.LF)) / med - 1))
        k2[case] = r
    return "%s|%s" % (s, foot), out, k2


def real_job(a):
    s, foot, name, d = a; kfac, raw, kw = split(ROWS[name]); t = s + ("_raw" if raw else ""); mx = X.Mix(os.path.join(d, "draws_%s.npz" % t), "law", foot, kfac=kfac); D = np.load(os.path.join(d, "real_%s.npz" % t))
    n = mx.data(D["vt"], D["gN"], D["sk"], kw.get("vmax", 6.0)); b = X.fit(mx, n, **kw); o = dict(A=b["x"], eA=X.error(mx, n, b, .3, **kw), f=b["shares"][0], al=b["al"], scale=b["scale"], c=b["c"], near=b["near"], n=int(n.sum()))
    if name == "main":
        P = mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"]); o["ef"] = X.share_error(mx, n, b); o["good"] = X.goodness(mx, n, b, 2)
        o["dnll_newton"] = X.fit(mx, n, x=0.0)["nll"] - b["nll"]; o["dnll_boost"] = X.fit(mx, n, x=1.0)["nll"] - b["nll"]; m = P * n.sum(1, keepdims=True); o["worst"] = sorted([[round(float((n[i, j] - m[i, j]) / np.sqrt(m[i, j] + 1e-9)), 1), i, round(float(X.VB[j]), 2), int(n[i, j]), round(float(m[i, j]), 1)] for i in range(n.shape[0]) for j in range(n.shape[1]) if m[i, j] > 1], key=lambda q: -abs(q[0]))[:6]
        o["by_speed"] = [[round(float(X.VB[j]), 2), int(n[:, j].sum()), round(float(m[:, j].sum()), 1)] for j in range(n.shape[1])]; o["f_at_newton"] = X.fit(mx, n, x=0.0)["shares"][0]; o["f_at_boost"] = X.fit(mx, n, x=1.0)["shares"][0]
    return s, foot, name, o


def join(R, foot):
    e = {s: SYS[s][foot] / (FL[foot] - 1) for s in "UR"}; w = {s: 1 / (R[s]["eA"] ** 2 + e[s] ** 2) for s in "UR"}; T = sum(w.values()); A = sum(w[s] * R[s]["A"] for s in "UR") / T
    er = float(np.sqrt(sum((w[s] / T * R[s]["eA"]) ** 2 for s in "UR") + sum(w[s] / T * e[s] for s in "UR") ** 2)); dz = (R["U"]["A"] - R["R"]["A"]) / np.sqrt(R["U"]["eA"] ** 2 + R["R"]["eA"] ** 2 + (e["U"] - e["R"]) ** 2)
    return dict(A=A, err=er, zN=A / er, zB=(A - 1) / er, diff=float(dz), word=word(A / er, (A - 1) / er, abs(dz) >= 3))


class Fork:
    """a pool whose workers may start pools of their own."""
    def __init__(s, n): s.n = n
    def map(s, f, jobs):
        from concurrent.futures import ThreadPoolExecutor
        def one(j):
            c = mp.get_context("fork"); a, b = c.Pipe(False); p = c.Process(target=lambda: b.send(f(j))); p.start(); r = a.recv(); p.join(); return r
        with ThreadPoolExecutor(s.n) as e:
            return list(e.map(one, jobs))


def main(a):
    d = a[1]
    if a[0] == "known":
        J = {}
        for k, o, k2 in Fork(4).map(known_job, [(s, f, d) for s in "UR" for f in FOOTS]):
            J[k] = dict(o, K2=k2); print(k)
            for c, r in o.items():
                print("  %-11s truth %.0f: A %+.3f (scatter %.3f, quoted %.3f, ratio %.2f)  f %.3f (scatter %.3f)  al %.2f  scale %.3f  c %.4f  deviance %.0f" % (c, r["truth"], r["A"], r["sd"], r["quoted"], r["pull"], r["f"], r["f_sd"], r["al"], r["scale"], r["c"], r["deviance"]))
            print("  K2 medians, engine over long way, per cent:", {c: np.round(100 * np.array(v), 1).tolist() for c, v in k2.items()})
        k1 = all(abs(r["A"] - r["truth"]) <= .15 and abs(r["f"] - X.W.F0) <= .04 and .7 <= r["pull"] <= 1.4 for v in J.values() for c, r in v.items() if c != "K2"); k2 = all(abs(x) <= .015 for v in J.values() for r in v["K2"].values() for x in r)
        J["K1"], J["K2"] = k1, k2; print("K1", k1, "  K2", k2); json.dump(J, open(os.path.join(X.HERE, "wbj3_known.json"), "w"), indent=1); return
    K = json.load(open(os.path.join(X.HERE, "wbj3_known.json"))); J = {f: {} for f in FOOTS}
    for s, f, n, o in Fork(NP).map(real_job, [(s, f, n, d) for n in ROWS for f in FOOTS for s in "UR"]):
        J[f].setdefault(n, {})[s] = o
    for f in FOOTS:
        print("\n" + f); words = []
        for n in ROWS:
            r = J[f][n]; r["joint"] = j = join(r, f); words.append(j["word"])
            print("  %-48s U A %+.2f+-%.2f f %.3f al %.2f s %.3f c %.4f | R A %+.2f+-%.2f f %.3f al %.2f s %.3f c %.4f | A %+.2f+-%.2f zN %+.2f zB %+.2f diff %+.1f %s" % ((n,) + tuple(r[s][q] for s in "UR" for q in ("A", "eA", "f", "al", "scale", "c")) + (j["A"], j["err"], j["zN"], j["zB"], j["diff"], j["word"])))
        m = J[f]["main"]
        for s in "UR":
            print("  %s main: f %.3f +- %.3f (at A=0 %.3f, at A=1 %.3f)  goodness %s  loglik lost at Newton %.1f, at the boost %.1f\n     worst bins [pull, accel. bin, from speed, seen, expected] %s\n     by speed %s" % (s, m[s]["f"], m[s]["ef"], m[s]["f_at_newton"], m[s]["f_at_boost"], m[s]["good"], m[s]["dnll_newton"], m[s]["dnll_boost"], m[s]["worst"], m[s]["by_speed"]))
        ok = K["K1"] and K["K2"]; nofit = any(m[s]["good"]["p"] < .01 for s in "UR"); J[f]["final"] = w = "NO WORD (a check failed)" if not ok else "NO FIT" if nofit else words[0] + ("" if len(set(words)) == 1 else ", FRAGILE"); print("  WORD:", w)
    json.dump(J, open(os.path.join(X.HERE, "wbj3.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
