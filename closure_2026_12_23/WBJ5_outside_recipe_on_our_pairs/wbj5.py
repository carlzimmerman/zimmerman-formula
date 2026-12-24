#!/usr/bin/env python3
"""WBJ5: an outside team's recipe, after its abstract, on our wide pairs (FROZEN_CRITERIA.md, 204e55631e). Engine: WBJ3's wbj_mix.py.
  python3 -B wbj5.py known DIR    checks on long-way skies, no real pair read      -> wbj5_known.json
  python3 -B wbj5.py real DIR     the real pairs                                   -> wbj5.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ3_hidden_share_from_speeds"))
import wbj_mix as X  # noqa: E402
from wbj3 import FOOTS, Fork, SYS, word  # noqa: E402
FIVE = ("0.1", "0.2", "0.4", "0.8", "1.6"); OUTSIDE = (.99, .068)
ROWS = {"main": {}, "eccentricities thermal": dict(al=1.0), "no unrelated pairs": dict(chance=False), "pairs above 1.41 left out": dict(vmax=2 ** .5), "three middle widths": dict(kinds=FIVE[1:4]), "no parallax correction": dict(raw=True)}


def known_job(a):
    s, foot, case, d = a; mx = X.Mix(os.path.join(d, "draws_%s.npz" % s), "pull", foot, FIVE); L = np.load(os.path.join(d, "long_%s_%s.npz" % (s, case))); R = []
    for v, g, k in zip(L["vt"], L["gN"], L["sk"]):
        n = mx.data(v, g, k); b = X.fit(mx, n); R.append([b["x"], X.error(mx, n, b, .1), sum(b["shares"]), b["al"], b["scale"]])
    R = np.array(R); m = R.mean(0); return s, foot, case, dict(G=float(m[0]), sd=float(R[:, 0].std(ddof=1)), quoted=float(np.median(R[:, 1])), pull=float(R[:, 0].std(ddof=1) / np.median(R[:, 1])), kicked=float(m[2]), al=float(m[3]), scale=float(m[4]))


def real_job(a):
    s, foot, name, d = a; kw = dict(ROWS[name]); raw = kw.pop("raw", False); kinds = kw.pop("kinds", FIVE); t = s + ("_raw" if raw else ""); mx = X.Mix(os.path.join(d, "draws_%s.npz" % t), "pull", foot, kinds); D = np.load(os.path.join(d, "real_%s.npz" % t))
    n = mx.data(D["vt"], D["gN"], D["sk"], kw.get("vmax", 6.0)); b = X.fit(mx, n, **kw); o = dict(G=b["x"], eG=X.error(mx, n, b, .1, **kw), shares=[round(q, 4) for q in b["shares"]], kicked=sum(b["shares"]), al=b["al"], scale=b["scale"], c=b["c"], n=int(n.sum()))
    if name == "main":
        o["good"] = X.goodness(mx, n, b, 2)
    return s, foot, name, o


def join(R, foot, law, use="UR"):
    e = {s: 2 * SYS[s][foot] for s in use}; w = {s: 1 / (R[s]["eG"] ** 2 + e[s] ** 2) for s in use}; T = sum(w.values()); m = lambda q: sum(w[s] * q[s] for s in use) / T
    G, L = m({s: R[s]["G"] for s in use}), m({s: law[s] for s in use}); er = float(np.sqrt(sum((w[s] / T * R[s]["eG"]) ** 2 for s in use) + sum(w[s] / T * e[s] for s in use) ** 2)); dis = False
    if len(use) == 2:
        dz = (R["U"]["G"] - R["R"]["G"]) / np.sqrt(R["U"]["eG"] ** 2 + R["R"]["eG"] ** 2 + (e["U"] - e["R"]) ** 2); dis = abs(dz) >= 3
    zn, zb = (G - 1) / er, (G - L) / er; q = abs(G - OUTSIDE[0]) / np.hypot(er, OUTSIDE[1])
    return dict(G=G, err=er, G_law=L, zN=zn, zB=zb, diff=float(dz) if len(use) == 2 else None, word=word(zn, zb, dis), outside=round(float(q), 2), outside_word="AGREES WITH THE OUTSIDE VALUE" if q < 2 else "DIFFERS FROM THE OUTSIDE VALUE")


def main(a):
    d = a[1]
    if a[0] == "known":
        J = {}
        for s, f, c, r in Fork(4).map(known_job, [(s, f, c, d) for s in "UR" for f in FOOTS for c in ("N", "B" + f)]):
            J["%s|%s|%s" % (s, f, c[0])] = r; print(s, f, c, {k: round(v, 3) for k, v in r.items()})
        J["K1"] = all(abs(J["%s|%s|N" % (s, f)]["G"] - 1) <= .05 and .7 <= J["%s|%s|N" % (s, f)]["pull"] <= 1.4 for s in "UR" for f in FOOTS); print("K1", J["K1"])
        json.dump(J, open(os.path.join(HERE, "wbj5_known.json"), "w"), indent=1); return
    K = json.load(open(os.path.join(HERE, "wbj5_known.json"))); J = {f: {} for f in FOOTS}
    for s, f, n, o in Fork(6).map(real_job, [(s, f, n, d) for n in ROWS for f in FOOTS for s in "UR"]):
        J[f].setdefault(n, {})[s] = o
    for f in FOOTS:
        law = {s: K["%s|%s|B" % (s, f)]["G"] for s in "UR"}; words = []; print("\n%s   G_law U %.3f R %.3f" % (f, law["U"], law["R"])); R = J[f]
        def show(n, j):
            words.append(j["word"]); print("  %-28s G %.3f +- %.3f  zN %+.2f zB %+.2f diff %s  %s; outside %.2f %s" % (n, j["G"], j["err"], j["zN"], j["zB"], j["diff"] and round(j["diff"], 1), j["word"], j["outside"], j["outside_word"]))
        for n in ROWS:
            r = R[n]; r["joint"] = join(r, f, law); show(n, r["joint"])
            for s in "UR":
                print("      %s G %.3f +- %.3f  kicked %.3f %s  al %.2f  scale %.3f  c %.4f  %s" % (s, r[s]["G"], r[s]["eG"], r[s]["kicked"], r[s]["shares"], r[s]["al"], r[s]["scale"], r[s]["c"], r[s].get("good", "")))
        for s in "UR":
            R[s + " alone"] = j = join(R["main"], f, law, s); show(s + " alone", j)
        m = R["main"]; k2 = m["joint"]["G_law"] - 1 >= 3 * m["joint"]["err"]; nofit = any(m[s]["good"]["p"] < .01 for s in "UR")
        R["final"] = w = "NO WORD (K1)" if not K["K1"] else "NO FIT" if nofit else "CANNOT TELL (no power)" if not k2 else words[0] + ("" if len(set(words)) == 1 else ", FRAGILE"); R["K2"] = bool(k2); print("  K2", k2, " WORD:", w, "|", m["joint"]["outside_word"])
    json.dump(J, open(os.path.join(HERE, "wbj5.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
