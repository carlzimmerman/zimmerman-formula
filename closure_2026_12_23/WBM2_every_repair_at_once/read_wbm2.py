#!/usr/bin/env python3
"""WBM2, the word (rules: FROZEN_CRITERIA.md, aec292be05). Written before any repaired value was read.
  python3 -B read_wbm2.py OUT        OUT/pairs.npz and OUT/sky_*.json  ->  wbm2.json
One reading fixed here: a sample votes only if its free speed scale lies in 0.95 to 1.05 (WBJ1's rule).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm2 as X
FOOTS, SYS, W, H = X.FOOTS, X.SYS, X.W, X.H
LO, HI, DROP = .95, 1.05, .028


def joint(g, S, f, votes, k=1.0):
    """g[s]: value; S[s]: gammas of the skies in the order of their numbers. Residual, its error (joint scatter and shared systematic error), scatter."""
    w = {s: 1 / (S[s].std(ddof=1) ** 2 + (k * SYS[s][f]) ** 2) for s in votes}; T = sum(w.values()); w = {s: x / T for s, x in w.items()}
    J = sum(w[s] * S[s] for s in votes); sy = sum(w[s] * k * SYS[s][f] for s in votes)
    return sum(w[s] * g[s] for s in votes) - J.mean(), float(np.hypot(J.std(ddof=1), sy)), float(J.std(ddof=1))


def word(z):
    a = [abs(z[f]["zN"]) for f in FOOTS]; b = [abs(z[f]["zB"]) for f in FOOTS]
    for near, far, nm in ((a, b, "NEWTON"), (b, a, "TO THE BOOST")):
        if max(near) < 2 and min(far) >= 2:
            return "FAVOURS " + nm.replace("TO ", "") if min(far) >= 3 else "LEANS " + nm
    return "CANNOT TELL"


def run(out):
    Z = np.load(os.path.join(out, "pairs.npz")); H.models(); D, G = {}, {}
    for s in "UR":
        for nm in ("main", "mass2", "reglist", "noplx", "plain", "registered"):
            c = {k: Z["%s_%s|%s" % (s, nm, k)] for k in W.COLS}; gN, vt = W.arr(c); G[s, nm] = X.gammas(gN, vt, 32); D["%s %s" % (s, nm)] = dict(n=len(vt), **{f: [round(x, 4) for x in G[s, nm][f]] for f in FOOTS})
    for k, v in D.items():
        print("%-14s %6d pairs   " % (k, v["n"]) + "   ".join("%s %.4f (scale %.3f)" % (f, *v[f]) for f in FOOTS))
    S = {}
    for case in X.CASES:
        J = json.load(open(os.path.join(out, "sky_%s.json" % case)))
        for k, v in J.items():
            s, g = k.split("|"); v = sorted(v, key=lambda x: x["k"])
            for f in v[0]["g"]:
                S[case, s, g[0], f] = np.array([x["g"][f][0] for x in v])

    def read(case="main", data="main", only="UR", k=1.0, drop=0.0):
        z = {}
        for f in FOOTS:
            votes = [s for s in only if LO <= G[s, data][f][1] <= HI]
            if not votes:
                z[f] = dict(votes="", zN=np.nan, zB=np.nan); continue
            g = {s: G[s, data][f][0] for s in votes}; rn, en, sn = joint(g, {s: S[case, s, "N", f] for s in votes}, f, votes, k); rb, eb, sb = joint(g, {s: S[case, s, "B", f] - drop for s in votes}, f, votes, k)
            z[f] = dict(votes=votes, zN=round(rn / en, 2), zB=round(rb / eb, 2), rN=round(rn, 4), eN=round(en, 4), rB=round(rb, 4), eB=round(eb, 4), stat=round(sn, 4), apart=round((rn - rb) / max(en, eb), 2))
        return dict(word=word(z), **z)
    J = dict(values=D, skies={"%s %s %s %s" % k: [round(float(v.mean()), 4), round(float(v.std(ddof=1)), 4)] for k, v in S.items()}, main=read(), vote={}, shown={})
    J["K4"] = all(J["main"][f]["apart"] >= 2 for f in FOOTS)
    J["vote"] = {"shapes from the other sample": read("cross"), "shapes as published": read("published"), "no hidden stars": read("nohidden"), "hidden stars in 0.373": read("hidden373"), "slow hidden stars only": read("slow"), "near alone": read(only="U"),
                 "far alone": read(only="R"), "systematic errors doubled": read(k=2.0), "boosted sky lowered by 0.028": read(drop=DROP), "second mass relation": read(data="mass2"), "steeper orbit sizes": read("steeper")}
    J["shown"] = {"registered list": read(data="reglist"), "no parallax correction": read(data="noplx"), "motions as built": read(data="plain"), "one shape, 1.35": read("one135"), "thermal shapes": read("thermal"), "orbit sizes as the raw counts": read("rawsizes")}
    fr = [k for k, v in J["vote"].items() if v["word"] != J["main"]["word"]]; J["fragile_by"] = fr
    J["final"] = (J["main"]["word"] if J["K4"] else "NO WORD (K4)") + ("; FRAGILE by " + ", ".join(fr) if fr else "")

    def line(k, v):
        print("  %-32s %-22s" % (k, v["word"]) + "   ".join("%s zN %+.2f zB %+.2f" % (f, v[f]["zN"], v[f]["zB"]) for f in FOOTS))
    for case in X.CASES:
        print("skies %-10s" % case, "  ".join("%s %s %s %.4f (%.3f)" % (s, g, f[:3], S[case, s, g, f].mean(), S[case, s, g, f].std(ddof=1)) for s in "UR" for g in "NB" for f in FOOTS))
    line("MAIN", J["main"]); print("   ", {f: J["main"][f] for f in FOOTS}, "K4", J["K4"])
    for k, v in J["vote"].items():
        line(k, v)
    print("shown, no vote")
    for k, v in J["shown"].items():
        line(k, v)
    print("WORD:", J["final"]); json.dump(J, open(os.path.join(X.HERE, "wbm2.json"), "w"), indent=1)


if __name__ == "__main__":
    run(sys.argv[1])
