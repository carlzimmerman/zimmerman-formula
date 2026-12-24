#!/usr/bin/env python3
"""WBM7, the word and the share (rules: FROZEN_CRITERIA.md, 310b8acd01).  Written before any weak-pull speed was read.
  python3 -B read_wbm7.py OUT     OUT/pairs7.npz and OUT/sky7_*.json -> wbm7.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm7 as Y
X, V, W, H, FOOTS, SYS = Y.X, Y.V, Y.W, Y.H, Y.FOOTS, Y.SYS
OLD = {"canonical": (.13, .25, .0254 / .163), "alt": (.14, .21, .0260 / .195)}             # WBM3: share, error, its statistical part


def run(out):
    Z = np.load(os.path.join(out, "pairs7.npz")); H.models(); sub = Y.subsets(Z); K = {n: json.load(open(Y.j("wbm7_%s.json" % n))) for n in ("data", "known", "strong", "shapes")}; ok = {"K1": K["data"]["K1"]["ok"], "K2": K["known"]["K2"]["ok"], "K3": K["known"]["K3"]["ok"], "K4": K["known"]["K4"]["ok"], "K5": K["strong"]["K5"]["ok"]}
    A = {n: W.arr({k: Z["N_%s|%s" % (n, k)] for k in W.COLS}) for n in ("main", "mass2", "noplx", "plain")}; M = Z["N_main|M1_msun"] + Z["N_main|M2_msun"]
    r = 2 * (K["strong"]["line"]["slope"] * np.log(M) + K["strong"]["line"]["at_one"]); A["line"] = (A["main"][0] * np.exp(r), A["main"][1] * np.exp(-r / 2))       # ln(speed too high) = a + b ln M is read as a mass too low by twice that
    q = K["strong"]["error line"]; fix = np.exp(-(q["a"] + q["b"] * Z["N_geo|sv"])); A["fixed"] = (A["main"][0], A["main"][1] * fix); lead = "fixed" if Y.TAG else "main"          # ADDENDUM_A, step 2
    if lead == "fixed":
        A["uncorrected"] = A["main"]; A = {n: (g, v if n in ("fixed", "uncorrected", "line") else v * fix) for n, (g, v) in A.items()}
    G = {n: X.gammas(*A[n], 32) for n in A}; G.update({n: X.gammas(A["main"][0][m], A["main"][1][m], 32) for n, m in sub.items() if n != "all"}); S, kap = {}, {}
    for case in Y.CASES:
        D = json.load(open(os.path.join(out, "sky7_%s.json" % case)))
        for g, v in D.items():
            for n in v[0]["g"]:
                for f in v[0]["g"][n]:
                    S[case, n, g[0], f] = np.array([x["g"][n][f][0] for x in v]); kap[case, n, g[0], f] = float(np.mean([x["g"][n][f][1] for x in v]))
    noise = {(g, f): abs(S["err116", "all", g, f].mean() - S["err100", "all", g, f].mean()) / .16 * .05 for g in "NB" for f in FOOTS}

    def read(case="main", data="main", part="all", k=1.0, drop=0.0):
        z = {}
        for f in FOOTS:
            g, kd = G[data][f]; N, B = S[case, part, "N", f], S[case, part, "B", f] - drop; e = {q: np.sqrt(s.std(ddof=1) ** 2 + (k * SYS[f]) ** 2 + noise[q, f] ** 2) for q, s in (("N", N), ("B", B))}; d = B.mean() - N.mean(); sc = kd / kap[case, part, "N", f]
            zz = (np.nan, np.nan) if abs(sc - 1) > .05 else ((g - N.mean()) / e["N"], (g - B.mean()) / e["B"]); sh = (g - N.mean()) / d
            z[f] = dict(gamma=round(g, 4), newton=round(N.mean(), 4), law=round(B.mean(), 4), zN=round(float(zz[0]), 2), zB=round(float(zz[1]), 2), share=round(float(sh), 3), error=round(float(((1 - np.clip(sh, 0, 1)) * e["N"] + np.clip(sh, 0, 1) * e["B"]) / d), 3),
                        statistical=round(float(np.hypot(N.std(ddof=1), noise["N", f]) / d), 3), scale=round(float(sc), 3), apart=round(float(d / max(e.values())), 2))
        return dict(word=V.word(z), **z)
    J = dict(checks=ok, noise={"%s %s" % k: round(v, 4) for k, v in noise.items()}, main=read())
    J["vote"] = {"WBM2's shapes (old pairs)": read("wbm2shapes"), "published shapes": read("published"), "no hidden stars": read("nohidden"), "hidden stars in 0.373": read("hidden373"), "slow hidden stars only": read("slow"), "orbit sizes one error steeper": read("steeper"), "WBM3's orbit sizes": read("wbm3sizes"),
                 "second mass relation": read(data="mass2"), "masses put right with the strong-pull pairs": read(data="line"), "errors times 1.00": read("err100"), "errors times 1.16": read("err116"), **{n: read(data=n, part=n) for n in sub if n != "all"}, "systematic errors doubled": read(k=2.0), "boosted sky lowered by 0.028": read(drop=.028), ("without step 2" if Y.TAG else "excess by expected error put right"): read(data="uncorrected" if Y.TAG else "fixed")}
    J["shown"] = {"no parallax offset": read("noplx", "noplx"), "motions as built": read(data="plain"), "one shape, 1.35": read("one135")}
    J["apart_ok"] = all(J["main"][f]["apart"] >= 2 for f in FOOTS); J["fragile_by"] = [k for k, v in J["vote"].items() if v["word"] != J["main"]["word"]]; good = all(ok.values()) and J["apart_ok"]
    J["final"] = (J["main"]["word"] if good else "NO WORD, information only; would read " + J["main"]["word"] + " (failed: %s)" % ", ".join([k for k, v in ok.items() if not v] + ([] if J["apart_ok"] else ["laws too close"]))) + ("; FRAGILE by " + ", ".join(J["fragile_by"]) if J["fragile_by"] else "")
    J["against_wbm3"] = {f: round(float((J["main"][f]["share"] - OLD[f][0]) / np.hypot(J["main"][f]["statistical"], OLD[f][2])), 2) for f in FOOTS}
    e = H.wbp.EDGES; D = json.load(open(os.path.join(out, "sky7_main.json"))); y = np.log10(A["main"][0] / H.FOOT["alt"]); J["profile_alt"] = []
    for i in range(1, len(e) - 1):
        m = (y >= e[i]) & (y < e[i + 1]); J["profile_alt"].append(dict(edges=[float(e[i]), float(e[i + 1])], n=int(m.sum()), real=round(float(np.median(A["main"][1][m])), 4), error=round(float(np.std([x["med"][i - 1] for x in D["N"]], ddof=1)), 4), newton=round(float(np.mean([x["med"][i - 1] for x in D["N"]])), 4), law=round(float(np.mean([x["med"][i - 1] for x in D["B_alt"]])), 4)))

    def line(k, v):
        print("  %-46s %-20s" % (k, v["word"]) + "  ".join("%s %.4f share %+.2f +- %.2f (stat %.2f) zN %+.2f zB %+.2f scale %.3f |" % (f[:3], *(v[f][q] for q in ("gamma", "share", "error", "statistical", "zN", "zB", "scale"))) for f in FOOTS))
    print("checks", ok); line("MAIN", J["main"]); print("   ", {f: J["main"][f] for f in FOOTS}); [line(k, v) for k, v in J["vote"].items()]; print("shown, no vote"); [line(k, v) for k, v in J["shown"].items()]
    print("middle speeds by pull (alt):"); [print("   ", p) for p in J["profile_alt"]]; print("against WBM3, errors without the shared systematic ones:", J["against_wbm3"]); print("WORD:", J["final"]); json.dump(J, open(Y.j("wbm7.json"), "w"), indent=1)


if __name__ == "__main__":
    run(sys.argv[1])
