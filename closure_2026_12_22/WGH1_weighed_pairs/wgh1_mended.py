"""WGH1 and MGP1 after the fact, no vote (2026-12-23): both lanes' own frozen grade (weakest row, milder of the published draw and the mean of twelve) in the
simulated sky as it is and mended as OPR12 and LHL1 mend it (galaxies whose halo the simulation lost), with WGH1's weight, both skies' weight (WGH2) and MGP1's assumed one.
Nothing is moved again: LHL1's skies and replays are read (_external_data/lhl1, opr12, wgh1). python3 -B wgh1_mended.py -> wgh1_mended.out/.json. Only the stiffnesses LHL1 replayed: 0, 2, 3.5.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, json, math, numpy as np; from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data"); J = lambda p: json.load(open(p)); FT = ("canonical", "alt"); TT = (0., .5, 1., 1.5, 2.); K = range(13); L = []
DR = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); FR = ("main", "held 3", "lag 0.5 Gyr", "back first"); MU = {0: 1, 2: 5, 3.5: 6}      # place of each stiffness in WGH1's stored list
Z = np.load(E + "/wgh1/score.npz"); S0 = np.load(E + "/opr12/sky.npz")["w"][:, :, 0]; SK = {(i, k): J(f"{E}/lhl1/sky_{i}_{k}.json") for i in range(5) for k in K}; MV = {}
say = lambda s="": (print(s, flush=True), L.append(s))
def at(d, q, t): return CubicSpline(TT, np.log(np.array([d[f"{q}|{x:g}"] for x in TT])))(np.clip(t, -.25, 2.))
def mv(f, r, m, al, q, t):
    p = f"{E}/lhl1/mv/{f}_{r.replace(' ', '-')}_{'none_0' if m is None else f'one_{m:g}'}_{al:g}.json"; MV.setdefault(p, None)
    if MV[p] is None: MV[p] = J(p)
    return at(MV[p], q, t)
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
def sky(q, t): D = Z["D"].copy(); D[:, :, 0] += np.log(S0) - np.array([[at(SK[i, k], q, t) for k in K] for i in range(5)]); return D
def grade(D, f, m, a, s, lp, lq):
    """lp[row]: ln of the forecast per draw and ring; lq: the same with halos times the weight (None: left out)"""
    v = np.array([[score(D[r, k, 0], D[r, k, 1], lp["main"][k], a, s) for r in range(5)] + [score(D[0, k, 0], D[0, k, 1], lp[r][k], a, s) for r in FR[1:]] + ([] if lq is None else [score(D[0, k, 0], D[0, k, 1], lq[k], a, s)]) for k in K]); w = v.min(1); n = DR + FR[1:] + ("halos times alpha",)
    return dict(use=float(min(w[0], w[1:].mean())), pub=float(w[0]), mean=float(w[1:].mean()), main=float(min(v[0, 0], v[1:, 0].mean())), row=n[int(v[0].argmin())])
def one(q, t, al, er, f, m, assumed=False):
    D = sky(q, t); fac = 1 / .9909 if q == "none" else 1.; a, s = (0., .12) if assumed else (.5 * math.log(al * fac), .5 * er / (al * fac)); ref = lambda r: mv("canonical", "back first" if r == "back first" else "main", None, 1., q, t); lp = {r: mv(f, r, m, 1., q, t) - ref(r) for r in FR}
    return grade(D, f, m, a, s, lp, None if assumed else mv(f, "main", m, .876, q, t) - mv("canonical", "main", None, .876, q, t))
SKIES = [("sky as it is", "one", 0.), ("as a gas simulation has them (t 1.56)", "main", 1.56), ("t less its error", "main", 1.29), ("t and its error", "main", 1.83), ("all lost galaxies kept", "one", 1.44), ("half of the count", "half", 1.88), ("speed of all satellites (t 0.65)", "main", .65), ("as slow as DESI's faint companions (t -0.11)", "main", -.11), ("pairs with a lost galaxy left out", "none", 0.)]
if __name__ == "__main__":
    # known answer 1: this file's score on WGH1's stored lists gives WGH1's published grade; 2: LHL1's replay in the sky as it is, against the same
    pub = J(HERE + "/wgh1_score_main.json"); ass = J(HERE + "/wgh1_score_assumed.json"); p = np.log(Z["p"]); d1 = []; d2 = []; a, s = .5 * math.log(.876), .5 * .127 / .876
    for i, f in enumerate(FT):
        for m, c in MU.items():
            g = grade(Z["D"], f, m, a, s, {r: p[i, j, c] - p[i, j, 0] for j, r in enumerate(FR)}, None); h = grade(Z["D"], f, m, 0., .12, {r: p[i, j, c] - p[i, j, 0] for j, r in enumerate(FR)}, None); o = pub[f"{f}|{m}"]; d1 += [abs(g["pub"] - o["pub"]) if o["row"] != "halos times alpha" else 0, abs(h["pub"] - ass[f"{f}|{m}"]["pub"])]
            x = one("one", 0., .876, .127, f, m); d2.append(x["use"] - min(o["pub"], o["mean"]))
    say(f"known answer, own rule on the stored lists: WGH1's and MGP1's published numbers come back to {max(d1):.3f}"); say(f"known answer, LHL1's replay in the sky as it is, against WGH1's page: {min(d2):+.2f} to {max(d2):+.2f} (random viewing directions)"); out = {}
    assert max(d1) < .02 and max(map(abs, d2)) < .3
    for nm, al, er, asm in (("WGH1's grade, its own weight 0.876 +- 0.127", .876, .127, False), ("WGH1's grade, both skies' weight 0.878 +- 0.111 (WGH2)", .8784, .1114, False), ("MGP1's grade, weight assumed 1 +- 0.25", 1., .24, True)):
        for f in FT:
            say(f"\n{f}, {nm}: weakest row [main row] at mu_K 0, 2, 3.5; no slow fall; row that counts at 2")
            for n, q, t in SKIES:
                g = [one(q, t, al, er, f, m, asm) for m in MU]
                if asm: 
                    for x in g: x["use"] = x["pub"]                                                                    # MGP1 graded its published draw
                D = sky(q, t); fac = 1 / .9909 if q == "none" else 1.; a, s = (0., .12) if asm else (.5 * math.log(al * fac), .5 * er / (al * fac)); N = [score(D[0, k, 0], D[0, k, 1], np.zeros(4), a, s) for k in K]; N = N[0] if asm else max(N[0], np.mean(N[1:])); out[f"{nm}|{f}|{n}"] = [x["use"] for x in g] + [float(N)]
                say(f"  {n:46s} " + " ".join(f"{x['use']:.2f}" for x in g) + "  [" + " ".join(f"{x['main']:.2f}" for x in g) + f"]  {N:.2f}  {g[1]['row']}")
    # the same grade from OPR12's own files (its replay, its viewing directions): lost galaxies at their neighbours' speed (FAST), their pairs left out (OUT); beside it LHL1's files for the same two skies
    W = np.load(E + "/opr12/sky.npz")["w"]; rd = lambda f, r, m, al, s: np.log(np.array(J(f"{E}/opr12/mv/{f}_{r.replace(' ', '-')}_{'none_0' if m is None else f'one_{m:g}'}_{al:g}.json")[s])); rec = J(HERE + "/../OPR12_what_the_clock_verdicts_assume/opr12_score.json"); say("\ncheck, WGH1's weight, weakest row [main row] at mu_K 0, 2, 3.5: OPR12's files | LHL1's files"); dm = []; dw = []
    for f in FT:
        for i, n, q, t in ((0, "ASIS", "one", 0.), (1, "FAST", "one", 1.), (2, "OUT", "none", 0.)):
            D = Z["D"].copy(); D[:, :, 0] += np.log(W[:, :, 0]) - np.log(W[:, :, i]); fac = 1 / .9909 if n == "OUT" else 1.; a, s = .5 * math.log(.876 * fac), .5 * .127 / (.876 * fac); x = []
            for m in MU: x.append(grade(D, f, m, a, s, {r: rd(f, r, m, 1., n) - rd("canonical", "back first" if r == "back first" else "main", None, 1., n) for r in FR}, rd(f, "main", m, .876, n) - rd("canonical", "main", None, .876, n))); dm.append(abs(x[-1]["main"] - rec[f"{n}|{f}|one|{m:g}"]["raw"]))
            y = [one(q, t, .876, .127, f, m) for m in MU]; dw += [u["use"] - v["use"] for u, v in zip(x, y)]; pr = lambda g: " ".join(f"{u['use']:.2f}" for u in g) + " [" + " ".join(f"{u['main']:.2f}" for u in g) + "]"; say(f"  {f:9s} {n:4s} {pr(x)} | {pr(y)}")
    say(f"  OPR12's printed main rows come back to {max(dm):.3f}; weakest rows of the two sets differ by {min(dw):+.2f} to {max(dw):+.2f}")
    # CLF5's joint count (light and pairs, each above its own best) at the stiffnesses replayed: pairs above no slow fall row by row, this program only; light from CLF5's page (milder of its two programs)
    import re; LI = {}; f = None
    for l in open(HERE + "/../CLF5_lone_galaxies_weigh_the_clock/RESULT.md"):
        c = [x.strip() for x in l.split("|")]
        if len(c) == 9 and re.fullmatch(r"[\d.]+", c[1]): LI[float(c[1])] = {"canonical": (float(c[2]), float(c[3]), float(c[4].split()[0].strip("*"))), "alt": (float(c[5]), float(c[6]), float(c[7].split()[0].strip("*")))}
    def beyond(q, t, al, er, f, m):
        D = sky(q, t); fac = 1 / .9909 if q == "none" else 1.; a, s = .5 * math.log(al * fac), .5 * er / (al * fac); o = np.zeros(4); g = []
        for r in FR: lp = mv(f, r, m, 1., q, t) - mv("canonical", "back first" if r == "back first" else "main", None, 1., q, t); g += [(i, lp) for i in (range(5) if r == "main" else (0,))]
        g.append((0, mv(f, "main", m, .876, q, t) - mv("canonical", "main", None, .876, q, t))); v = np.array([[score(D[i, k, 0], D[i, k, 1], lp[k], a, s) ** 2 - score(D[i, k, 0], D[i, k, 1], o, a, s) ** 2 for i, lp in g] for k in K]); return min(math.sqrt(max(v[0].min(), 0)), math.sqrt(max(v[1:].mean(0).min(), 0)))
    say("\nCLF5: pairs above no slow fall, and joined with light, at mu_K 2 and 3.5 (CLF5's page: " + "; ".join(f"{f} pairs {LI[2.][f][1]}, {LI[3.5][f][1]}, joint {LI[2.][f][2]}, {LI[3.5][f][2]}" for f in FT) + ")")
    for nm, al, er in (("WGH1's weight", .876, .127), ("both skies' weight", .8784, .1114)):
        for f in FT:
            for n, q, t in SKIES: x = [beyond(q, t, al, er, f, m) for m in (2, 3.5)]; say(f"  {nm:18s} {f:9s} {n:46s} pairs {x[0]:.2f} {x[1]:.2f}  joint {math.hypot(x[0], LI[2.][f][0]):.2f} {math.hypot(x[1], LI[3.5][f][0]):.2f}")
    say("\nWGH1; after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/wgh1_mended.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(HERE + "/wgh1_mended.json", "w"), indent=0)
