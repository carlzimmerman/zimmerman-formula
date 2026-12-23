"""CLR1 addendum 2, after the fact, no vote: the count of addendum2_window.py with the Milky Way's mass as one more number. Lane SCM1 fixed beforehand that its number enters whichever way it falls: S, 20 to 80 kpc. Its amendment A1 adds the mass at 100 to 273 kpc (S2); the sum is then made a second time.
  python3 -W ignore -B addendum2_milky_way.py      (after addendum2_window.py and ../SCM1_soft_clock_in_the_milky_way/scm1.py grade, scm1_outer.py grade)
Added in squares; "plain errors" = the same sum read as a chi-square with one number for each test. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, json, math; H = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(H) + "/SCM1_soft_clock_in_the_milky_way"
from scipy.stats import norm, chi2
def nsig(c, k): p = chi2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
L = []; P = lambda s="": (print(s), L.append(s)); W = json.load(open(H + "/addendum2_window_all.json")); OUT = {}
SRC = {"S": ("the Milky Way from 20 to 80 kpc", json.load(open(SC + "/scm1.json"))), "S2": ("the Milky Way from 20 to 273 kpc (A1)", json.load(open(SC + "/scm1_outer.json")))}
NM = dict(main="clusters as KWH1 counts them", c03="the same, common error 0.3", core="clusters by the core only"); WAY = dict(near="starts up to 300 kpc off", all="every pass", gas="every pass, with the gas where it is seen", start="every pass, with the start speed"); NN = dict(near=5, all=5, gas=5, start=6)
sq = lambda *a: math.sqrt(sum(x * x for x in a)); MU = (3.5, 5., 6.3, 7., 8., 10.); TAB = {}; w2 = lambda x, n: "%.1f (%.1f)" % (x, nsig(x * x, n))
P("the clock that is soft where it is held, without lone pairs, with the Milky Way. In squares (plain errors)")
for src, (lab, M) in SRC.items():
    for f in W:
        S = {tuple(map(float, k.split("|"))): v for k, v in M[f]["S"].items()}; g = [dict(b, S=S[b["mu"], b["th"]]) for b in W[f] if (b["mu"], b["th"]) in S]; r = [b for b in g if b["bullet"]]; P("\n%s, %s: %d settings; alone, by stiffness " % (f, lab, len(g)) + " ".join("%g: %.1f" % (m, min(b["S"] for b in g if b["mu"] == m)) for m in (*MU, 16.)))
        for n, (kn, nm) in enumerate(NM.items()):
            z = min(g, key=lambda b: sq(b["rest"][n], b["S"])); x, y = sq(z["rest"][n], z["S"]), min(b["rest"][n] for b in g); OUT["%s|%s|none|%s" % (src, f, kn)] = dict(x=x, plain=nsig(x * x, 4)); P("  without the Bullet; %s: %.2f (%.1f), without the Milky Way %.2f (%.1f); theta %g, %g per Mpc, the Milky Way %.2f" % (nm, x, nsig(x * x, 4), y, nsig(y * y, 3), z["th"], z["mu"], z["S"]))
        for k, (kw, w) in enumerate(WAY.items()):
            for n, (kn, nm) in enumerate(NM.items()): z = min(r, key=lambda b: sq(b["rest"][n], b["S"], b["bullet"][k])); x, y = sq(z["rest"][n], z["S"], z["bullet"][k]), min(sq(b["rest"][n], b["bullet"][k]) for b in r); OUT["%s|%s|%s|%s" % (src, f, kw, kn)] = dict(x=x, plain=nsig(x * x, NN[kw]), before=y, before_plain=nsig(y * y, 4), th=z["th"], mu=z["mu"], S=z["S"]); P("  %s; %s: %.2f (%.1f), without the Milky Way %.2f (%.1f); theta %g, %g per Mpc, the Milky Way %.2f" % (w, nm, x, nsig(x * x, NN[kw]), y, nsig(y * y, 4), z["th"], z["mu"], z["S"]))
        for m in MU: h = [b for b in r if b["mu"] == m]; TAB[src, f, m] = dict(rest=min(b["rest"][0] for b in h), bullet=min(b["bullet"][1] for b in h), mw=min(b["S"] for b in h), all=min(sq(b["rest"][0], b["S"], b["bullet"][1]) for b in h), start=min(sq(b["rest"][0], b["S"], b["bullet"][3]) for b in h), near=min(sq(b["rest"][0], b["S"], b["bullet"][0]) for b in h))
P("\nthe table of the page: at each stiffness the kindest switch of each column. X (plain errors); canonical / alt\n| per Mpc | light, clusters, rotation curves | the Bullet, kindest pass | the Milky Way | all together |\n|---|---|---|---|---|"); j = " / ".join
for m in MU: a = [TAB["S", f, m] for f in W]; P("| %g | " % m + " | ".join((j(w2(x["rest"], 3) for x in a), j("%.1f" % x["bullet"] for x in a), j("%.1f" % x["mw"] for x in a), j(w2(x["all"], 5) for x in a))) + " |")
P("\nbeside it, all together in other readings: only starts up to 300 kpc off | with the start speed | the Milky Way out to 273 kpc")
for m in MU: a, o = [TAB["S", f, m] for f in W], [TAB["S2", f, m] for f in W]; P("  %4g per Mpc: " % m + " | ".join((j(w2(x["near"], 5) for x in a), j(w2(x["start"], 6) for x in a), j(w2(x["all"], 5) for x in o))))
json.dump(dict(least=OUT, table={"%s|%s|%g" % k: v for k, v in TAB.items()}), open(H + "/addendum2_milky_way.json", "w"), indent=0); P("CLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_milky_way.out", "w").write("\n".join(L) + "\n")
