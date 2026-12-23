"""KWH3, the two questions of FROZEN_CRITERIA.md section 4: do gas and light agree on this clock in clusters, and what does the sum of the closing page read with both?
  python3 -W ignore -B kwh3_sum.py      -> kwh3_sum.out, kwh3_sum.json      (needs kwh3_run.json)
Parts of the sum: KWH2's (kwh2_sum.json: light of both skies, weakest row; clusters and rotation curves; the kindest pass of the Bullet; the Milky Way). Gas scores: KWH1's, at 7 per Mpc the closing page's (addendum2_seven.json).
Three ways: (i) gas alone, (ii) light alone in its place, (iii) both, added in squares as two tests. Only theta 0.5 and 0.8, the settings run on the lensing clusters; for (i) also over all of KWH2's settings.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, json, math; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); K1 = UP + "/KWH1_whole_halo_of_the_soft_clock"; CR = UP + "/CLR1_closing_rule"
from scipy.stats import norm, chi2
def nsig(c, k): p = chi2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
J = lambda p: json.load(open(p)); R = J(H + "/kwh3_run.json"); K2 = J(UP + "/KWH2_light_on_a_second_sky/kwh2_sum.json"); SV = J(CR + "/addendum2_seven.json"); W = J(CR + "/addendum2_window_all.json"); KL = J(K1 + "/kwh1_light_real.json"); L = []; OUT = {}
def P(s=""): print(s); L.append(s)
word = lambda x: "would read shut" if x >= 5 else "strained" if x >= 3 else "open"
def gas(f, th, mu):
    """C at common error 0.2 and 0.3, mean A less offset, mean A"""
    if mu == 7: c = SV["%s|%g|7" % (f, th)]["clusters"]; return c[0], c[1], None, None
    r = J("%s/kwh1_clusters_run_%s_%g.json" % (K1, f, th))["%g" % mu]; return r["C"], r["C3"], r["mean"], sum(r["A"]) / 12
E7 = {f: sum(J("%s/kwh1_clusters_run_%s_0.5.json" % (K1, f))[m]["err"] for m in ("6.3", "8")) / 2 for f in ("canonical", "alt")}      # the error at 7 per Mpc is not stored: the middle of those at 6.3 and 8
kids = lambda f, th, mu: SV["%s|%g|7" % (f, th)]["light"] if mu == 7 else KL["light"][f]["%g" % th][KL["mu"].index(mu)]
def least(f, way, k, row="main", gasC=0, use="C", light=None, bu=None):
    best = None
    for z in K2[f]["table"]:
        th, mu = z["th"], z["mu"]; q = "%s|%s|%g|%g" % (row, f, th, mu)
        if th not in (.5, .8) or q not in R: continue
        g = gas(f, th, mu); c = R[q][use]; o = z["other"] ** 2 - g[0] ** 2; assert o > -1e-9; li = z["light"] if light is None else light(f, th, mu); b = z["bullet"] if bu is None else next(w for w in W[f] if (w["th"], w["mu"]) == (th, mu))["bullet"][bu]
        x2 = li ** 2 + o + b ** 2 + z["mw"] ** 2 + (g[gasC] ** 2 if way != "ii" else 0) + (c ** 2 if way != "i" else 0); r = dict(th=th, mu=mu, x=math.sqrt(x2), plain=nsig(x2, k), three=nsig(x2, 3), gas=g[gasC], byl=c, light=li, bullet=b, mw=z["mw"], rot=math.sqrt(max(o, 0)))
        if best is None or r["x"] < best["x"]: best = r
    return best
if __name__ == "__main__":
    for f in ("canonical", "alt"):
        P("\n" + f); m = K2[f]["main"]; i = least(f, "i", 5); ok = abs(i["plain"] - m["plain"]) < 1e-9; P("  %s (c) KWH2's sum comes back for gas alone: %.4f against %.4f" % ("PASS" if ok else "FAIL", i["plain"], m["plain"]))
        P("  mean A less offset, gas and light, by setting (theta, per Mpc): gas C, light C; gas net, light net, difference; raw means of A")
        for th in (.5, .8):
            for mu in (3.5, 5., 6.3, 7., 8., 10.):
                g = gas(f, th, mu); r = R["main|%s|%g|%g" % (f, th, mu)]; raw = sum(q["A"] for q in r["rows"]) / len(r["rows"]); n = g[2] if g[2] is not None else g[0] * E7[f]; P("    %4g %4g: %.2f, %.2f; %.2f%s, %.2f, %+.2f; %s, %.2f" % (th, mu, g[0], r["C"], n, "" if g[2] is not None else " (from C)", r["net"], n - r["net"], "%.2f" % g[3] if g[3] is not None else "-", raw))
        g = gas(f, i["th"], i["mu"]); n = g[2] if g[2] is not None else g[0] * E7[f]; r = R["main|%s|%g|%g" % (f, i["th"], i["mu"])]; df = n - r["net"]; P("  question 1, at the sum's best setting (theta %g, %g per Mpc): gas %.3f, light %.3f, difference %.3f: %s" % (i["th"], i["mu"], n, r["net"], df, "AGREE" if abs(df) < .28 else "DISAGREE")); OUT[f] = dict(q1=dict(gas=n, light=r["net"], diff=df, word="AGREE" if abs(df) < .28 else "DISAGREE"), ways={}, rows={})
        for w, k, t in (("i", 5, "gas alone"), ("ii", 5, "light bending alone"), ("iii", 6, "both, two tests: the main reading")):
            r = least(f, w, k); OUT[f]["ways"][w] = r; P("  (%s) %s: %.2f plain errors (%.2f in squares; with stiffness and switch paid for %.2f) at theta %g, %g per Mpc: light of galaxies %.2f, clusters by gas %.2f, by light %.2f, rotation %.2f, the Bullet %.2f, the Milky Way %.2f; %s" % (w, t, r["plain"], r["x"], r["three"], r["th"], r["mu"], r["light"], r["gas"], r["byl"], r["rot"], r["bullet"], r["mw"], word(r["plain"])))
        main = word(OUT[f]["ways"]["iii"]["plain"])
        for name, kw in {"common error 0.3 in both": dict(gasC=1, use="C3"), "common error 0.3 for gas only": dict(gasC=1), "lensing masses 10 per cent lower": dict(row="lensing masses 10 per cent lower"), "core mass 20 per cent lower in the lensing clusters": dict(row="core mass 20 per cent lower"), "only clusters that reach 600 kpc": dict(use="six"), "the four mergers in": dict(row="the four mergers in"), "KiDS's light alone": dict(light=kids), "starts of the Bullet up to 300 kpc": dict(bu=0)}.items():
            r = least(f, "iii", 6, **kw); OUT[f]["rows"][name] = r; P("    row, %s: %.2f at theta %g, %g per Mpc; %s%s" % (name, r["plain"], r["th"], r["mu"], word(r["plain"]), "" if word(r["plain"]) == main else "   [other reading]"))
        fr = [n for n, r in OUT[f]["rows"].items() if word(r["plain"]) != main]; OUT[f]["fragile"] = fr; P("  reading of (iii): %s%s" % (main, ", FRAGILE: " + "; ".join(fr) if fr else ", no row changes it"))
        r = least(f, "ii", 5, use="C3"); P("  no part of the page: light bending alone with common error 0.3: %.2f; light bending alone with KiDS's light of galaxies: %.2f" % (r["plain"], least(f, "ii", 5, light=kids)["plain"])); OUT[f]["ii03"] = r["plain"]
    json.dump(OUT, open(H + "/kwh3_sum.json", "w"), indent=0); P("\nKWH3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/kwh3_sum.out", "w").write("\n".join(L) + "\n")
