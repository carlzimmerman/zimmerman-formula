"""KWH2 step 3: the sum of FROZEN_CRITERIA.md section 5. The words of section 6 are not given: check (e) failed, so the lane's word is NO POWER on both footings (AMENDMENT_A1.md). What they would have been is printed as "would read".
  python3 -W ignore -B kwh2_sum.py      -> kwh2_sum.out, kwh2_sum.json
The light of lone galaxies on both skies takes the place of KiDS's light in the closing page's count (../CLR1_closing_rule/addendum2_window_all.json); clusters, rotation curves, the Bullet and the Milky Way as they stand there and in SCM1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, json, math, sys; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); CR = UP + "/CLR1_closing_rule"
from scipy.stats import norm, chi2
def nsig(c, k): p = chi2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
L = []; P = lambda s="": (print(s), L.append(s)); J = json.load(open(H + "/kwh2_light_real.json")); SF, same = J["S"], J["same"]; W = json.load(open(CR + "/addendum2_window_all.json")); K1 = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json")); SV = json.load(open(CR + "/addendum2_seven.json")); MW = json.load(open(UP + "/SCM1_soft_clock_in_the_milky_way/scm1.json")); FT = ("canonical", "alt"); word = lambda x: "THE LAST CORNER SHUTS" if x >= 5 else "STAYS STRAINED" if x >= 3 else "OPENS"; OUT = {}
kids = lambda f, t, m: SV["%s|%g|7" % (f, t)]["light"] if m == 7 else K1["light"][f]["%g" % t][K1["mu"].index(m)]
def least(f, S, cl=0, bu=1, mw=True, k=5):
    """the kindest setting: S(theta, stiffness) light; cl: way of counting clusters; bu: the Bullet's way (1 every pass, 0 starts up to 300 kpc off, 3 with the start speed)"""
    g = []
    for b in W[f]:
        t, m = b["th"], b["mu"]
        if t not in (.5, .8, .95) or not b["bullet"]: continue
        key = "%g|%g" % (m, t); a = b["rest"][cl] ** 2 - kids(f, t, m) ** 2; assert a > -1e-9, (f, t, m, a); z = dict(th=t, mu=m, light=S(key), other=math.sqrt(max(a, 0)), bullet=b["bullet"][bu], mw=MW[f]["S"]["%s|%s" % (repr(m).rstrip("0").rstrip("."), t)] if mw else 0.); z["x"] = math.sqrt(z["light"] ** 2 + a + z["bullet"] ** 2 + z["mw"] ** 2); g.append(z)
    z = min(g, key=lambda q: q["x"]); return dict(z, plain=nsig(z["x"] ** 2, k), three=nsig(z["x"] ** 2, 3)), g
P("NO POWER on both footings (AMENDMENT_A1.md): the sum below has no vote and no word; 'would read' is what section 6 would have said with power"); P("the two skies agree (ordinary halos, p %.3f): %s" % (same, "yes" if same >= .01 else "NO [SKIES DISAGREE]: the milder of KiDS alone and both at once enters"))
for f in FT:
    pick = lambda sky, w: (lambda key: SF[sky][f][key][w]); J_ = pick("both", "weakest") if same >= .01 else (lambda key: min(SF["both"][f][key]["weakest"], kids(f, float(key.split("|")[1]), float(key.split("|")[0])))); z, g = least(f, J_); OUT[f] = dict(word=word(z["plain"]), main=z, rows={}); P("\n%s: %.2f plain errors (%.2f in squares) at theta %g, %g per Mpc: light %.2f, clusters and rotation curves %.2f, the Bullet %.2f, the Milky Way %.2f; would read %s" % (f, z["plain"], z["x"], z["th"], z["mu"], z["light"], z["other"], z["bullet"], z["mw"], word(z["plain"]))); P("  no vote: with stiffness and switch paid for (three numbers) %.2f; with KiDS's light alone, as in the draft, %.2f" % (z["three"], least(f, lambda key: kids(f, float(key.split("|")[1]), float(key.split("|")[0])))[0]["plain"]))
    RW = {"DECADE alone": (pick("DECADE", "weakest"), {}), "the main row": (pick("both", "main"), {}), "extra sources left in": (pick("both", "left"), {}), "two far distance bins only": (pick("both", "far"), {}), "charge held to 60 or less": (pick("both", "x60"), {}), "common cluster error 0.3": (J_, dict(cl=1)), "Bullet starts up to 300 kpc off": (J_, dict(bu=0)), "without the Milky Way": (J_, dict(mw=False, k=4))}
    for n, (S, kw) in RW.items(): r = least(f, S, **kw)[0]; OUT[f]["rows"][n] = r; P("  row, %s: %.2f plain errors at theta %g, %g per Mpc; would read %s%s" % (n, r["plain"], r["th"], r["mu"], word(r["plain"]), "" if word(r["plain"]) == word(z["plain"]) else "   [other word]"))
    OUT[f]["fragile"] = [n for n, r in OUT[f]["rows"].items() if word(r["plain"]) != word(z["plain"])]; P("  rows on another side: " + (", ".join(OUT[f]["fragile"]) or "no"))
    r = least(f, J_, bu=3, k=6)[0]; P("  no vote: with the Bullet's start speed counted in, %.2f at theta %g, %g per Mpc; three numbers and starts up to 300 kpc off, %.2f; clusters by the core only %.2f" % (r["plain"], r["th"], r["mu"], least(f, J_, bu=0)[0]["three"], least(f, J_, cl=2)[0]["plain"]))
    P("  by setting: theta, per Mpc: light on KiDS, DECADE, both (weakest rows) | clusters and rotation curves | the Bullet | the Milky Way | sum in plain errors")
    for q in g: key = "%g|%g" % (q["mu"], q["th"]); P("    %4g %4g: %.2f, %.2f, %.2f | %.2f | %.2f | %.2f | %.2f" % (q["th"], q["mu"], SF["KiDS"][f][key]["weakest"], SF["DECADE"][f][key]["weakest"], SF["both"][f][key]["weakest"], q["other"], q["bullet"], q["mw"], nsig(q["x"] ** 2, 5)))
    OUT[f]["table"] = g
json.dump(dict(same=same, **OUT), open(H + "/kwh2_sum.json", "w"), indent=0); P("\nnot counted: theta 0.95 at 7 per Mpc (the closing page has no clusters there)"); P("KWH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/kwh2_sum.out", "w").write("\n".join(L) + "\n")
