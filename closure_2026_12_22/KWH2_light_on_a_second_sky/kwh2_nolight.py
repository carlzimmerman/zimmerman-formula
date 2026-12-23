"""KWH2, after the fact, no vote: what is left of the closing page's sum if light says less than the joint count makes it say.
  python3 -W ignore -B kwh2_nolight.py      -> kwh2_nolight.out
(1) no light at all: clusters, rotation curves, the Bullet and the Milky Way only; (2) light with extra company of any size in each mass bin, the reviewer's fit (review/rv_d.out), theta 0.5 only; (3) how much mass such a signal needs, beside the neighbours ENV1 counted.
For (3): a signal E that is flat from 250 kpc to R needs m(<r) / (pi r^2) - Sigma(r) = E there. The least mass that does it has Sigma(R) = 0, so M(<R) = pi R^2 E.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, math, os, re
from scipy.stats import norm, chi2
H = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(H + "/kwh2_sum.json")); L = []; P = lambda s="": (print(s), L.append(s)); nsig = lambda x, k: float(norm.isf(chi2.sf(x * x, k) / 2)); t = open(H + "/review/rv_d.out").read(); s = t[t.index("== extra flat signal beyond 250 kpc, free for each mass bin"):]; s = s[:s.index("\n== ", 5)]; E = {}
for part, head in (("all eleven rings", "main:"), ("without rings beyond 400 kpc", "no rings beyond 400:"), ("twelve rings, to 1,000 kpc", "twelve rings")):
    u = s[s.index(head):]
    for f in ("canonical", "alt"): l = re.search(r"%s: (3\.5 .*)" % f, u)[1]; E[part, f] = {float(a): float(b) for a, b in re.findall(r"([\d.]+) ([\d.]+) E \[", l)}
for f in ("canonical", "alt"):
    g = J[f]["table"]; z = min(g, key=lambda q: math.sqrt(q["other"] ** 2 + q["bullet"] ** 2 + q["mw"] ** 2)); x = math.sqrt(z["other"] ** 2 + z["bullet"] ** 2 + z["mw"] ** 2); P("%s, no light at all: %.2f in squares, %.2f plain errors (four numbers) at theta %g, %g per Mpc" % (f, x, nsig(x, 4), z["th"], z["mu"]))
    for part in ("all eleven rings", "without rings beyond 400 kpc", "twelve rings, to 1,000 kpc"):
        e = E[part, f]; y = min(((math.sqrt(e[q["mu"]] ** 2 + q["other"] ** 2 + q["bullet"] ** 2 + q["mw"] ** 2), q["mu"]) for q in g if q["th"] == .5 and q["mu"] in e)); P("%s, extra company free in each mass bin, light by %s: S " % (f, part) + " ".join("%g: %.2f" % (m, e[m]) for m in sorted(e)) + "; the sum %.2f in squares, %.2f plain errors at %g per Mpc" % (y[0], nsig(y[0], 5), y[1]))
m = re.search(r"\| 11\.0 to 11\.5 \| [\d,]+ \| ([\d.]+), ([\d.]+), ([\d.]+ \+- [\d.]+)", open(os.path.dirname(H) + "/ENV1_company_of_lone_galaxies/RESULT.md").read()); P("a flat extra signal beyond 250 kpc needs at least this much more mass inside 630 kpc, in 1e12 suns: " + "; ".join("%g Msun/pc^2: %.1f" % (e, math.pi * .63 ** 2 * e) for e in (.5, 1, 2, 4)) + ". ENV1, lone galaxies of log star mass 11.0 to 11.5, all counted neighbours between 0.3 and 1 Mpc: sky %s, simulation %s, ratio %s" % m.groups())
P("KWH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/kwh2_nolight.out", "w").write("\n".join(L) + "\n")
