"""CLR1 addendum 2, after the fact, no vote: the soft clock with lone pairs counted in as well, and the sum of addendum2_milky_way.py with stiffness and switch paid for.
  python3 -W ignore -B addendum2_pairs.py      (after addendum2_window.py and addendum2_milky_way.py)
Lone pairs: from addendum2_window.out, which reads them for theta 0.5 in three simulated skies (light and pairs scored together, clusters, rotation curves, the Bullet's kindest pass); 7 per Mpc was not run with pairs. The Milky Way's S (../SCM1_soft_clock_in_the_milky_way/scm1.json) is added here. Six numbers: light, pairs, clusters, rotation curves, the Bullet, the Milky Way.
"Paid for": the same least sum read as a chi-square with two numbers fewer. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, re, json, math; H = os.path.dirname(os.path.abspath(__file__)); from scipy.stats import norm, chi2
def nsig(x, k): p = chi2.logsf(x * x, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
L = []; P = lambda s="": (print(s), L.append(s)); T = open(H + "/addendum2_window.out").read(); M = json.load(open(os.path.dirname(H) + "/SCM1_soft_clock_in_the_milky_way/scm1.json")); A = json.load(open(H + "/addendum2_milky_way.json"))["least"]; FT = ("canonical", "alt"); O = dict(pairs={}, paid={})
P("the soft clock with lone pairs counted in, theta 0.5, least over 5, 6.3, 8 and 10 per Mpc: in squares (plain errors, six numbers; with stiffness paid for, five)")
for f, h in zip(FT, T.split("\nalt, without any lone pair")):
    sky = {}
    for l in h[h.index("with lone pairs, theta 0.5"):].split("\n"):
        q = re.match(r"  (.+), +([\d.]+) per Mpc: [\d.]+ \| [\d.]+ \([\d.]+\), [\d.]+ \| ([\d.]+) \(", l)
        if q and "%g|0.5" % float(q[2]) in M[f]["S"]: sky.setdefault(q[1], []).append((math.hypot(float(q[3]), M[f]["S"]["%g|0.5" % float(q[2])]), float(q[2])))
    O["pairs"][f] = {k: min(v) for k, v in sky.items()}; [P("  %s, %s: %.2f (%.2f; %.2f) at %g per Mpc" % (f, k, min(v)[0], nsig(min(v)[0], 6), nsig(min(v)[0], 5), min(v)[1])) for k, v in sky.items()]
P("\nwithout pairs, the least of the five tests: in squares (plain errors, five numbers; stiffness and switch paid for, three)")
for f in FT:
    for w, n in (("all", "every pass of the Bullet"), ("near", "starts up to 300 kpc off"), ("start", "with the start speed, one number more")): x = A["S|%s|%s|main" % (f, w)]["x"]; k = 6 if w == "start" else 5; O["paid"]["%s|%s" % (f, w)] = (x, nsig(x, k), nsig(x, k - 2)); P("  %s, %s: %.2f (%.2f; %.2f)" % (f, n, *O["paid"]["%s|%s" % (f, w)]))
json.dump(O, open(H + "/addendum2_pairs.json", "w"), indent=0); P("CLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_pairs.out", "w").write("\n".join(L) + "\n")
