"""CSL1, after the fact, no word: one overall level in place of four steps, and what the errors are made of. python3 -W ignore -B csl1_after.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = ["x", "none"]
from csl1_grade import *
R = json.load(open(os.path.join(ME, "csl1_word.json"))); rd, st = np.array(R["read"]), np.array(R["stat"]); FCS = forecasts_(); lf, ls = left(); one = np.ones(4)
P("AFTER THE FACT, no word. One overall level (best mean of the four steps by each model's own error matrix), and the lean of the level with mass (steps 3, 4 less steps 1, 2), in errors")
for ft in FT:
    for n, v in FCS[ft].items():
        if n == "grid": continue
        law = n == "law"; m, C, J = fore(np.array(v["t"]) + (0 if law else lf)); C = C + np.diag(st ** 2) + J[:, None] * (np.array(v["C"]) + (0 if law else np.diag(ls ** 2))) * J; d = rd - m; q = np.linalg.solve(C, one); l = np.array([-.5, -.5, .5, .5]); P("%-9s %-9s overall %+.3f +- %.3f dex, %+.1f errors; plain mean %+.1f errors; lean %+.1f errors" % (ft, n, d @ q / q.sum(), q.sum() ** -.5, d @ q / math.sqrt(q.sum()), d.mean() / math.sqrt(C.mean()), l @ d / math.sqrt(l @ C @ l)))
P("the sky's own counting errors alone (dex): %s; whole error of the law's read level: %s" % (" ".join("%.3f" % q for q in st), " ".join("%.3f" % q for q in np.sqrt(np.diag(fore(np.zeros(4))[1])))))
g = np.array(FCS["canonical"]["grid"]); P("slope with gas share as read, canonical, growth 0.7, lam 0, and its share of the way from the law (+0.016) to -0.059:"); P("   " + "; ".join("eta %g: %+.3f, %.0f per cent" % (q[1], .91 * q[7] + .012, 100 * (.016 - .91 * q[7] - .012) / .075) for q in g if q[0] == .7 and q[2] == 0 and q[1] in (0, 1, 2, 4, 6.5, 8, 12, 16, 20))); P("   the seen gap itself is uncertain by %.0f per cent" % (100 * math.hypot(.017, .014) / .075)); out("csl1_after", {})
