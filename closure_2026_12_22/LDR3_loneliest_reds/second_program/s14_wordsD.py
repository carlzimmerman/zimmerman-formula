"""Step 14 (addendum A1): B, C and D together. Same judge as step 10. Also: joint words with the halos' line after reweighting to the real companion numbers (step 13)."""
import sys
sys.argv = ["s14"]
import s10_words as W
import s9_real as R
from lib import *
P = W.P = Log("s14_wordsD")
L = W.seeds()
for v, S in (("n0", ("n0", "s0a", "s0b")), ("n1", ("n1", "s1a", "s1b")), ("n2", ("n2",))):
    for ft in FEET:
        x = np.array([R.sim("D", ft, {}, k) for k in S])
        L[("D", ft, v)] = x.mean(0)
        P("simulated line %s D %-9s: level %.2f, slope %+.2f (spread over %d draws %.2f)" % (v, ft, np.exp(x[:, 0].mean()), x[:, 1].mean(), len(x), x[:, 1].std()))
M = W.load("main")
W.MAIN = M
for ft in FEET:
    m, b, p = W.mockerr("D", ft).std(0), M["D_%s_bt" % ft].std(0), M["D_%s_p" % ft]
    P("D %-9s: level %.2f, a %+.3f +- %.3f (skies %.3f, redrawn %.3f), b %+.2f +- %.2f (skies %.2f, redrawn %.2f)" % (ft, np.exp(p[0]), p[0], max(m[0], b[0]), m[0], b[0], p[1], max(m[1], b[1]), m[1], b[1]))
for ft in FEET:
    W.judge(M, ft, "main", "BCD", lines=L)
    W.judge(M, ft, "main", "D", lines=L)
    W.judge(M, ft, "main", "BD", lines=L)
    W.judge(M, ft, "main, wide", "BCD", lines=L, slope=.35, lev=.25)
P("the line above: the simulated line known to 0.35 in slope and 25 per cent in level (its spread over draws and number profiles), not 0.20 and 15")
P("rows: B, C, D together")
for row in ("paironce", "r30_200", "r75_300", "gas0", "no103", "onepower", "v1000", "p95", "p50"):
    q = W.load(row)
    for ft in FEET:
        w = [1.86, 1.79][ft == "alt"]
        rg = (1., 1.05*(w + .95)/(w + .05)) if row == "gas0" else (.65, 1.05)
        if all("%s_%s_p" % (n, ft) in q for n in "BCD"):
            P("   %-9s %-9s D: level %.2f, b %+.2f +- %.2f" % (row, ft, np.exp(q["D_%s_p" % ft][0]), q["D_%s_p" % ft][1], q["D_%s_bt" % ft].std(0)[1]) + (" | B: level %.2f, b %+.2f +- %.2f" % (np.exp(q["B_%s_p" % ft][0]), q["B_%s_p" % ft][1], q["B_%s_bt" % ft].std(0)[1])))
            W.judge(q, ft, row, "BCD", rng=rg)
            if row == "no103":
                W.judge(q, ft, row, "BC")
for row in ("err10", "err35", "hostsA", "hostsB"):
    q = dict(M)
    q.update({k: v for k, v in W.load(row).items() if k.startswith("D_")})
    for ft in FEET:
        P("   %-9s %-9s D: level %.2f, b %+.2f +- %.2f" % (row, ft, np.exp(q["D_%s_p" % ft][0]), q["D_%s_p" % ft][1], q["D_%s_bt" % ft].std(0)[1]))
        W.judge(q, ft, row, "BCD", lines=L)
P("halos' line of B and C after their halos are reweighted to the real companion numbers (step 13); D takes B's change")
for how in "bs":
    N = dict(L)
    ok = True
    for v in ("n0", "n1"):
        f = os.path.join(CACHE, "rich_%s.npz" % v)
        if not os.path.exists(f):
            ok = False
            continue
        r = np.load(f)
        for ft in FEET:
            for n in "BC":
                N[(n, ft, v)] = r["line_%s_%s_%s" % (n, ft, how)]
            N[("D", ft, v)] = L[("D", ft, v)] + N[("B", ft, v)] - np.load(os.path.join(CACHE, "simline_%s.npz" % v))["B_" + ft][:2]
    for ft in FEET:
        for names in ("BC", "BCD"):
            W.judge(M, ft, "rw_" + ("bins" if how == "b" else "smooth"), names, lines={k: v for k, v in N.items() if k[2] != "n2"})
