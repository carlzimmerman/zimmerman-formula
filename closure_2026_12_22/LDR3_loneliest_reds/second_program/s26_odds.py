"""Step 26 (final look, after the word): how unusual is the smallest lead found, in a world that follows the law, and in worlds that follow each relation? Invented lines from the judge's own errors (800 per world); no fit."""
import sys
sys.argv = ["s26"]
import s21_final as F
from s21_final import *
P = Log("s26_odds")
F.P = W.P = lambda *a: None
L = F.lines()
M = F.load("main")
W.MAIN = M
F.P = W.P = P
N = "BCDE"
rng = np.random.default_rng(26)
for ft in FEET:
    S = F.big(M, ft, "main", N)
    y = np.concatenate([M["%s_%s_p" % (n, ft)] for n in N])
    v0 = verdict(y, S, L, ft, N)
    m0 = min(v0["lead"].values())
    A, B = np.tile([1., 0.], 4), np.tile([0., 1.], 4)
    T_ = np.linalg.cholesky(S + .04*np.outer(B, B))
    for t, mu in [("the law, level %.2f" % np.exp(v0["a"]), v0["a"]*A)] + [(k + (" 0 dex" if v == "n0" else " 0.1 dex"), np.concatenate([L[(n, ft, v)] + SH[k][v] for n in N])) for k in ("Zhang2022", "Bilicki2021") for v in ("n0", "n1")]:
        q, w = [], {}
        for _ in range(800):
            lv = 0. if t[:7] == "the law" else rng.normal()*.40*A
            r = verdict(mu + lv + T_ @ rng.normal(size=8), S, L, ft, N)
            q.append(min(r["lead"].values()))
            w[r["w"]] = w.get(r["w"], 0) + 1/8.
        q = np.array(q)
        P("%-9s world %-24s: smallest lead %+.1f (16 to 84 per cent: %+.1f to %+.1f); as low as the real %+.1f or lower in %.1f per cent; words:" % (ft, t, np.median(q), *np.percentile(q, [16, 84]), m0, 100*np.mean(q <= m0)), ", ".join("%s %.0f" % (a, b) for a, b in sorted(w.items(), key=lambda z: -z[1])))
