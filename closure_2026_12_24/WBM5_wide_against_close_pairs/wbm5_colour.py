#!/usr/bin/env python3
"""WBM5, afterwards, no vote: is the step between matching with and without colours larger than chance? The same made-up Newton skies read both ways.
  python3 -B wbm5_colour.py SHARED OUT     Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import numpy as np
from wbm5_read import Lane, FOOTS, logs, quant
from wbm5_match import props, group, A0
K = Lane(*sys.argv[1:3]); N = 128
for f in FOOTS:
    for nm, kw in (("without colours", dict(use=[0, 1, 4, 5, 6])), ("two magnitudes and distance only", dict(use=[0, 1, 4])), ("no matching", None)):
        r, s, top, bot = [], [], [], []
        for z in "UR":
            p = props(K.Z, z); y = p["gN"] / A0[f]; a, b = np.flatnonzero(y < 1), np.flatnonzero(y > 4); g0 = K.g[z, f, "main"]
            g = dict(ni=a, nw=np.ones(len(a)), di=b, dw=np.ones(len(b))) if kw is None else group(p, a, 1.0, y > 4, z, **kw); v, S = K.speeds(z), K.sky("main", z, "N")[:N].astype(float)
            q = lambda x, h, i, w: np.log(quant(np.atleast_2d(x)[:, h[i]], h[w], [.5]))[:, 0]
            r.append((logs(v, g0) - logs(v, g))[0, 4]); s.append((logs(S, g0) - logs(S, g))[:, 4])
            for t, i, w in ((top, "ni", "nw"), (bot, "di", "dw")):
                e = q(S, g0, i, w) - q(S, g, i, w); t.append("%+.3f (skies %+.3f +- %.3f)" % ((q(v, g0, i, w) - q(v, g, i, w))[0], e.mean(), e.std(ddof=1)))
        w = np.array([1 / x.var(ddof=1) for x in s]); w /= w.sum(); J = w[0] * s[0] + w[1] * s[1]; d = w @ r
        print("%-9s frozen minus %-33s ln ratio %+.4f, Newton skies %+.4f +- %.4f: %.1f errors; near %+.1f, far %+.1f" % (f, nm, d, J.mean(), J.std(ddof=1), (d - J.mean()) / J.std(ddof=1), *[(a - b.mean()) / b.std(ddof=1) for a, b in zip(r, s)]))
        print("          weak pairs near, far:", *top, "  strong partners near, far:", *bot, flush=True)
