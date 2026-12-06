# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA3 D3 (POST HOC, reporting only): oracle bound on X-COP (H4: |mean| <= 0.05 and rms <= 0.10) over every layout of
QX28's two phases. Exhaustive: 2^35 is too many, but the rms and mean are sums over points, so the minimum rms subject
to |mean| <= 0.05 is found exactly by enumerating per-host layouts (2^5 each, 7 hosts) with a dynamic programme on the
sum of d (binned to 1e-4). kappa = 1/2 and 5.41 FITTED; footings never pooled.
    nice -n 17 python3 pa3_oracle.py -> pa3_oracle.out / .json"""
import os, sys, json, itertools, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pa3
OUT = []
def P_(s=""): print(s, flush=True); OUT.append(str(s))
P_(pa3.BANNER); RES = dict(banner=pa3.BANNER, lane="PA3", part="D3 oracle", per_foot={})
for f in pa3.FEET:
    P = pa3.build(f); X = [p for p in P if p["cls"] == "X"]; hosts = sorted({p["host"] for p in X})
    n = len(X); best1 = [min(p["d_c"], p["d_n"], key=abs) for p in X]
    m1 = float(np.mean(best1)); r1 = float(np.sqrt(np.mean(np.square(best1))))
    # per-host options: (sum d, sum d^2)
    opts = []
    for h in hosts:
        ps = [p for p in X if p["host"] == h]; o = []
        for lay in itertools.product((0, 1), repeat=len(ps)):
            d = [p["d_c"] if c else p["d_n"] for p, c in zip(ps, lay)]; o.append((sum(d), sum(x * x for x in d)))
        opts.append(o)
    # DP: key = round(sum d / 1e-4) -> min sum d^2
    st = {0: 0.0}
    for o in opts:
        nx = {}
        for k, v in st.items():
            for s1, s2 in o:
                kk = k + int(round(s1 / 1e-4)); vv = v + s2
                if vv < nx.get(kk, 1e300): nx[kk] = vv
        st = nx
    feas = [(k * 1e-4 / n, math.sqrt(v / n)) for k, v in st.items() if abs(k * 1e-4 / n) <= 0.05]
    bm, br = min(feas, key=lambda t: t[1])
    unc = min(((k * 1e-4 / n, math.sqrt(v / n)) for k, v in st.items()), key=lambda t: t[1])
    RES["per_foot"][f] = dict(per_point_best=dict(mean=m1, rms=r1), constrained_best=dict(mean=bm, rms=br), unconstrained_best=dict(mean=unc[0], rms=unc[1]),
                              H4_reachable=bool(br <= 0.10))
    P_(f"[{f}] X-COP oracle: per-point closer phase: mean {m1:+.3f} rms {r1:.3f}; best of all layouts with |mean| <= 0.05: mean {bm:+.3f} rms {br:.3f}; "
       f"lowest rms of any layout {unc[1]:.3f} (mean {unc[0]:+.3f}) -> H4 reachable by some layout: {br <= 0.10}")
json.dump(RES, open(os.path.join(HERE, "pa3_oracle.json"), "w"), indent=1)
open(os.path.join(HERE, "pa3_oracle.out"), "w").write("\n".join(OUT) + "\n")
