"""OCL1: reach of the side check with line-of-sight speeds. Real stars, errors, masses and sizes; made-up speeds: Newton or the law, doubles by another recipe, 0.25 km/s of star-to-star offsets (moving surfaces, redshift). Prints no real speed. -> ocl1_mock_los.out"""
from ocl1_lib import *
C, m = table(), members(); _, U = pick(m, C); k, W = los_stars(m, C, U); M, R, N = C["MassJ"][W], C["r50Jpc"][W], C["NJ"][W]; n_, l_ = np.log10(spread(M, R)), np.log10(spread(M, R, A0["canonical"])); say("clusters with 4 or more such stars:", len(W), "stars", int((k & np.isin(m["c"], W)).sum()), "| small clusters", int((N <= 250).sum()), "stars", int((k & np.isin(m["c"], W[N <= 250])).sum()))
for kind in ("Newton", "law"):
    for seed in (0, 1, 2):
        g = np.random.default_rng(seed); b = doubles_los(seed=66 + seed, share=.5, med=4.8, wid=2.3, m1=1.1); G = []
        for i, c in enumerate(W): e = m["e_RV"][k & (m["c"] == c)]; n = len(e); s = 10 ** ((l_ if kind == "law" else n_)[i] + g.normal(0, .06)); G.append((g.normal(0, s, n) + (g.random(n) < .5) * b[g.integers(0, len(b), n)] + g.normal(0, .25, n) + g.normal(0, 1, n) * e, e))
        Q = Los(G, n_, l_ - n_); a, d = Q.best(); say(f"{kind:6s} seed {seed}: A {a:+.2f} +- {d:.2f}, clusters drawn again {Q.draws():.2f}")
save("ocl1_mock_los.out")
