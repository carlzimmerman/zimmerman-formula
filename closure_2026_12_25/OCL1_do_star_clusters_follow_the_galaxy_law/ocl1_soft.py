"""OCL1, after the reading: could a SOFT loss of fast stars hide the law? Made-up law clusters whose stars are kept with chance exp(-(v/kS)^2/2), v the true speed on the sky (doubles in), S the law's spread.
Put beside the real reading: A, share of doubles, shape, own scatter, slopes with mass and size. python3 -B -W ignore ocl1_soft.py <k> <seed> <doubles share>  (k = 0: the real stars)"""
import sys, ocl1_lib as L; from ocl1_lib import *
k_, sd, fd = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); C, m = table(), members(); g = np.random.default_rng(300 + sd); s = spread(np.nan_to_num(C["MassJ"], nan=1.), np.nan_to_num(C["r50Jpc"], nan=1.), A0["canonical"])
if k_:
    n = len(m["c"]); b, sh = doubles(500., seed=78, share=fd, med=4.8, wid=2.3, steep=4., m1=.7); S = s[m["c"]]; f = K * C["dist50"][m["c"]] / 1e3; z, o = g.random(n) < sh, g.integers(0, len(b), n); w = g.normal(0, 1, (2, n)) * S + z * np.stack([b[o], b[g.permutation(o)]]); keep = g.random(n) < np.exp(-(w[0] ** 2 + w[1] ** 2) / 2 / (k_ * S) ** 2)
    # as many stars as the real lists hold: draw again, for each star dropped, until kept
    for _ in range(60):
        i = np.flatnonzero(~keep)
        if not len(i): break
        z2, o2 = g.random(len(i)) < sh, g.integers(0, len(b), len(i)); w[:, i] = g.normal(0, 1, (2, len(i))) * S[i] + z2 * np.stack([b[o2], b[g.permutation(o2)]]); keep[i] = g.random(len(i)) < np.exp(-(w[0, i] ** 2 + w[1, i] ** 2) / 2 / (k_ * S[i]) ** 2)
    m = dict(m); vz = g.normal(0, 22, (len(s), 2)); m["pmRA"], m["pmDE"] = [(vz[m["c"], j] + w[j]) / f + 1.1 * m[e] * g.normal(0, 1, n) for j, e in ((0, "e_pmRA"), (1, "e_pmDE"))]
kk, U = pick(m, C); o = []
for i in U: j = np.flatnonzero(kk & (m["c"] == i)); vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); o.append((vx, ex))
I = np.flatnonzero((C["NJ"][U] <= 250) & np.array([(abs(q[0]) < WIN).sum() >= 20 for q in o])); M, R = C["MassJ"][U][I], C["r50Jpc"][U][I]; LL = [like(*o[i])[0] for i in I]; P = [marg(l) for l in LL]; Q = Many(P); N, W = np.log10(spread(M, R)), np.log10(spread(M, R, A0["canonical"])); q = Q.fit(N, [W - N]); B = np.array([best(p) for p in P])
fs = np.median([(np.exp(l - l.max()).sum(0) * FG).sum() / np.exp(l - l.max()).sum() for l in LL]); vs = [(o[i][0][abs(o[i][0]) < WIN], o[i][1][abs(o[i][0]) < WIN], 10 ** b[0]) for i, b in zip(I, B)]; sh_ = shape(np.concatenate([v[0] for v in vs]), np.concatenate([v[1] for v in vs]), np.concatenate([np.full(len(v[0]), v[2]) for v in vs]), 1.1)
sl = Q.fit(0 * N, [0 * N + 1, np.log10(M) - 2.4, np.log10(R) - .5], c0=[-.5, .3, -.2]); say(f"{'real stars' if not k_ else f'law, soft cut {k_:.1f}, doubles {fd:.1f}, seed {sd}':42s} A {q[0]:+.2f}  own scatter {np.exp(q[1]):.2f}  doubles asked for {fs:.2f}  shape {sh_:.2f}  slope with mass {sl[1]:+.2f}, with size {sl[2]:+.2f}")
