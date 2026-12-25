"""OCL1: made-up clusters. Real star places, errors, masses, sizes; made-up motions: Newton or the law, doubles by ANOTHER recipe than the fit's, errors 1.15 times those quoted, masses wrong by 0.1 dex, trimming of fast members.
python3 ocl1_mock.py <kind> <cut> <seed>   kind Newton | law | floor (Newton + 0.2 km/s of other motion); cut = trimming radius on the sky plane in units of the true spread, 0 = none"""
import sys; from ocl1_lib import *
kind, cut, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); ft = "canonical"; g = np.random.default_rng(100 + seed)
C, m = table(), members(); k, U = pick(m, C); b, sh = doubles(500., seed=77, share=.5, med=4.8, wid=2.3, steep=4., m1=.7); P, S, B = [], [], []
def motions(s, e):
    n = len(e); z = g.random(n) < sh; o = g.integers(0, len(b), n); return g.normal(0, s, (2, n)) + z * np.stack([b[o], b[g.permutation(o)]]) + g.normal(0, 1, (2, n)) * 1.15 * e
for i in U:
    j = np.flatnonzero(k & (m["c"] == i)); n = len(j); M, R, D = C["MassJ"][i], C["r50Jpc"][i], C["dist50"][i]; s = spread(M * 10 ** g.normal(0, .1), R, A0[ft] if kind == "law" else None)[0]; s = np.hypot(s, .2) if kind == "floor" else s; s *= 10 ** g.normal(0, .05)
    V = g.normal(0, 22, 3); a, d = np.radians(m["RA_ICRS"][j]), np.radians(m["DE_ICRS"][j]); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1); f = K * D / 1e3; dep = 1 + g.normal(0, R, n) / D
    e = f * np.hypot(m["e_pmRA"][j], m["e_pmDE"][j]) / 2 ** .5; w = motions(s, e)
    for _ in range(400 if cut else 0):
        bad = np.hypot(*w) > cut * s
        if not bad.any(): break
        w[:, bad] = motions(s, e[bad])
    vx, vl, ex, el, _ = across(m["RA_ICRS"][j], m["DE_ICRS"][j], ((p @ V) / dep + w[0]) / f, ((q @ V) / dep + w[1]) / f, m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], D)
    l, _ = like(vx, ex); P.append(marg(l)); x, dx = best(P[-1]); S.append((x, dx, np.log10(s))); y = abs(vx) < WIN; B.append((vx[y], ex[y], np.full(y.sum(), 10 ** x)))
S = np.array(S); M, R, N = C["MassJ"][U], C["r50Jpc"][U], C["NJ"][U]; n_, l_ = np.log10(spread(M, R)), np.log10(spread(M, R, A0[ft])); sm = N <= 250; o = []
for lab, u in (("small", sm), ("all", N > 0)):
    Q = Many([P[i] for i in np.flatnonzero(u)]); q = Q.fit(n_[u], [(l_ - n_)[u]]); r = Q.fit(0 * n_[u], [0 * n_[u] + 1, np.log10(M[u]) - 2.4, np.log10(R[u]) - .5], c0=[-.5, .3, -.2]); o.append(f"{lab} A {q[0]:+.3f} own scatter {np.exp(q[1]):.3f} | slopes with mass {r[1]:+.2f}, size {r[2]:+.2f}")
sl = (S[:, 0] + 3 * S[:, 1] < l_)[sm].mean(); fa = (S[:, 0] - 3 * S[:, 1] > n_)[sm].mean(); I = np.flatnonzero(sm); bx = shape(*[np.concatenate([B[i][c] for i in I]) for c in range(3)])
print(f"{kind:6s} cut {cut:3.1f} seed {seed}: clusters {len(U)}, small {sm.sum()} | speed back over put in (log, middle) {np.median(S[:, 0] - S[:, 2]):+.3f}, spread {np.std((S[:, 0] - S[:, 2])):.3f} | " + " | ".join(o) + f" | shape {bx:.2f} | too slow for the law {sl:.2f}, too fast for Newton {fa:.2f}", flush=True)
