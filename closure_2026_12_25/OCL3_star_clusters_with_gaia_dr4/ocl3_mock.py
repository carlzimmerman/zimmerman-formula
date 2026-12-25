"""OCL3: made-up clusters on the real places, errors, masses and sizes. No real motion is opened. Doubles by another recipe than the fit's, errors 1.15 times those quoted, masses wrong by 0.1 dex.
python3 -B -W ignore ocl3_mock.py <Newton|law|floor|half> <none|sharp|soft> <cut> <seed>. sharp: stars faster than cut spreads are dropped; soft: the faster the likelier dropped, kept with chance exp(-(speed/cut spreads)^2/2)"""
import sys; from ocl3_lib import *
kind, trim, cut, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]); g = np.random.default_rng(300 + seed); c, m = load(); s_, U = pick(c, m); G = dict(tuple(s_.groupby("id"))); b, sh = doubles(**OTHER); tables(doubles(**FIT)[0]); P, S, B = [], [], []
def mo(s, e): n = len(e); z = g.random(n) < sh; o = g.integers(0, len(b), n); return g.normal(0, s, (2, n)) + z * np.stack([b[o], b[g.permutation(o)]]) + g.normal(0, 1, (2, n)) * 1.15 * e
for r in U.itertuples():
    q = G[r.id]; n = len(q); M = r.M * 10 ** g.normal(0, .1); sn, sl = spread(M, r.R)[0], spread(M, r.R, A0["canonical"])[0]; s = dict(Newton=sn, law=sl, floor=np.hypot(sn, .25), half=np.sqrt(sn * sl))[kind] * 10 ** g.normal(0, .05)
    a, d = np.radians(q.ra.values), np.radians(q.dec.values); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); t = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1); V = g.normal(0, 22, 3); D = r.distance_50; f = K * D / 1e3; dep = 1 + g.normal(0, r.R, n) / D; e = q.e.values; w = mo(s, e)
    for _ in range(400 if trim != "none" else 0):
        v = np.hypot(*w); bad = (v > cut * s) if trim == "sharp" else (np.zeros(n, bool) if _ else np.ones(n, bool))
        if trim == "soft":
            left = np.ones(n, bool)
            while left.any(): w[:, left] = mo(s, e[left]); left[left] = g.random(left.sum()) > np.exp(-.5 * (np.hypot(*w[:, left]) / (cut * s)) ** 2)
            break
        if not bad.any(): break
        w[:, bad] = mo(s, e[bad])
    vx, vl, ex, el, _ = across(q.ra.values, q.dec.values, ((p @ V) / dep + w[0]) / f, ((t @ V) / dep + w[1]) / f, q.pmra_error.values, q.pmdec_error.values, q.pmra_pmdec_corr.values, D); l, _ = like(vx, ex); P.append(marg(l)); x, dx = best(P[-1]); S.append((x, dx)); y = abs(vx) < WIN; B.append((vx[y], ex[y], np.full(y.sum(), 10 ** x)))
S = np.array(S); N, W = np.log10(spread(U.M, U.R)), np.log10(spread(U.M, U.R, A0["canonical"])); out = []
for lab, u in (("FRESH small", ~U.seen & (U.NJ <= 250)), ("seen small", U.seen & (U.NJ <= 250))):
    I = np.flatnonzero(u.values); Q = Many([P[i] for i in I]); q = Q.fit(N[I], [(W - N)[I]]); z = [0 * N[I] + 1, np.log10(U.M.values[I]) - 2.4, np.log10(U.R.values[I]) - .5, np.log10(U.distance_50.values[I] / 1000)]; r = Q.fit(0 * N[I], z, c0=[-.5, .3, -.2, 0.])
    dr = Q.draws(N[I], [(W - N)[I]], q, 12)[0] if seed == 1 else np.nan; out.append(f"{lab} {len(I)}: A {q[0]:+.3f} +- {dr:.3f}, slopes mass {r[1]:+.2f} size {r[2]:+.2f} distance {r[3]:+.2f}, shape {shape(*[np.concatenate([B[i][j] for i in I]) for j in range(3)]):.2f}")
print(f"{kind:6s} {trim:5s} {cut:3.1f} seed {seed} | " + " | ".join(out), flush=True)
