"""SUP1 forecast 2 (FROZEN_CRITERIA.md section 5): the same pairs and singles in UniverseMachine on Bolshoi-Planck, halos added up. -> sim.npz, sup1_sim.out"""
import os, sys, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ.setdefault("MGP1_SCRATCH", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "sup1"))
import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "MGP1_many_galaxy_pairs")); import mgp1_lib as G; from scipy.spatial import cKDTree; from sup1_catalog import flat, match
W = os.path.join(HERE, "..", "..", "_external_data", "sup1"); ED = np.array([100, 160, 250, 400, 630, 1000.]); RC = np.sqrt(ED[1:] * ED[:-1]); T0 = time.time(); L_ = []; B, K2, HZ = G.BOX, G.K2, G.HZ
def P(s): print(s, flush=True); L_.append(s)
def signfw(x): x = np.maximum(x, 1e-4); y = np.where(np.abs(x - 1) < 1e-4, 1.0001, x); s = np.sqrt(np.abs(y * y - 1)); return (1 - np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s) / (y * y - 1)
LR = np.geomspace(4, 1300, 48); PH = (np.arange(20) + .5) * np.pi / 20
def dsig(M, Rv, s):
    """NFW, offset s kpc from the axis: ring-averaged excess surface density at RC, Msun/pc^2"""
    c = 9 * (M / 1e12) ** -.1; rs = Rv / c; A = M / (2 * np.pi * rs ** 2 * (np.log1p(c) - c / (1 + c))); out = np.zeros((len(M), len(RC)))
    for a in range(0, len(M), 4000):
        k = slice(a, a + 4000); r = np.sqrt(LR[None, :, None] ** 2 + s[k, None, None] ** 2 - 2 * LR[None, :, None] * s[k, None, None] * np.cos(PH)); S = (signfw(r / rs[k, None, None]).mean(2)) * A[k, None]; f = S * LR ** 2; dl = np.diff(np.log(LR)); C = np.concatenate([S[:, :1] * LR[0] ** 2 / 2, S[:, :1] * LR[0] ** 2 / 2 + np.cumsum(.5 * (f[:, 1:] + f[:, :-1]) * dl, 1)], 1); D = 2 * C / LR ** 2 - S
        for i, x in enumerate(RC): j = np.searchsorted(LR, x) - 1; w = np.log(x / LR[j]) / np.log(LR[j + 1] / LR[j]); out[k, i] = (1 - w) * D[:, j] + w * D[:, j + 1]
    return out / 1e6
g = G.simbase(); lm = g["lm"].astype(float); X3 = g["P"] % B; M, Rv = g["M"].astype(float), g["Rv"].astype(float); red = g["ssfr"] < -11; n = len(lm); P(f"{n:,} galaxies, {time.time() - T0:.0f} s"); host = np.arange(n); cen = np.flatnonzero(g["cen"]); sat = np.flatnonzero(~g["cen"]); hv = cen[M[cen] > 10 ** 11.8]; TH = cKDTree(X3[hv], boxsize=B)
dd, jj = TH.query(X3[sat], k=8, distance_upper_bound=2500 / K2); j2 = np.where(jj < len(hv), jj, 0); f = np.where(jj < len(hv), dd * K2 / Rv[hv[j2]], 99.); b = f.argmin(1); good = f[np.arange(len(sat)), b] < 1.5; host[sat[good]] = hv[j2[np.arange(len(sat)), b]][good]; P(f"satellites with a host found {good.mean():.3f}")
rng = np.random.default_rng(3); R = {k: [] for k in ("d", "dl", "ax", "l1", "l2", "pair", "sum", "same", "bothred", "dv")}
for ax in range(3):
    e = [0, 1, 2]; e.remove(ax); X = X3[:, e]; vz = (X3[:, ax] + g["V"][:, ax] / (HZ * K2)) % B + rng.normal(0, 11, n) / (HZ * K2); vz %= B; kz = (1000. / K2) / (1000. / (HZ * K2)); Lz = B * kz; Q = np.c_[X, np.minimum(vz * kz, Lz * (1 - 1e-9))]; ms = rng.random(n) < .804; big = np.flatnonzero(ms & (lm >= 10.5) & (lm < 11.4)); S = np.flatnonzero(lm >= 10.1); wrap = lambda x: x - B * np.round(x / B)
    a, m = flat(cKDTree(Q[S], boxsize=[B, B, Lz]).query_ball_point(Q[big], 1000 / K2 * 1.42, workers=2)); gg, h = big[a], S[m]; dist = np.hypot(*wrap(X[h] - X[gg]).T) * K2; dv = np.abs(wrap(vz[h] - vz[gg])) * HZ * K2; un = ~ms[h] & (dist < 300) & (lm[h] > lm[gg] - .2); bad = np.zeros(n, bool); bad[gg[un]] = True
    k = (gg != h) & ms[h] & (dist < 1000) & (dv < 1000) & (lm[h] > lm[gg] - .4); gg, h, dist, dv = gg[k], h[k], dist[k], dv[k]; cnt = np.bincount(gg, minlength=n); one = np.full(n, -1); w1 = cnt[gg] == 1; one[gg[w1]] = h[w1]; ok = np.zeros(n, bool); ok[big] = True; ok &= ~bad; sing = big[(cnt[big] == 0) & ~bad[big]]; k = w1 & (gg < h) & (one[h] == gg) & ok[gg] & ok[h] & (dist >= 20) & (dist < 300) & (dv < 500); A, C, d, v = gg[k], h[k], dist[k], dv[k]
    F = np.concatenate([match(lm[x], np.zeros(len(x)), red[x], lm[sing], np.zeros(len(sing)), red[sing], 5, rng) for x in (A, C)], 1); k = (F >= 0).all(1); A, C, d, v, F = A[k], C[k], d[k], v[k], F[k]; mid = X[A] + wrap(X[C] - X[A]) / 2; off = lambda i, c: np.hypot(*wrap(X[i] - c).T) * K2
    hA, hC = host[A], host[C]; same = hA == hC; pr = dsig(M[hA], Rv[hA], off(hA, mid)) + dsig(M[hC], Rv[hC], off(hC, mid)) * ~same[:, None]; su = np.zeros_like(pr)
    for t in range(10): s_ = sing[F[:, t]]; th = rng.random(len(s_)) * 2 * np.pi; c = X[s_] + (d / 2 / K2)[:, None] * np.c_[np.cos(th), np.sin(th)]; su += dsig(M[host[s_]], Rv[host[s_]], off(host[s_], c)) / 5
    dl = np.abs(wrap(X3[A, ax] - X3[C, ax])) * K2
    for k_, x in zip(R, (d, dl, np.full(len(d), ax), lm[A], lm[C], pr, su, same, red[A] & red[C], v)): R[k_].append(x)
    P(f"line of sight {ax}: singles {len(sing):,}, pairs {len(d):,}, one shared halo {same.mean():.2f}; pair over sum by ring {np.round(pr.mean(0) / su.mean(0), 3)}; median host mass of singles {np.median(np.log10(M[host[sing]])):.2f} ({time.time() - T0:.0f} s)")
np.savez(os.path.join(W, "sim.npz"), RC=RC, **{k: np.concatenate(v) for k, v in R.items()}); open("sup1_sim.out", "w").write("\n".join(L_) + "\n")
