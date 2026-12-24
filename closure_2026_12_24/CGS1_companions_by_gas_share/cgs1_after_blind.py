"""CGS1, after the blind program, not frozen: its three worries looked at with this program. python3 -W ignore -B cgs1_after_blind.py -> cgs1_after_blind.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1 import *; import cgs1_simba as SB; from cgs1_simba import sky, load, level, nfw
s = Sky(); H = s.H; N = neighbours(); rg = np.random.default_rng(8); nh = len(s.u); W = [np.bincount(rg.integers(0, nh, nh), minlength=nh)[s.inv] + 1e-9 for _ in range(100)]
g = np.isfinite(N["lm"]) & (N["lm"] > 9); t = cKDTree(N["u"][g]); nc, nm, U = N["cz"][g], N["lm"][g], N["u"][g]; u = xyz(H["ra"], H["dec"])[s.u]; D = H["Dm"][s.u]; near = np.full(nh, 9e9); near2 = near.copy()
for a, p in enumerate(t.query_ball_point(u, 2 * np.sin(np.minimum(3. / D, .6) / 2))):
    p = np.array(p, int); k = s.u[a]; R = arc(u[a][None], U[p]) * D[a] * 1e3 / 206264.8; q = (abs(nc[p] - H["cz"][k]) < 1000) & (R > 450) & (nm[p] > H["mb"][k] - .5)
    if q.any(): near[a] = R[q].min()
P("1 the nearest galaxy that would spoil the lone cut (star mass above the host's ordinary mass less 0.5 dex, within 1,000 km/s): all in one sample, b by its distance"); x_ = H["x"][s.u]
for a, b in ((0, 700), (700, 1000), (1000, 1500), (1500, 3000), (3000, 1e10), (700, 1e10), (1000, 1e10), (1500, 1e10)):
    h = (near >= a) & (near < b); k = h[s.inv]; v = s.b(sub=k); e = np.std([s.b(sub=k, w=w) for w in W]); P("  %5.0f to %s kpc: hosts %5d companions %5d  gas share in the mean %+.3f  b %+.3f +- %.3f" % (a, "%5.0f" % b if b < 1e9 else "  any", h.sum(), k.sum(), x_[h].mean(), v, e))
ln = np.log10(np.clip(near, 450, 3000) / 1000); X = np.c_[s.steps, ln[s.inv], s.x]; v = s.b(X=X); e = np.std([s.b(X=X, w=w) for w in W]); P("  with a slope on that distance in the fit: b %+.3f +- %.3f (speed on log distance %+.3f)" % (v, e, fitx(s.dv, s.s0, X, s.ce, s.W)[-2]))
P("2 the reading line again, Simba's sky, other seeds and other star-mass errors: read = share x true + shift"); z = load(); n = len(z["ms"]); mt, gt = z["ms"], z["hi"] + HE; r0 = int(np.argmin(abs(RR - 150))); real = np.sqrt(nfw(10 ** z["m200"])[:, r0] + G * (10 ** mt + 10 ** gt) / RR[r0])
for es, eg in ((0., 0.), (.12, .06), (.16, .06)):
    T = []
    for m, kw in (("law", {}), ("lensing", {}), ("moster", {}), ("behroozi", {}), ("calm", dict(eta=2.)), ("calm", dict(eta=7.))):
        o = []
        for sd in range(20, 24): want = np.sqrt(v2(m, mt, gt, **kw)[:, r0]) * 10 ** (.10 * rg.normal(size=n)); h, q = sky(z, eg=eg, es=es, seed=sd, plant=want / real); x = level(h); i = q["i"]; o.append((lsq(L10(want)[h["row"][i]], x[i], h["mb"][i]), SB.read(h, q, x)[0], lsq(.5 * L10(v2("law", h["ms"][i], h["mg"][i])[:, r0]), x[i], h["mb"][i])))
        T.append(np.mean(o, 0))
    T = np.array(T); c = np.polyfit(T[:, 0], T[:, 1], 1); c2 = np.polyfit(T[:, 0], T[:, 1] + T[:, 2], 1); P("  star error %.2f, gas error %.2f: share %.2f, shift %+.3f; with the slope of log s0 added as on the sky: share %.2f, shift %+.3f; law planted: true %+.3f read %+.3f" % (es, eg, *c, *c2, T[0, 0], T[0, 1]))
P("3 star masses wrong by an amount that goes with gas share: law alone, stars times 10^(-k x); what k gives the slope read"); b0, e0 = s.b(), .0166
for k in (0., .1, .2, .3, .4, .5):
    lo = lsq(np.concatenate([logsig({**H, "ms": H["ms"] - k * H["x"]}, s.Q, "law", s.K)]), s.x, s.mb); P("  k %.1f (gas-rich third's stars %.2f dex lighter against the gas-poor's): true %+.3f, read %+.3f, miss of the sky %+.1f" % (k, k * (np.mean(s.x[s.x > np.percentile(s.x, 67)]) - np.mean(s.x[s.x < np.percentile(s.x, 33)])), lo, PL["share"] * lo + PL["shift"], (b0 - PL["share"] * lo - PL["shift"]) / math.hypot(e0, .013)))
save("cgs1_after_blind")
