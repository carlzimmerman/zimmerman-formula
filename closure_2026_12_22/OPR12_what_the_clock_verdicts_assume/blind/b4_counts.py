"""Steps 1b and 6: orphan share per ring; number of lone pairs per candidate galaxy in DESI and in the simulated sky, with and without orphans, by the same rules."""
from b0 import *
P = Out("b4_counts.out"); z = np.load(BIG + "/gal.npz"); o = z["orph"]; g = M.simbase(); lm = g["lm"]
S = np.load(BIG + "/sim_asis_0.npz"); D = dict(np.load(BIG + "/desi_0.npz")); W = 1000.
P("rings 50-100, 100-200, 200-350, 350-500 kpc")
sh = []
for k in (0, *range(2, 13)): q = o[S[f"a{k}"]] | o[S[f"b{k}"]]; r = RING(S[f"R{k}"]); sh.append([q[r == i].mean() for i in range(4)])
P("mock sky, share of pairs with an orphan, seed 1:", " ".join(f"{x:.3f}" for x in sh[0]), "; mean of 12 seeds", " ".join(f"{x:.3f}" for x in np.mean(sh, 0)))
true = []; both = []
for k in (0, *range(2, 13)):
    a, b, R, dd = S[f"a{k}"], S[f"b{k}"], S[f"R{k}"], S[f"d{k}"]; r = RING(R); t = dd < 1000; q = o[a] | o[b]; true.append([q[t & (r == i)].mean() for i in range(4)]); both.append((o[a] & o[b]).mean())
P("the same, pairs really within 1 Mpc:", " ".join(f"{x:.3f}" for x in np.mean(true, 0)), f"; both members orphans: {np.mean(both):.4f}")
T = M.truepairs()
# identify the true pairs' galaxies again by star mass and halo mass, then check with separation
key = {}; 
for i in np.flatnonzero((lm >= 10.6) & (lm < 11.4)): key.setdefault((lm[i], np.float64(g["M"][i]), np.float64(g["Rv"][i])), []).append(i)
A, B, bad = [], [], 0
for i in range(len(T["l1"])):
    ca, cb = key[(T["l1"][i], T["M1"][i], T["Rv1"][i])], key[(T["l2"][i], T["M2"][i], T["Rv2"][i])]; best = None
    for a in ca:
        for b in cb:
            d = g["P"][b] - g["P"][a]; d = d - 250. * np.round(d / 250.); e = np.abs(d * M.K2 - T["r"][i]).max()
            if best is None or e < best[0]: best = (e, a, b)
    bad += best[0] > .5; A.append(best[1]); B.append(best[2])
A, B = np.array(A), np.array(B); v = (g["V"][B] - g["V"][A]).astype(float) + M.HZ * T["r"]; P(f"true pairs {len(A)}: galaxies identified, separations differing by more than 0.5 kpc: {bad}; largest speed difference {np.abs(v - T['v']).max():.4f} km/s")
qt = o[A] | o[B]; d3 = np.sqrt((T["r"] ** 2).sum(1)); P("true pairs, share with an orphan by true distance 0-50, 50-100, 100-200, 200-350, 350-500, 500-1000, 1000-4000 kpc:", " ".join(f"{qt[(d3 >= x) & (d3 < y)].mean():.3f} ({((d3 >= x) & (d3 < y)).sum()})" for x, y in zip((0, 50, 100, 200, 350, 500, 1000), (50, 100, 200, 350, 500, 1000, 4000)))); np.savez(BIG + "/true.npz", A=A, B=B, orph=qt)
def proj(T, idx=None, nd=6, seed=5):
    rng = np.random.default_rng(seed); out = []
    for _ in range(nd): u = rng.normal(size=T["r"].shape); u /= np.sqrt((u * u).sum(1))[:, None]; zz = (T["r"] * u).sum(1); R = np.sqrt(np.maximum((T["r"] ** 2).sum(1) - zz ** 2, 0)); vz = (T["v"] * u).sum(1); k = (R >= 50) & (R < 500) & (np.abs(vz) < 1000); out.append(np.c_[R[k], np.flatnonzero(k)])
    return np.concatenate(out)
q = proj(T); r = RING(q[:, 0]); P("true pairs seen from random sides, by ring:", " ".join(f"{qt[q[r == i, 1].astype(int)].mean():.3f}" for i in range(4)))
hs = (z["upid"][A] == z["id"][B]) | (z["upid"][B] == z["id"][A]); P(f"true pairs with an orphan where the partner is the orphan's own host: {hs[qt].mean():.3f}; inside 500 kpc {hs[qt & (d3 < 500)].mean():.3f}")
f = np.load(BIG + "/ratio.npz")["f"]; oi = np.where(o[A], A, B)[qt & (d3 < 500)]; P("those orphans: factor of FAST, 5, 50, 95 per cent: " + " ".join(f"{x:.2f}" for x in np.percentile(f[oi], [5, 50, 95])) + "; log host mass " + " ".join(f"{x:.2f}" for x in np.percentile(np.log10(z["Mh"][oi]), [5, 50, 95])) + "; m/mp " + " ".join(f"{x:.3f}" for x in np.percentile((z["m"] / z["mp"])[oi], [5, 50, 95])))
# ---- numbers of pairs per candidate
import mgp1_lib; c = mgp1_lib.R1.catalogue(); nD = (c["meas"] & (c["z"] > .02) & (c["z"] < .13) & (c["lm"] >= 10.6) & (c["lm"] < 11.4)).sum(); cand = (lm >= 10.6) & (lm < 11.4); ar = np.pi * (M.RG[1:] ** 2 - M.RG[:-1] ** 2) / 1e6
def near(R, dv, w=None, cut=500.): k = np.abs(dv) < cut; return np.bincount(RING(R[k]), None if w is None else w[k], 4) - np.bincount(RING(R[~k]), None if w is None else w[~k], 4) * cut / (1000 - cut)
rng = np.random.default_rng(7); n = len(D["R"]); d0 = near(D["R"], D["dv"]) / nD; ed = np.std([near(D["R"][i], D["dv"][i]) for i in rng.integers(0, n, (300, n))], 0) / nD
al, ou = [], []
for k in (0, *range(2, 13)):
    nS = 3 * (cand & (np.random.default_rng(max(k, 1)).random(len(lm)) < .804)).sum(); q = o[S[f"a{k}"]] | o[S[f"b{k}"]]; al.append(near(S[f"R{k}"], S[f"dv{k}"]) / nS); ou.append(near(S[f"R{k}"], S[f"dv{k}"], (~q).astype(float)) / nS)
al, ou = np.mean(al, 0), np.mean(ou, 0); es = np.sqrt(al * nS / 3 * 1.5) / (nS / 3)
P(f"DESI {n} pairs of {nD} candidates. Lone pairs per 1000 candidates, |dv| below 500 less the level of 500 to 1000 km/s:"); P("  DESI        ", " ".join(f"{1e3 * x:.2f}+-{1e3 * y:.2f}" for x, y in zip(d0, ed))); P("  sky, all    ", " ".join(f"{1e3 * x:.2f}+-{1e3 * y:.2f}" for x, y in zip(al, es))); P("  sky, no orph", " ".join(f"{1e3 * x:.2f}" for x in ou))
sh = (d0 - ou) / (al - ou); P("  share of the orphans' pairs the sky asks for:", " ".join(f"{x:.2f}+-{math.hypot(y, e) / (a - b):.2f}" for x, y, e, a, b in zip(sh, ed, es, al, ou)))
for lab, k in (("rings 1 and 2 only", slice(0, 2)), ("ring 2 only, where fibres matter less", slice(1, 2))): P(f"  {lab}: {(d0[k].sum() - ou[k].sum()) / (al[k].sum() - ou[k].sum()):.2f} +- {math.sqrt((ed[k] ** 2 + es[k] ** 2).sum()) / (al[k].sum() - ou[k].sum()):.2f}")
r34 = (d0[2:].sum() / al[2:].sum(), d0[2:].sum() / ou[2:].sum()); P(f"  outer rings, DESI over sky with / without orphans {r34[0]:.2f} / {r34[1]:.2f}; if the overall level is set there, share asked in rings 1, 2: with " + " ".join(f"{(d0[i] / r34[0] - ou[i]) / (al[i] - ou[i]):.2f}" for i in (0, 1)) + ", without " + " ".join(f"{(d0[i] / r34[1] - ou[i]) / (al[i] - ou[i]):.2f}" for i in (0, 1)))
P("  first ring by redshift (fibre losses grow with redshift):", " ".join(f"z {a}-{b}: {((D['z'] >= a) & (D['z'] < b) & (D['R'] < 100)).sum() / max(((D['z'] >= a) & (D['z'] < b) & (D['R'] >= 200)).sum(), 1):.3f}" for a, b in ((.02, .06), (.06, .09), (.09, .13))), "pairs at 50-100 per pair at 200-500 kpc")
P.close()
