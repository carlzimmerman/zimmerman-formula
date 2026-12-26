"""NCZ1: the zones tried on the Simba simulation, where it is known whose companion is whose. python3 -W ignore -B ncz1_sim.py whose | plant MODEL | sum
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ncz1_lib import *; import cgs1_simba as S; KS = (1., 1.5, 2., 2.5); PM = dict(own=None, law=("law", dict(ft="canonical")), lawalt=("law", dict(ft="alt")), lensing=("lensing", {}), moster=("moster", {}), behroozi=("behroozi", {}), calm=("calm", dict(ft="canonical", eta=2., lam=0.)))
def sky(z, iso=500., small=.5, R=(30., 300.), W=1000., himin=9.2, axes=(0, 1, 2), eg=0., es=0., seed=1, plant=None, limit=8.8, reach=2700.):
    """as cgs1_simba.sky, with the big neighbours of every host kept"""
    rg = np.random.default_rng(seed); Lb = S.BOX * S.A; pos = np.mod(z["pos"] * S.A, Lb); vel = z["vel"]; n = len(pos); ms = z["ms"] + es * rg.normal(size=n); mg = z["hi"] + HE + eg * rg.normal(size=n); mb = L10(10 ** ms + 10 ** mg); h = np.flatnonzero((z["hi"] > himin) & (mb >= 9.7) & (mb < 11.3)); r2, sg = halo(ms); o, bb = [], []; w = lambda d: d - Lb * np.round(d / Lb); bigg = np.flatnonzero(ms > 9.2); of = 0
    for a in axes:
        b = [k for k in range(3) if k != a]; t = cKDTree(pos[:, b], boxsize=Lb); nb = t.query_ball_point(pos[h][:, b], max(iso, R[1])); c = np.array([len(q) for q in nb]); i = np.repeat(np.arange(len(h)), c); j = np.concatenate([np.array(q, int) for q in nb]); k = j != h[i]; i, j = i[k], j[k]; d = w(pos[j] - pos[h[i]]); Rp = np.hypot(*d[:, b].T); dv = vel[j, a] - vel[h[i], a] + S.Hz * d[:, a]; big = (abs(dv) < 1000) & (ms[j] > mb[h[i]] - small) & (Rp < iso); lone = np.ones(len(h), bool); lone[i[big]] = False
        if plant is not None: q = np.sqrt((d ** 2).sum(1)) < 600; dv = np.where(q, dv * plant[h[i]], dv)
        c = lone[i] & (abs(dv) < W) & (Rp >= R[0]) & (Rp < R[1]) & (ms[j] > limit); i, j, d, dv, Rp = i[c], j[c], d[c], dv[c], Rp[c]; hs, ih = np.unique(i, return_inverse=True)
        tb = cKDTree(pos[bigg][:, b], boxsize=Lb); q = tb.query_ball_point(pos[h[hs]][:, b], reach); m = np.array([len(x) for x in q]); hh = np.repeat(np.arange(len(hs)), m); jj = bigg[np.concatenate([np.array(x, int) for x in q])]; D = w(pos[jj] - pos[h[hs]][hh]); DV = vel[jj, a] - vel[h[hs]][hh, a] + S.Hz * D[:, a]; k = (jj != h[hs][hh]) & (abs(DV) < 3000) & (ms[jj] > mb[h[hs]][hh] - small); B = dict(h=hh[k], j=jj[k], dv=DV[k], X=D[k][:, b], r=r2[jj[k]], sg=sg[jj[k]]); M = {(kk, s): zones(ih, d[:, b], dv, B, kk, side=s) for kk in KS for s in (1, -1)}
        bh = set(zip(B["h"].tolist(), z["halo"][B["j"]].tolist())); own = z["halo"][j] == z["halo"][h[i]]; other = np.array([(p, q) in bh for p, q in zip(ih.tolist(), z["halo"][j].tolist())]) & ~own; o.append((i + of, Rp, dv, j, own, other, *[M[k] for k in M])); of += len(h)
    cc = [np.concatenate([q[k] for q in o]) for k in range(len(o[0]))]; r = len(axes); H = dict(ms=np.tile(ms[h], r), mg=np.tile(mg[h], r), mb=np.tile(mb[h], r), lone=np.isin(np.arange(of), cc[0]), row=np.tile(h, r)); return H, dict(i=cc[0], R=cc[1], dv=cc[2], j=cc[3], same=cc[4], other=cc[5], M=dict(zip([(kk, s) for kk in KS for s in (1, -1)], cc[6:])))
if __name__ == "__main__":
    z = S.load(); n = len(z["ms"]); G_ = os.path.join(ST, "plant_%s.json"); LG = []
    def P(s=""): print(s, flush=True); LG.append(s)
    if sys.argv[1] == "whose":
        for iso in (300., 500., 1000.):
            H, Q = sky(z, iso=iso); P("Simba, lone out to %d kpc: %d companions; %.3f in the host's own halo, %.3f in the halo of a big neighbour, the rest in no such halo" % (iso, len(Q["i"]), Q["same"].mean(), Q["other"].mean()))
            for k in KS: a, b = Q["M"][k, 1], Q["M"][k, -1]; P("   zones of %.1f halo radii take %.2f of the neighbours' companions, %.2f of the host's own, %.2f of the rest; more in the zones than in the turned ones by %.3f of all" % (k, a[Q["other"]].mean(), a[Q["same"]].mean(), a[~Q["same"] & ~Q["other"]].mean(), a.mean() - b.mean()))
        P(END); open(os.path.join(HERE, "ncz1_whose.out"), "w").write("\n".join(LG) + "\n")
    if sys.argv[1] == "plant":
        name = sys.argv[2]; m = PM[name]; r0 = int(np.argmin(abs(RR - 150))); mt, gt = z["ms"], z["hi"] + HE; real = np.sqrt(nfw(10 ** z["m200"])[:, r0] + G * (10 ** mt + 10 ** gt) / RR[r0]); rg = np.random.default_rng(9 + sorted(PM).index(name)); T = []
        for s in range(8):
            want = real if m is None else np.sqrt(v2(m[0], mt, gt, **m[1])[:, r0]) * 10 ** (.10 * rg.normal(size=n)); H, Q = sky(z, eg=.06, es=.12, seed=s, plant=want / real); x = S.level(H); i = Q["i"]; tr = S.lsq(L10(want)[H["row"][i]], x[i], H["mb"][i]); T.append([tr, S.read(H, Q, x)[0]] + [S.read(H, Q, x, sub=~Q["M"][k, d])[0] for k in KS for d in (1, -1)]); json.dump(T, open(G_ % name, "w"))
        print(name, np.round(np.mean(T, 0), 3), "one sky", np.round(np.std(T, 0), 3))
    if sys.argv[1] == "sum":
        P("each model planted in Simba, 8 skies: slope b read from all companions, from those outside the zones, from those outside the turned zones"); A = {k: np.array(json.load(open(G_ % k))) for k in PM if os.path.exists(G_ % k)}; J = {}
        for k, v in A.items(): P("  %-9s true %+.3f | all %+.3f | outside zones %s | outside turned zones %s" % (k, v[:, 0].mean(), v[:, 1].mean(), " ".join("%+.3f" % q for q in v[:, 2::2].mean(0)), " ".join("%+.3f" % q for q in v[:, 3::2].mean(0))))
        t = np.array([v.mean(0) for k, v in A.items() if k != "own"])
        for c, nm in ((1, "all"), *[(2 + 2 * a + d, "%s%.1f" % ("out" if d == 0 else "turned", KS[a])) for a in range(4) for d in (0, 1)]): q = np.polyfit(t[:, 0], t[:, c], 1); r = (t[:, c] - np.polyval(q, t[:, 0])).std(); J[nm] = [q[0], q[1], r]; P("  %-9s read = %.2f x true %+.3f, left over %.3f" % (nm, *q, r))
        json.dump(J, open(os.path.join(HERE, "ncz1_line.json"), "w")); P("columns: zones of 1, 1.5, 2, 2.5 halo radii"); P(END); open(os.path.join(HERE, "ncz1_plant.out"), "w").write("\n".join(LG) + "\n")
