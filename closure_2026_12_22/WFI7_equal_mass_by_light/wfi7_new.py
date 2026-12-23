"""WFI7 on new sky (addendum A1): DECADE shapes round lone DESI galaxies outside KiDS. The shapes are those the lane SUP2 fetched (_external_data/sup2/raw, blocks of sky in random order); nothing is fetched here.
python3 -W ignore -B wfi7_new.py known -> sign of the second shape number and the signal of crowded galaxies (none of them a lens of WFI7) on DECADE against KiDS, wfi7_new_known.out
... lens -> STORE/lens_new.npz, wfi7_new_lens.out; ... shear -> STORE/sums_new.npz; ... plant -> STORE/plant_new.npz. None of them prints a tangential signal of the lone lenses. ... excess -> sources round the lenses over round random points, bin by bin (counts only), wfi7_new_excess.out"""
from wfi7_shear import *; import glob; from wfi7_lens import chance
RAW = os.path.join(EXT, "sup2", "raw"); SC = (1e5, 1e5, 1e4, 1e4, 1e2); NEED = np.zeros(49152, bool); NEED[np.load(os.path.join(EXT, "sup1", "need.npy"))] = True; R0 = 95.; con = lambda r: R0 + (r - R0) % 360; NZ = os.path.join(os.path.dirname(REPO), "_external_data", "desi_dr1_lensing", "extracted", "covariances", "pzwei_sources_desy3_tom{}_zmax3.dat")
RESP = {"n": np.array([.836, .771, .741, .621]), "s": np.array([.844, .778, .748, .626])}; MB = np.array([-.00923, -.01895, -.04004, -.03733])      # published response per distance bin and cap; shear bias from the authors' made-up images (arXiv 2502.17676, table 1)
ZM = np.array([.3304, .5079, .7177, .9106]); EDG = (0., .381, .619, .803, 1.3)                                                                      # mean redshift and edges of the four bins (arXiv 2502.17675, table 2)
def nz():
    """two shapes for the redshifts inside a bin, both with DECADE's own mean: DES Y3's published ones, stretched; a box between the bin's edges smeared by 0.06 (1 + z)"""
    z = np.linspace(.0025, 2.9975, 600); o = []
    for b in range(4):
        a = np.loadtxt(NZ.format(b + 1), skiprows=1); m = (a[:, 0] * a[:, 1]).sum() / a[:, 1].sum(); p = np.interp(z * m / ZM[b], a[:, 0], a[:, 1], 0, 0); g = np.linspace(EDG[b], EDG[b + 1], 80)[:, None]; q = (np.exp(-.5 * ((z - g) / (.06 * (1 + g))) ** 2) / (1 + g)).sum(0); q = np.interp(z * (z * q).sum() / q.sum() / ZM[b], z, q, 0, 0); o.append([p / p.sum(), q / q.sum()])
    return z, np.array(o)
def bend(zl, b, shape):
    """mean over the bin's redshifts of 1 - D_l / D_s (0 for a source in front), over its value at the bin's mean"""
    z, P = nz(); s, l = DC(z), DC(zl)[:, None]; return (np.maximum(1 - l / s, 0) * P[b, shape]).sum(1) / np.maximum(1 - DC(zl) / DC(ZM[b]), 1e-9)
def sources(sg=1., new=False):
    """new: take the blocks of sky that are there now and write their names down; otherwise the blocks written down"""
    BL = os.path.join(STORE, "blocks.txt")
    if new: open(BL, "w").write("\n".join(os.path.basename(q) for q in sorted(glob.glob(os.path.join(RAW, "*_*.npy"))) if ".tmp" not in q))
    f = [q for q in open(BL).read().split() if NEED[int(q[:-4].split("_")[0]):int(q[:-4].split("_")[1]) + 1].any()]; v = [np.load(os.path.join(RAW, q)) for q in f]; b = np.concatenate([q[:, 5] for q in v]).astype(int) - 1; x = np.empty((6, len(b)))      # blocks near DESI's lone galaxies only (SUP1's list of cells)
    for i in range(5): x[i] = np.concatenate([q[:, i] / (SC[i] if q.dtype.kind == "i" else 1.) for q in v])                                          # SUP2 stores whole numbers since 19:55
    del v; x[0] = con(x[0]); r = np.where(x[0] < 285, RESP["n"][b], RESP["s"][b]) * (1 + MB[b]); x[2] /= r; x[3] *= sg / r; x[4] *= r * r; x[5] = ZM[b]; return x, len(f)
def sky(x):
    """cells of 0.1 degree with at least a quarter of the median number of sources, and fine cells of 0.02 degree with a source in them; KiDS's cells cut out"""
    D0 = np.floor(x[1].min()) - .2; ny = int(np.ceil((x[1].max() - D0) / .1)) + 2; H = np.zeros((3600, ny), "i4"); np.add.at(H, (((x[0] - R0) / .1).astype(int), ((x[1] - D0) / .1).astype(int)), 1); cd = np.cos(np.radians(D0 + (np.arange(ny) + .5) * .1)); d = H / cd; M = d > np.median(d[H > 20]) / 4
    K = np.load(os.path.join(EXT, "fsk1", "sky.npz")); k = K["FRESH"] | K["OLD"]; r, e = np.meshgrid(R0 + (np.arange(3600) + .5) * .1, D0 + (np.arange(ny) + .5) * .1, indexing="ij"); i, j = np.floor((r - 120) / .1).astype(int), np.floor((e + 7) / .1).astype(int); on = (i >= 0) & (i < k.shape[0]) & (j >= 0) & (j < k.shape[1]); on[on] = k[i[on], j[on]]; M &= ~on
    F = np.zeros((18000, ny * 5), bool); F[((x[0] - R0) / .02).astype(int), ((x[1] - D0) / .02).astype(int)] = True; return M, F & np.repeat(np.repeat(M, 5, 0), 5, 1), D0, float((M * cd).sum() * .01)
def on(M, D0, ra, de): i, j = np.floor((con(ra) - R0) / .1).astype(int), np.floor((de - D0) / .1).astype(int); g = (i >= 0) & (i < M.shape[0]) & (j >= 0) & (j < M.shape[1]); o = np.zeros(len(ra), bool); o[g] = M[i[g], j[g]]; return o
def points(F, D0, rng, n): a, b = np.nonzero(F); w = np.cos(np.radians(D0 + (b + .5) * .02)); t = np.searchsorted(np.cumsum(w) / w.sum(), rng.random(n)); t = np.minimum(t, len(a) - 1); return R0 + (a[t] + rng.random(n)) * .02, D0 + (b[t] + rng.random(n)) * .02
def edge(c, h):
    """DESI targets in each of eight directions within 0.25 degrees, so that the lone rule could see all round"""
    u = uv(c["ra"], c["de"]); T = cKDTree(u); ok = np.zeros(len(h), bool)
    for t, (k, n) in enumerate(zip(h, T.query_ball_point(u[h], np.radians(.25), workers=3))): n = np.array(n); a = np.arctan2(c["de"][n] - c["de"][k], ((c["ra"][n] - c["ra"][k] + 180) % 360 - 180) * np.cos(np.radians(c["de"][k]))); ok[t] = len(np.unique(((a[n != k] + np.pi) / (np.pi / 4)).astype(int) % 8)) == 8
    return ok
def split(x):
    """one table per distance bin, small in memory: x is emptied"""
    b = np.searchsorted((ZM[1:] + ZM[:-1]) / 2, x[5]); return [grid(x[:, b == q]) for q in range(4)]
def allbins(L, Gs, ra, de, z, plant=None):
    """sums per distance bin, sources at the bin's mean: [bin, lens, sums, ring]"""
    return np.array([run(L, G, ra, de, z, .2, plant) for G in Gs])
def join(B, z, dz=.2, shape=0, bins=range(4)):
    """the four bins with the bending averaged over each bin's redshifts; a bin counts if its mean is more than dz behind the lens"""
    o = 0.
    for b in bins:
        k = bend(z, b, shape) * (ZM[b] > z + dz); y = B[b].copy(); y[:, :2] *= k[:, None, None]; y[:, 2] *= (k ** 2)[:, None]; y[:, 4] *= (k ** 2)[:, None]; y[:, 3] *= (k > 0)[:, None]
        if y.shape[1] > 5: y[:, 5] *= (k ** 2)[:, None]
        o = o + y
    return o
def over(O, R, k, bins):
    """sources round the lenses k over sources round random points, per ring; lenses for which the bin counts"""
    return sum(O[b, k[b]][:, 2].sum(0) for b in bins) / (sum(R[:, b, k[b]][:, :, 2].sum((0, 1)) for b in bins) / NRD)
def hidden(O, R, z, kl):
    """share of far sources left round light galaxies (their own light hides some): distance bins 3 and 4, class light"""
    return over(O, R, {b: np.flatnonzero((kl == 0) & (ZM[b] > z + .2)) for b in (2, 3)}, (2, 3))
def repair(O, R, z, g, H):
    """addendum A2: sources that belong to the lens carry no signal and thin it out; each bin's shear sums times (sources over random) / H, per group g of lenses and ring"""
    O = O.copy(); E = {}
    for u in np.unique(g):
        for b in range(4):
            k = np.flatnonzero((g == u) & (ZM[b] > z + .2))
            if len(k): E[u, b] = over(O, R, {b: k}, (b,)) / H; O[np.ix_([b], k, [0, 1])] *= E[u, b]
    return O, E
def nback(L, Gs, q, pt, z, pts, rng):
    r, d = pts; k = np.clip(np.searchsorted(q, r, "right") - 1, 0, NP - 1); O = np.zeros((2, 4, len(z), 5, NR)); pool = [np.flatnonzero(k == p) for p in range(NP)]
    for i in range(NRD):
        t = np.zeros(len(z), int)
        for p in range(NP): w = np.flatnonzero(pt == p); t[w] = rng.choice(pool[p], len(w))
        O[i % 2] += allbins(L, Gs, r[t], d[t], z)
    return O
if __name__ == "__main__":
    mode = sys.argv[1]; T0 = time.time(); OUT = []
    def P_(s): print(s, flush=True); OUT.append(s)
    SF = os.path.join(STORE, "sign.txt"); L = lib()
    if mode == "known":             # crowded galaxies above 10^11.2: no lens of WFI7 is among them
        c = cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); h = np.flatnonzero(ms & (c["lm"] > 11.2) & (c["lm"] < 11.7) & (c["z"] > .05) & (c["z"] < .30)); h = h[~lone(c, h)]; x, nf = sources(new=True); M, F, D0, A = sky(x); D = h[on(M, D0, c["ra"][h], c["de"][h])]; K = np.load(os.path.join(EXT, "fsk1", "sky.npz")); km = K["FRESH"] | K["OLD"]; i, j = np.floor((c["ra"][h] - 120) / .1).astype(int), np.floor((c["de"][h] + 7) / .1).astype(int); g = (i >= 0) & (i < km.shape[0]) & (j >= 0) & (j < km.shape[1]); g[g] = km[i[g], j[g]]; Kd = h[g]; res = {}
        z_, P = nz(); P_(f"{nf} blocks, {x.shape[1]:,} sources; usable sky outside KiDS {A:.0f} square degrees; crowded galaxies 11.2 to 11.7: {len(D):,} there, {len(Kd):,} on KiDS")
        P_("bending strength against all sources at the bin's mean, lens z 0.10 0.15 0.20 0.25 0.30: " + "; ".join(f"bin {b + 1} " + " / ".join(" ".join(f"{v:.3f}" for v in bend(np.array([.1, .15, .2, .25, .3]), b, s)) for s in (0, 1)) for b in range(4)))
        Gs = split(x); del x
        for sg in (1., -1.):
            if sg < 0:
                for G in Gs: G[0][3] *= -1
            B = allbins(L, Gs, con(c["ra"][D]), c["de"][D], c["z"][D]); res[sg] = join(B, c["z"][D]), join(B, c["z"][D], shape=1); S = res[sg][0][:, 0, :IN].sum(1); P_(f"second shape number times {sg:+.0f}: summed tangential signal is {S.sum() / np.sqrt((S ** 2).sum()):.1f} errors, cross {res[sg][0][:, 1, :IN].sum() / np.sqrt((res[sg][0][:, 1, :IN].sum(1) ** 2).sum()):.1f}")
        n = {s: res[s][0][:, 0, :IN].sum() for s in res}; sg = max(n, key=n.get); open(SF, "w").write(str(sg)); del Gs, G; k = run(L, kids(), c["ra"][Kd], c["de"][Kd], c["z"][Kd]); V = np.load(os.path.join(EXT, "lvm1", "light.npz")); ck = np.interp(c["z"][Kd], V["GR"], V["cal"]); lb = lambda i: np.clip(((c["lm"][i] - 11.2) / .1).astype(int), 0, 4) * 5 + np.clip(((c["z"][i] - .05) / .05).astype(int), 0, 4)
        a, b = lb(D), lb(Kd); w = np.bincount(b, k[:, 2, :IN].sum(1), 25) / np.maximum(np.bincount(a, res[sg][0][:, 2, :IN].sum(1), 25), 1e-30); wd = w[a]; rng = np.random.default_rng(3)
        def amp(o, w_, cc, i): return (w_[i, None] * o[i, 0] * cc[i, None]).sum(0) / (w_[i, None] * o[i, 2]).sum(0)
        T = Y = None; vk = np.array([amp(k, np.ones(len(Kd)), ck, rng.integers(0, len(Kd), len(Kd))) for _ in range(300)]); yk = amp(k, np.ones(len(Kd)), ck, np.arange(len(Kd)))
        for s in (0, 1): o = res[sg][s]; vd = np.array([amp(o, wd, np.ones(len(D)), rng.integers(0, len(D), len(D))) for _ in range(300)]); yd = amp(o, wd, np.ones(len(D)), np.arange(len(D))); wt = 1 / (vd.var(0) + vk.var(0)); wt[IN:] = 0; q = lambda u, v: (wt * u * yk).sum(-1) / (wt * v * yk).sum(-1); P_(f"shape {s + 1} of the source redshifts: crowded galaxies at the same star masses and redshifts, DECADE over KiDS {q(yd, yk):.3f} +- {np.std(q(vd, vk)):.3f}; DECADE {' '.join(f'{v:.0f}' for v in yd)}; KiDS {' '.join(f'{v:.0f}' for v in yk)} Msun/pc^2 (no random points taken off)")
        P_(f"sign used {sg:+.0f}")
    if mode == "lens":
        c = cat(); x, nf = sources(); M, F, D0, A = sky(x); ms = (c["fl"] == 0) | (c["fl"] == -1); h = np.flatnonzero(on(M, D0, c["ra"], c["de"]) & ms & (klass(c["z"], c["lm"]) >= 0)); e = edge(c, h); P_(f"{nf} blocks, {x.shape[1]:,} sources, {A:.0f} square degrees; galaxies in the classes {len(h):,}, with DESI targets all round {e.sum():,}"); h = h[e]; ok = lone(c, h); st = lone(c, h, .5); k = h[ok]; z, lm, red = c["z"][k], c["lm"][k], c["q"][k] == 1; kl = klass(z, lm); ra = con(c["ra"][k])
        for i in range(NC): y = kl == i; P_(f"class {i}: red {(y & red).sum():,}, blue {(y & ~red).sum():,}; north {(y & (ra < 285)).sum():,}; median z {np.median(z[y]):.3f}; mean log star mass red {lm[y & red].mean():.3f}, blue {lm[y & ~red].mean():.3f}; lone share {np.mean(ok[klass(c['z'][h], c['lm'][h]) == i]):.2f}")
        np.savez(os.path.join(STORE, "lens_new.npz"), k=k, ra=ra, de=c["de"][k], z=z, lm=lm, red=red, fresh=ra < 285, unread=np.ones(len(k), bool), kl=kl, fl=c["fl"][k], strict=st[ok], ch=chance(c, k, True), gr=c["gr"][k]); g = np.linspace(0, .5, 6); np.savez(os.path.join(STORE, "cal_new.npz"), GR=g, cal=np.ones(6), cal3=np.ones(6))
    if mode in ("shear", "plant"):
        Z = np.load(os.path.join(STORE, "lens_new.npz")); ra, de, z = Z["ra"], Z["de"], Z["z"]; x, nf = sources(float(open(SF).read())); ns = x.shape[1]; M, F, D0, A = sky(x); Gs = split(x); del x; P_(f"{nf} blocks, {ns:,} sources; lenses {len(z):,} ({time.time() - T0:.0f} s)")
        if mode == "plant": np.savez(os.path.join(STORE, "plant_new.npz"), P=join(allbins(L, Gs, ra, de, z, planted(Z)), z)[:, 5]); sys.exit()
        q, pt = patches(ra); q[0], q[-1] = R0 - 1, R0 + 361; pt = np.clip(np.searchsorted(q, ra, "right") - 1, 0, NP - 1); O = allbins(L, Gs, ra, de, z); P_(f"lenses done ({time.time() - T0:.0f} s)"); R = nback(L, Gs, q, pt, z, points(F, D0, np.random.default_rng(11), 6000000), np.random.default_rng(14)); out = dict(q=q, pt=pt)
        np.savez(os.path.join(STORE, "bins_new.npz"), O=O, R=R)
        for tag, kw in (("2", {}), ("3", dict(dz=.3)), ("b", dict(shape=1)), ("f", dict(bins=(2, 3)))): out["O" + tag] = join(O, z, **kw); out["R" + tag] = np.array([join(R[i], z, **kw) for i in (0, 1)])
        np.savez(os.path.join(STORE, "sums_new.npz"), **out); P_(f"sources per lens within 300 kpc {out['O2'][:, 3, :IN].sum(1).mean():.0f} ({time.time() - T0:.0f} s)")
    if mode == "excess":            # are there more sources round the lenses than round random points, bin by bin? counts only, no shear
        Z, B = np.load(os.path.join(STORE, "lens_new.npz")), np.load(os.path.join(STORE, "bins_new.npz")); z, kl, red = Z["z"], Z["kl"], Z["red"]; rng = np.random.default_rng(5)
        for i in range(NC):
            for b in range(4):
                k = np.flatnonzero((kl == i) & (ZM[b] > z + .2))
                if len(k) < 500: continue
                for lab, u in (("all", k), ("red", k[red[k]]), ("blue", k[~red[k]])): o, r = B["O"][b, u, 2], B["R"][:, b, u, 2].sum(0) / NRD; q = o.sum(0) / r.sum(0); n = [rng.integers(0, len(u), len(u)) for _ in range(200)]; e = np.std([o[m].sum(0) / r[m].sum(0) for m in n], 0); P_(f"{('light', 'middle', 'heavy')[i]:6s} bin {b + 1} (mean z {ZM[b]:.2f}) {lab:4s} {len(u):6d} lenses, sources over random " + " ".join(f"{v:.3f}" for v in q) + "   +- " + " ".join(f"{v:.3f}" for v in e))
    if mode == "repair":            # addendum A2 on the lone lenses: sums_new.npz is written again from the bins, extra sources taken out; prints factors, no signal
        Z, B, F0, K, KL = [np.load(os.path.join(STORE, n + ".npz")) for n in ("lens_new", "bins_new", "sums_new", "sums_kids", "lens_kids")]; z, kl, O, R = Z["z"], Z["kl"], B["O"], B["R"]; g = kl * 2 + Z["red"]; H = hidden(O, R, z, kl); HK = [K["O2"][KL["kl"] == i, 2].sum(0) / (K["R2"][:, KL["kl"] == i, 2].sum((0, 1)) / NRD) for i in range(NC)]; O2, E = repair(O, R, z, g, H); OK = O.copy()
        for i in range(NC): k = np.flatnonzero(kl == i); OK[:, k] = repair(O[:, k], R[:, :, k], z[k], g[k], HK[i])[0]
        out = dict(q=F0["q"], pt=F0["pt"]); P_("H, share of far sources left round light galaxies: " + " ".join(f"{v:.3f}" for v in H))
        for i in range(NC): P_(f"H taken from KiDS, {('light', 'middle', 'heavy')[i]}: " + " ".join(f"{v:.3f}" for v in HK[i]))
        for (u, b), e in E.items(): P_(f"{('light', 'middle', 'heavy')[u // 2]:6s} {('blue', 'red')[u % 2]:4s} bin {b + 1}: factor " + " ".join(f"{v:.3f}" for v in e))
        for tag, S, kw in (("2", O2, {}), ("3", O2, dict(dz=.3)), ("b", O2, dict(shape=1)), ("f", O2, dict(bins=(2, 3))), ("n", O, {}), ("k", OK, {})): out["O" + tag] = join(S, z, **kw); out["R" + tag] = np.array([join(R[i], z, **kw) for i in (0, 1)])
        np.savez(os.path.join(STORE, "sums_new.npz"), **out)
    if mode == "extra":             # addendum A2 tried on crowded galaxies (no lens of WFI7): with and without the repair, near bins against far bins, DECADE against KiDS
        c = cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); h = np.flatnonzero(ms & (c["lm"] > 11.2) & (c["lm"] < 11.7) & (c["z"] > .05) & (c["z"] < .30)); h = h[~lone(c, h)]; x, nf = sources(float(open(SF).read())); M, F, D0, A = sky(x); D = h[on(M, D0, c["ra"][h], c["de"][h])]; km = np.load(os.path.join(EXT, "fsk1", "sky.npz")); km = km["FRESH"] | km["OLD"]; i, j = np.floor((c["ra"][h] - 120) / .1).astype(int), np.floor((c["de"][h] + 7) / .1).astype(int); w = (i >= 0) & (i < km.shape[0]) & (j >= 0) & (j < km.shape[1]); w[w] = km[i[w], j[w]]; Kd = h[w]
        Gs = split(x); del x; ra, de, z, red = con(c["ra"][D]), c["de"][D], c["z"][D], c["q"][D] == 1; O = allbins(L, Gs, ra, de, z); q, pt = patches(ra); q[0], q[-1] = R0 - 1, R0 + 361; pt = np.clip(np.searchsorted(q, ra, "right") - 1, 0, NP - 1); R = nback(L, Gs, q, pt, z, points(F, D0, np.random.default_rng(21), 2000000), np.random.default_rng(24)); Z, B = np.load(os.path.join(STORE, "lens_new.npz")), np.load(os.path.join(STORE, "bins_new.npz")); H = hidden(B["O"], B["R"], Z["z"], Z["kl"]); P_("share of far sources left round light galaxies, bins 3 and 4: " + " ".join(f"{v:.3f}" for v in H))
        O2, E = repair(O, R, z, red.astype(int), H)
        for (u, b), e in E.items(): P_(f"crowded, {('blue', 'red')[u]:4s} bin {b + 1}: sources that belong to the lens, factor " + " ".join(f"{v:.2f}" for v in e))
        k = run(L, kids(), c["ra"][Kd], c["de"][Kd], c["z"][Kd]); V = np.load(os.path.join(EXT, "lvm1", "light.npz")); ck = np.interp(c["z"][Kd], V["GR"], V["cal"]); lb = lambda i: np.clip(((c["lm"][i] - 11.2) / .1).astype(int), 0, 4) * 5 + np.clip(((c["z"][i] - .05) / .05).astype(int), 0, 4); rng = np.random.default_rng(3)
        amp = lambda o, w_, cc, i: (w_[i, None] * o[i, 0] * cc[i, None]).sum(0) / (w_[i, None] * o[i, 2]).sum(0); nd, nk = [np.arange(len(D))] + [rng.integers(0, len(D), len(D)) for _ in range(300)], [np.arange(len(Kd))] + [rng.integers(0, len(Kd), len(Kd)) for _ in range(300)]; yk = np.array([amp(k, np.ones(len(Kd)), ck, i) for i in nk]); bad = []
        for lab, o in (("extra sources left in", O), ("extra sources taken out", O2)):
            y = {}
            for bn, bs in (("all bins", range(4)), ("two near bins", (0, 1)), ("two far bins", (2, 3))):
                s = join(o, z, bins=bs); w = (np.bincount(lb(Kd), k[:, 2, :IN].sum(1), 25) / np.maximum(np.bincount(lb(D), s[:, 2, :IN].sum(1), 25), 1e-30))[lb(D)]; y[bn] = np.array([amp(s, w, np.ones(len(D)), i) for i in nd]); wt = 1 / (y[bn][1:].var(0) + yk[1:].var(0)); wt[IN:] = 0; r = (wt * y[bn] * yk[0]).sum(1) / (wt * yk * yk[0]).sum(1); P_(f"{lab}, {bn}: crowded galaxies, DECADE over KiDS {r[0]:.3f} +- {r[1:].std():.3f}; DECADE {' '.join(f'{v:.0f}' for v in y[bn][0])}; KiDS {' '.join(f'{v:.0f}' for v in yk[0])}")
                if bn == "all bins" and o is O2: bad.append(abs(r[0] - 1) > 3 * r[1:].std() or r[1:].std() > .2)
            v = y["two near bins"], y["two far bins"]; wt = 1 / (v[0][1:].var(0) + v[1][1:].var(0)); wt[IN:] = 0; m = (v[0][0] + v[1][0]) / 2; r = (wt * v[0] * m).sum(1) / (wt * v[1] * m).sum(1); P_(f"{lab}: near bins over far bins {r[0]:.3f} +- {r[1:].std():.3f}")
            if o is O2: bad.append(abs(r[0] - 1) > 3 * r[1:].std())
        P_("ALL PASS" if not any(bad) else f"{sum(bad)} FAIL")
    open(os.path.join(HERE, f"wfi7_new_{mode}.out"), "w").write("\n".join(OUT) + "\n")
