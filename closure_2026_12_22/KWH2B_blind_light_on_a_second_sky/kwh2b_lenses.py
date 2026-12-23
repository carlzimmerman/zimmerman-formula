"""KWH2B step 1: check (a), check (b), the lone galaxies on DECADE's sky, sums of shear round them and round 40 random points each -> _external_data/kwh2b/sums.npz. Prints counts only, no tangential signal.
python3 -W ignore -B kwh2b_lenses.py"""
from kwh2b_lib import *
from scipy.cluster.vq import kmeans2
T0 = time.time(); L = []; BAD = 0
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
c = catalogue(); Z5 = np.load(os.path.join(EXT, "clf5", "lenses.npz")); h = candidates(c, kidssky(c["ra"], c["de"])); a, b = lonely(c, h); k = h[(a <= -.4) & (b > 1)]; same = np.array_equal(np.sort(k), np.sort(Z5["h"]))
ck(len(k) == 22031 and same, f"(a) KiDS's sky: {len(k):,} lone lenses by this rule, CLF5 {len(Z5['h']):,}; the same rows of the catalogue: {same}")
# (b) KiDS's shapes through this loop
x = np.load(os.path.join(EXT, "fsk1", "legacy_north.npy"), mmap_mode="r"); r0, d0 = float(x[0].min()) - .01, float(x[1].min()) - .01; nx, ny = int((x[0].max() - r0) / .1) + 2, int((x[1].max() - d0) / .1) + 2
g = np.flatnonzero(np.array(x[4]) > 0); q = ((np.array(x[1])[g] - d0) / .1).astype(np.int64) * nx + ((np.array(x[0])[g] - r0) / .1).astype(np.int64); g = g[np.argsort(q, kind="stable")]; st = np.r_[0, np.cumsum(np.bincount(q, minlength=nx * ny))].astype(np.int64); S = [np.ascontiguousarray(np.array(x[i])[g], t) for i, t in ((0, "f8"), (1, "f8"), (2, "f4"), (3, "f4"), (4, "f4"), (5, "f4"))]
j = np.random.default_rng(6).choice(len(Z5["z"]), 300, False); m = pairs(st, nx, ny, r0, d0, *S, Z5["ra"][j], Z5["de"][j], Z5["z"][j]); O5 = np.load(os.path.join(EXT, "clf5", "sums.npz"))["O0.2"][j]
# CLF5's units: sum w e_t Sigma in Msun/pc^2 with w over Sigma squared in its own unit; the ratio of the two kinds of sum is what counts
rt = m[:, :2, :NV].sum(0) / m[:, 2:3, :NV].sum(0); r5 = O5[:, :2, :NV].sum(0) / O5[:, 2:3, :NV].sum(0); u = O5[:, 2, :NV].sum() / m[:, 2, :NV].sum(); d = [float(np.abs(m[:, 2, :NV].sum(0) * u / O5[:, 2, :NV].sum(0) - 1).max()), float(np.abs(m[:, 3, :NV].sum(0) / O5[:, 3, :NV].sum(0) - 1).max())]; e = float((np.abs(rt - r5) / np.abs(r5).max(1, keepdims=True)).max())
ck(max(*d, e) < .01, f"(b) this loop against CLF5's stored sums, 300 lenses, 11 rings: weights within {d[0]:.1e}, numbers within {d[1]:.1e}, tangential and cross sums within {e:.1e} of the largest"); del S, x, q, g
D = Decade(); P(f"DECADE: {D.nblock} blocks {D.kinds}, {D.n:,} sources, per distance bin {[int(t[-1]) for t in D.st]}, usable sky outside KiDS {D.area:.0f} square degrees ({time.time() - T0:.0f} s)")
h = candidates(c, D.on(c["ra"], c["de"])); n0 = len(h); h = h[allround(c, h)]; a, b_ = lonely(c, h); k = (a <= -.4) & (b_ > 1); l6 = a[k] <= -.6; P(f"candidates {n0:,}, with DESI targets all round {len(h):,}, lone {k.sum():,}, by 0.6 dex {l6.sum():,}")
h = h[k]; ra, de, z, lm, red = con(c["ra"][h]), c["de"][h], c["z"][h], c["lm"][h], c["q"][h] == 1; b = np.digitize(lm, BE) - 1
for i in range(NB): u = b == i; P(f"bin {BE[i]}-{BE[i + 1]}: {u.sum():,} lenses, red {(u & red).sum():,}, 0.6 dex {(u & l6).sum():,}, median z {np.median(z[u]):.3f}, north {(u & (ra < 285)).sum():,}")
rng = np.random.default_rng(20261223); ctr, pt = kmeans2(uv(ra, de), NPT, iter=60, minit="++", seed=7); T = cKDTree(ctr); pt = T.query(uv(ra, de))[1]; m = np.bincount(pt, minlength=NPT); P(f"{NPT} patches of sky, {m.min()} to {m.max()} lenses, median {np.median(m):.0f}")
# random points: uniform on the fine mask, in cells whose middle has a DESI target within 0.15 degrees, in the lens's own patch
TD = cKDTree(uv(c["ra"], c["de"])); A, B = np.nonzero(D.M); near = TD.query(uv(R0 + (A + .5) * .1, D.d0 + (B + .5) * .1), distance_upper_bound=np.radians(.15))[0] < 1; G = D.M.copy(); G[A[~near], B[~near]] = False; A, B = np.nonzero(D.F & np.repeat(np.repeat(G, 5, 0), 5, 1)); cw = np.cumsum(np.cos(np.radians(D.d0 + (B + .5) * .02))); P(f"sky for random points {cw[-1] * 4e-4:.0f} square degrees ({time.time() - T0:.0f} s)"); pool = [[] for _ in range(NPT)]; have = np.zeros(NPT, int)
for turn in range(12):
    t = np.minimum(np.searchsorted(cw, rng.random(1000000) * cw[-1]), len(A) - 1); r, d = R0 + (A[t] + rng.random(len(t))) * .02, D.d0 + (B[t] + rng.random(len(t))) * .02; dd, p = T.query(uv(r, d)); o = np.argsort(p, kind="stable"); cu = np.searchsorted(p[o], np.arange(NPT + 1))
    for i in range(NPT): s = o[cu[i]:cu[i + 1]]; pool[i].append(np.c_[r[s], d[s]]); have[i] += len(s)
    if (have >= np.maximum(10 * m, 300)).all(): break
pool = [np.concatenate(v) for v in pool]; P(f"random points to draw from: {have.min():,} to {have.max():,} per patch, {turn + 1} turns ({time.time() - T0:.0f} s)")
np.savez(BIG + "/lens.npz", h=h, ra=ra, de=de, z=z, lm=lm, red=red, l6=l6, b=b, pt=pt)
O = D.sums(ra, de, z); P(f"lenses done ({time.time() - T0:.0f} s); sources per lens to 630 kpc, all bins {O[:, :, 3, :NV].sum((0, 2)).mean():.0f}"); R = np.zeros((2, *O.shape))
# planted: 100 (M/1e11)^0.7 (R/100 kpc)^-0.9 Msun/pc^2, source by source
lr = np.linspace(np.log(50), np.log(1050), 300); PL = D.sums(ra, de, z, (lr[0], lr[1] - lr[0], 100 * 10 ** (.7 * (lm - 11))[:, None] * np.exp(-.9 * (lr - np.log(100)))))[:, :, 4]
for i in range(NRD):
    v = np.empty((len(z), 2))
    for p in np.unique(pt): s = np.flatnonzero(pt == p); v[s] = pool[p][rng.integers(0, len(pool[p]), len(s))]
    R[i % 2] += D.sums(v[:, 0], v[:, 1], z)
np.savez(BIG + "/sums.npz", O=O, R=R, PL=PL); P(f"random points done, {NRD} a lens ({time.time() - T0:.0f} s)"); P("ALL PASS" if not BAD else f"{BAD} FAIL"); P(END); open(os.path.join(HERE, "kwh2b_lenses.out"), "w").write("\n".join(L) + "\n")
