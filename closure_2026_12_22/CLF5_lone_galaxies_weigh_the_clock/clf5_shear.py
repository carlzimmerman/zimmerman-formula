"""CLF5 step 3: shear sums round the lone galaxies and round 40 random points each (FSK1's loop), stored, and a signal planted source by source. Prints counts only, never the tangential sums.
python3 -B clf5_shear.py -> sums.npz (outside git), clf5_shear.out"""
from clf5_lib import *; import time, ctypes; T0 = time.time(); sys.path.insert(0, os.path.join(UP, "FSK1_crowding_on_fresh_sky"))
from fsk1_shear import run, legacy, DC, KG2SUN, W as WF, ED as EF; from fsk1_plant import run_pl
from scipy.cluster.vq import kmeans2; from scipy.spatial import cKDTree
assert np.allclose(EF * 1e3, ED, atol=.01); NRAN, NP = 40, 200; LB = {k: ctypes.CDLL(os.path.join(WF, f"loop_{k}.so")) for k in ("0.2", "0.3")}; G_ = legacy(); print(f"sources {G_[0].shape[1]:,}, {time.time() - T0:.0f} s", flush=True)
c = np.load(OUTD + "/lenses.npz"); ra, de, z, fr = c["ra"], c["de"], c["z"], c["fresh"]; n = len(z); ch = DC(z); sky = np.load(os.path.join(WF, "sky.npz")); U = np.unpackbits(sky["U"])[:np.prod(sky["Ushape"])].reshape(sky["Ushape"]).astype(bool); R0, D0, CC, cc = (float(sky[k]) for k in ("R0", "D0", "C", "c")); rng = np.random.default_rng(55); X = np.zeros((NRAN, n, 2))
for f, mask in ((True, sky["FRESH"]), (False, sky["OLD"])):                                                # random points on the same kind of sky and in the same strip of right ascension as their lens
    k = np.flatnonzero(fr == f); q = np.quantile(ra[k], np.linspace(0, 1, 21)); q[0], q[-1] = 0, 360; a, b = np.nonzero(mask); t = rng.integers(0, len(a), 60 * len(k) + 200000); r, d = R0 + (a[t] + rng.random(len(t))) * CC, D0 + (b[t] + rng.random(len(t))) * CC; g = U[((r - R0) / cc).astype(int), ((d - D0) / cc).astype(int)] & (rng.random(len(r)) < np.cos(np.radians(d))); r, d = r[g], d[g]; pl, pr = (np.clip(np.searchsorted(q, v, side="right") - 1, 0, 19) for v in (ra[k], r))
    for p in range(20): w = k[pl == p]; pool = np.flatnonzero(pr == p); assert len(pool) > 3 * len(w) or not len(w); X[:, w] = np.c_[r, d][rng.choice(pool, (NRAN, len(w)))]
uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
ctr, _ = kmeans2(uv(*X.reshape(-1, 2)[rng.permutation(NRAN * n)[:60000]].T), NP, iter=40, minit="++", seed=3); pt = cKDTree(ctr).query(uv(ra, de))[1]; m = np.bincount(pt, minlength=NP); L = [f"{n:,} lenses, {NRAN * n:,} random points, {NP} sky patches with {m.min()} to {m.max()} lenses (median {np.median(m):.0f})"]; print(L[0], flush=True); out = dict(pt=pt, NRAN=NRAN)
for k, LIB in LB.items():
    O = run(LIB, G_, ra, de, z, ch); O[:, :2] *= KG2SUN; R = np.zeros((2, n, 5, NR))
    for t in range(NRAN): o = run(LIB, G_, X[t, :, 0], X[t, :, 1], z, ch); o[:, :2] *= KG2SUN; R[t % 2] += o
    out["O" + k], out["R" + k] = O, R; L.append(f"sources behind z + {k}: per lens inside 250 kpc {O[:, 3, :9].sum(1).mean():.1f}, to 630 kpc {O[:, 3, :11].sum(1).mean():.0f}; lenses with none to 630 kpc {(O[:, 3, :11].sum(1) == 0).sum()}"); print(L[-1], f"{time.time() - T0:.0f} s", flush=True)
# the plant: ONE(2.6), canonical, share 59.5, N = 1.3, at each lens's own star mass
one = One(); lr = np.linspace(np.log(50), np.log(1050), 240); g = np.arange(BE[0] - .01, BE[-1] + .02, .01); TT = one.get(1.3 * 10 ** g, "canonical", 2.6, np.exp(lr))[0][:, int(np.searchsorted(XG, 59.5))]; j = np.clip(((c["lm"] - g[0]) / .01 + .5).astype(int), 0, len(g) - 1); out["pl"] = run_pl(LB["0.2"], G_, ra, de, z, ch, lr, TT[j][:, None, :])[:, 5]
np.savez(OUTD + "/sums.tmp.npz", **out); os.replace(OUTD + "/sums.tmp.npz", OUTD + "/sums.npz"); open(HERE + "/clf5_shear.out", "w").write("\n".join(L) + "\n")
