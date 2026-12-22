#!/usr/bin/env python3
"""CGL2 step 1: count eRASS1 photons (0.6 to 2.3 keV) in rings at the galaxies, at 20 empty places each, at the X-ray hosts and at known clusters. Prints counts of places and empty-sky numbers only. -> _external_data/cgl2/counts.npz (outside git), cgl2_stage.out"""
from cgl2_lib import *; from concurrent.futures import ProcessPoolExecutor
RK = np.array([0, 250., 500., 1000., 2000.]); NE = 20
def paths(q): f = [os.path.join(W2, "tiles", q), os.path.join(RAW, "erass1_dr1", q)]; d = [x for x in f if len(glob.glob(x + "/*.fits.gz")) == 2][0]; return [glob.glob(os.path.join(d, f"e?01_{q}_022_{k}_c010.fits.gz"))[0] for k in ("Image", "ExposureMap")]
def unit(a, d): a, d = np.radians(a), np.radians(d); return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
def sample():
    """offsets (in units of ring edges) of the points where the exposure is sampled: 13 in the circle, 16 in each ring"""
    o = [np.array([[0, 0]] + [[.45 * np.cos(t), .45 * np.sin(t)] for t in np.arange(4) * np.pi / 2] + [[.85 * np.cos(t), .85 * np.sin(t)] for t in np.arange(8) * np.pi / 4])]; w = [np.array([.05] + [.35 / 4] * 4 + [.6 / 8] * 8)]
    for i in range(1, 4): a, b = RK[i] / RK[i + 1], 1.; r = [np.sqrt(a * a + (b * b - a * a) * f) for f in (.25, .75)]; o.append(np.array([[x * np.cos(t + k * np.pi / 8), x * np.sin(t + k * np.pi / 8)] for k, x in enumerate(r) for t in np.arange(8) * np.pi / 4])); w.append(np.full(16, 1 / 16))
    return o, w
SO, SW = sample()
def tile(q):
    from astropy.io import fits; from astropy.wcs import WCS; from scipy.spatial import cKDTree; im, ex = paths(q)
    with fits.open(im, memmap=False) as h: e = h["EVENTS"].data; v = unit(np.array(e["RA"], float), np.array(e["DEC"], float))
    with fits.open(ex, memmap=False) as h: X = np.array(h[0].data, "f4"); wc = WCS(h[0].header)
    return cKDTree(v), X, wc
def read(tr, X, wc, a, d, th):
    """counts [n, rings] and mean exposure [n, rings] for circles with edges th (deg) [n, rings]"""
    c = unit(a, d); n = np.stack([tr.query_ball_point(c, 2 * np.sin(np.radians(th[:, i]) / 2), return_length=True) for i in range(th.shape[1])], 1); C = np.diff(np.c_[np.zeros(len(a), int), n], axis=1); E = np.zeros(C.shape)
    for i in range(th.shape[1]):
        o, w = (SO[i], SW[i]) if i < 4 else (SO[0], SW[0]); y = d[:, None] + th[:, i:i + 1] * o[None, :, 1]; x = a[:, None] + th[:, i:i + 1] * o[None, :, 0] / np.cos(np.radians(y)); px, py = wc.all_world2pix(x.ravel(), y.ravel(), 0); px, py = np.round(px).astype(int), np.round(py).astype(int); ok = (px >= 0) & (py >= 0) & (px < X.shape[1]) & (py < X.shape[0]); v = np.zeros(len(px)); v[ok] = X[py[ok], px[ok]]; E[:, i] = v.reshape(x.shape) @ w
    return C, E
def job(a): q, r, d, th = a; return read(*tile(q), r, d, th)
def near(a, d):
    c = unit(a, d); best = np.zeros(len(a), int); cc = np.full(len(a), -2.)
    for i in range(0, len(a), 100000): m = c[i:i + 100000] @ TV.T; best[i:i + 100000] = m.argmax(1); cc[i:i + 100000] = m.max(1)
    return best, np.degrees(np.arccos(np.clip(cc, -1, 1)))
TILES = sorted(json.load(open(os.path.join(W2, "need.json")))["files"]); TV = unit(np.array([int(q[:3]) for q in TILES], float), 90. - np.array([int(q[3:]) for q in TILES], float))
def run(ex, a, d, th):
    b, s = near(a, d); C, E = np.zeros(th.shape, int), np.zeros(th.shape); o = np.argsort(b, kind="stable"); g = [x for x in np.split(o, np.flatnonzero(np.diff(b[o])) + 1)]; g = [x[s[x] < 2.4] for x in g]; g = [x for x in g if len(x)]
    for x, (c, e) in zip(g, ex.map(job, [(TILES[b[x[0]]], a[x], d[x], th[x]) for x in g])): C[x], E[x] = c, e
    return C, E, b
if __name__ == "__main__":
    import time; t0 = time.time(); R = os.path.join(REPO, "_external_data", "rgx1"); Q, F = np.load(os.path.join(R, "lens.npz")), np.load(os.path.join(R, "flags.npz")); ra, de, z, mid = (Q[k] for k in ("ra", "dec", "z", "mid")); use = np.flatnonzero(((mid >= 10.9) & (mid < 11.3)) | F["hx"]); L = []
    def P(s): print(s, flush=True); L.append(s)
    use = use[near(ra[use], de[use])[1] < 2.3]; th = np.degrees(RK[1:] / DA(z[use])[:, None]); rng = np.random.default_rng(20261226); from astropy.io import fits
    with ProcessPoolExecutor(6) as ex:
        C, E, b = run(ex, ra[use], de[use], th); good = E[:, 0] > 5; P(f"tiles {len(TILES)}; places near a tile {len(use):,}, with exposure {good.sum():,}; exposure at them, median {np.median(E[good, 0]):.0f} s, 5 to 95 % {np.percentile(E[good, 0], 5):.0f} to {np.percentile(E[good, 0], 95):.0f} [{time.time() - t0:.0f} s]")
        use, th, C, E, b = use[good], th[good], C[good], E[good], b[good]; n = len(use); j = np.repeat(np.arange(n), NE); a_, d_ = np.zeros(n * NE), np.zeros(n * NE); eC, eE = np.zeros((n * NE, 4), "i4"), np.zeros((n * NE, 4), "f4"); left = np.arange(n * NE)
        for it in range(8):
            i = use[j[left]]; s, p = rng.uniform(.5, 2, len(left)), rng.uniform(0, 2 * np.pi, len(left)); a_[left] = (ra[i] + s * np.cos(p) / np.cos(np.radians(de[i]))) % 360; d_[left] = de[i] + s * np.sin(p); c, e, _ = run(ex, a_[left], d_[left], th[j[left]]); eC[left], eE[left] = c, e; left = left[~(e[:, 0] > 5)]
            if not len(left): break
        eE[left] = 0; eC[left] = 0; om = np.pi * (np.c_[th[:, 0] ** 2, th[:, 1:] ** 2 - th[:, :-1] ** 2]) * 3600; r = (eC.reshape(n, NE, 4).sum((0, 1)) / (eE.reshape(n, NE, 4) * om[:, None]).sum((0, 1))); P(f"empty places {n * NE:,}, never on exposure {len(left)}; background per ring {np.round(r * 1e3, 3)}e-3 counts/s/arcmin2 [{time.time() - t0:.0f} s]")
        K = fits.getdata(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"), 1); kz, kr = np.array(K["BEST_Z"], float), np.array(K["R500"], float); ka, kd = np.array(K["RA"], float), np.array(K["DEC"], float); s = np.flatnonzero((kz > .08) & (kz < .5) & (np.array(K["CTS500"], float) > 50) & np.isfinite(kr) & (kr > 0) & (near(ka, kd)[1] < 1.9)); tk = np.degrees(np.c_[kr[s], 2.5 * kr[s], 3.5 * kr[s]] / DA(kz[s])[:, None]); kC, kE, _ = run(ex, ka[s], kd[s], np.c_[tk]); P(f"known clusters in these tiles {len(s)} [{time.time() - t0:.0f} s]")
    np.savez(os.path.join(W2, "counts.npz"), use=use, C=C, E=E, b=b, om=om, eC=eC.reshape(n, NE, 4), eE=eE.reshape(n, NE, 4), ea=a_.reshape(n, NE), ed=d_.reshape(n, NE), ks=s, kC=kC, kE=kE, kth=tk); open(os.path.join(HERE, "cgl2_stage.out"), "w").write("\n".join(L) + "\n")
