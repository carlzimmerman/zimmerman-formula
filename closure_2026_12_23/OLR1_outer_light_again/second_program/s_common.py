"""OLR1 second program, common parts: where things are, the catalogue, and for each of the three lanes its lenses, its rule's circle, its sky for random points and its patches of sky (made again as the lane made them).
Reads and writes only in the copied tree (_external_data/olr1/second) and in _external_data/olr1/second_work. Prints nothing."""
import os, sys, time; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np; from scipy.spatial import cKDTree; from scipy.cluster.vq import kmeans2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); OLR = os.path.join(REPO, "_external_data", "olr1"); TREE = os.path.join(OLR, "second"); WORK = os.path.join(OLR, "second_work"); EXT = os.path.join(TREE, "_external_data"); UP = os.path.join(TREE, "closure_2026_12_22")
BE = (10.3, 10.7, 11.0, 11.2, 11.5); ED = np.r_[60., np.geomspace(60, 100, 4)[1:], np.geomspace(100, 160, 4)[1:], np.geomspace(160, 250, 4)[1:], 400., 630., 1000.]
def uv(r, d): r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def catalogue():
    """the copy of the DESI group catalogue that all three lanes read"""
    from astropy.io import fits
    d = fits.open(os.path.join(EXT, "mss1", "shadow", "repo", "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; c = {k: np.array(d[m]).astype(float) for k, m in dict(ra="RA", de="DEC", z="Z", lm="LOGMSTAR", fl="Z_ASSIGNED_FLAG", ap="APP_MAG_R").items()}; c["ms"] = (c["fl"] == 0) | (c["fl"] == -1); return c
def distance(z):
    """angular distance, Mpc, flat 0.3/0.7, H0 70, own sum"""
    g = np.linspace(0, 1, 20001); f = 1 / np.sqrt(.3 * (1 + g) ** 3 + .7); s = np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(g))] * 299792.458 / 70; return np.interp(z, g, s) / (1 + z)
def kids_sky():
    S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; U = np.unpackbits(S["U"])[:np.prod(S["Ushape"])].reshape(S["Ushape"]).astype(bool)
    def on(r, d):
        i, j = np.floor((r - 120) / .1).astype(int), np.floor((d + 7) / .1).astype(int); k = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); a = np.zeros(len(r), bool); a[k] = H[i[k], j[k]] & U[np.minimum(((r[k] - 120) / .01).astype(int), U.shape[0] - 1), np.minimum(((d[k] + 7) / .01).astype(int), U.shape[1] - 1)]; return a
    return on
def decade_sky(c):
    """KWH2B's sky for random points: fine cells of 0.02 degrees with a source, usable, in cells of 0.1 degree with a DESI target within 0.15 degrees; kept in second_work"""
    f = os.path.join(WORK, "decade_sky.npz")
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(UP, "KWH2B_blind_light_on_a_second_sky")); import kwh2b_lib as K; D = K.Decade(); TD = cKDTree(uv(c["ra"], c["de"])); A, B = np.nonzero(D.M); near = TD.query(uv(95 + (A + .5) * .1, D.d0 + (B + .5) * .1), distance_upper_bound=np.radians(.15))[0] < 1; G = D.M.copy(); G[A[~near], B[~near]] = False; np.savez_compressed(f, F=D.F & np.repeat(np.repeat(G, 5, 0), 5, 1), d0=D.d0)
    q = np.load(f); F, d0 = q["F"], float(q["d0"])
    def on(r, d): i, j = np.floor(((r - 95) % 360) / .02).astype(int), np.floor((d - d0) / .02).astype(int); k = (j >= 0) & (j < F.shape[1]) & (i < F.shape[0]); a = np.zeros(len(r), bool); a[k] = F[i[k], j[k]]; return a
    return on
def lane(nm, c):
    if nm == "clf5b":
        sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock", "blind")); import b_shear as B; Z = np.load(os.path.join(EXT, "clf5_blind", "lens.npz")); o = {k: Z[k] for k in ("ra", "de", "z", "lm", "ap")}; o["pt"] = np.load(os.path.join(EXT, "clf5_blind", "patch.npz"))["pat"]; q = B.patches(o["ra"], o["de"]); o["patch"] = lambda r, d: B.patch(q, r, d); o["on"] = kids_sky(); o["rad"] = 2 * np.sin(.15 / distance(o["z"]))
    elif nm == "clf5":
        Z = np.load(os.path.join(EXT, "clf5", "lenses.npz")); o = {k: Z[k] for k in ("ra", "de", "z", "lm")}; o["ap"] = c["ap"][Z["h"]]; o["pt"] = np.load(os.path.join(EXT, "clf5", "sums.npz"))["pt"]; T = clf5_patches(o["ra"], o["de"], Z["fresh"]); o["patch"] = lambda r, d: T.query(uv(r, d))[1]; o["on"] = kids_sky(); o["rad"] = .3 / distance(o["z"])
    else:
        Z = np.load(os.path.join(EXT, "kwh2b", "lens.npz")); o = {k: Z[k] for k in ("ra", "de", "z", "lm", "pt")}; o["ap"] = c["ap"][Z["h"]]; T = cKDTree(kmeans2(uv(o["ra"], o["de"]), 200, iter=60, minit="++", seed=7)[0]); o["patch"] = lambda r, d: T.query(uv(r, d))[1]; o["on"] = decade_sky(c); o["rad"] = .3 / distance(o["z"])
    return o
def clf5_patches(ra, de, fr):
    """CLF5's 200 patches were made from its old random points: those are drawn again, with its own seed and in its own order (clf5_shear.py), only to find the middles of the patches"""
    f = os.path.join(WORK, "clf5_middles.npy")
    if not os.path.exists(f):
        n = len(ra); sky = np.load(os.path.join(EXT, "fsk1", "sky.npz")); U = np.unpackbits(sky["U"])[:np.prod(sky["Ushape"])].reshape(sky["Ushape"]).astype(bool); R0, D0, CC, cc = (float(sky[k]) for k in ("R0", "D0", "C", "c")); rng = np.random.default_rng(55); X = np.zeros((40, n, 2))
        for v, mask in ((True, sky["FRESH"]), (False, sky["OLD"])):
            k = np.flatnonzero(fr == v); q = np.quantile(ra[k], np.linspace(0, 1, 21)); q[0], q[-1] = 0, 360; a, b = np.nonzero(mask); t = rng.integers(0, len(a), 60 * len(k) + 200000); r, d = R0 + (a[t] + rng.random(len(t))) * CC, D0 + (b[t] + rng.random(len(t))) * CC; g = U[((r - R0) / cc).astype(int), ((d - D0) / cc).astype(int)] & (rng.random(len(r)) < np.cos(np.radians(d))); r, d = r[g], d[g]; pl, pr = (np.clip(np.searchsorted(q, x, side="right") - 1, 0, 19) for x in (ra[k], r))
            for p in range(20): w = k[pl == p]; pool = np.flatnonzero(pr == p); X[:, w] = np.c_[r, d][rng.choice(pool, (40, len(w)))]
        np.save(f, kmeans2(uv(*X.reshape(-1, 2)[rng.permutation(40 * n)[:60000]].T), 200, iter=40, minit="++", seed=3)[0])
    return cKDTree(np.load(f))
