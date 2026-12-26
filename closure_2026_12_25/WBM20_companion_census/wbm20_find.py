"""WBM20 step 1: every wide pair with all its resolved companions, none thrown out. No speed is printed or kept; the search uses motions only to ask whether a star is bound.
argv: pairs  all pairs of stars G < 17, 2 to 30 thousand au apart, bound by the finder's limit, whatever else is near them
      extra  as third, around the stars of the reading's pairs that `pairs` does not hold
      third [SHIFT]  every star of the full table (to G = 23) within 2 thousand au of either star of such a pair, parallax and motion alike; SHIFT in degrees: the same around moved places (chance)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
np.seterr(all="ignore")
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM17_pairs_with_a_solved_star")); import wbm17_lib as L
B, P = L.B, L.P; OUT = REPO / "_external_data" / "wbm20"; AS = 206264.806
COLS = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "b")
LIM = .44428                                                           # motion of a bound pair of 5 suns: LIM p^1.5 th^-0.5 mas/yr


def full():
    z = np.load(B.SIDE / "stage_A.npz"); S = {k: z[k] for k in COLS}; S["source_id"] = z["source_id"]; return S


def vec(ra, de): r, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)


def pairs(S):
    q = np.flatnonzero((S["phot_g_mean_mag"] < 17) & (S["parallax"] > 25 * S["parallax_error"]) & (abs(S["b"]) > 15)); p, e = S["parallax"][q].astype(float), S["parallax_error"][q].astype(float); G = S["phot_g_mean_mag"][q]; X = vec(S["ra"][q], S["dec"][q]); mu = np.stack([S["pmra"][q], S["pmdec"][q]], 1).astype(float); em = np.hypot(S["pmra_error"][q], S["pmdec_error"][q]).astype(float) / 2 ** .5; print("stars G < 17:", len(q), flush=True)
    T = cKDTree(X, leafsize=32, balanced_tree=False, compact_nodes=False); I, J = [], []
    for c in np.array_split(np.argsort(p), 60):                       # by distance, so that one radius fits a part
        h = T.query_ball_point(X[c], 30. * p[c] / AS * 1.02, workers=3); i = np.repeat(c, [len(x) for x in h]); j = np.concatenate([np.asarray(x, int) for x in h]); k = (G[i] < G[j]) | ((G[i] == G[j]) & (i < j)); i, j = i[k], j[k]; th = np.linalg.norm(X[i] - X[j], axis=1) * AS; pm = (p[i] / e[i] ** 2 + p[j] / e[j] ** 2) / (e[i] ** -2 + e[j] ** -2)
        k = (th > 2 * pm) & (th < 30 * pm) & (abs(p[i] - p[j]) < np.where(th < 4, 6, 3) * np.hypot(e[i], e[j])) & (np.hypot(*(mu[i] - mu[j]).T) < LIM * pm ** 1.5 * th ** -.5 + 2 * np.hypot(em[i], em[j])); I.append(q[i[k]]); J.append(q[j[k]])
    i, j = np.concatenate(I), np.concatenate(J); print("pairs 2 to 30 thousand au, nothing thrown out:", len(i)); n = np.bincount(np.r_[i, j], minlength=len(S["ra"])); print("stars in one, two, more pairs:", [(n == k).sum() for k in (1, 2)], (n > 2).sum()); np.savez(OUT / "pairs.npz", i=i, j=j)


def third(S, shift=0., st=None, name=None):
    if st is None: z = np.load(OUT / "pairs.npz"); st = np.unique(np.r_[z["i"], z["j"]])
    p, e = S["parallax"].astype(float), S["parallax_error"].astype(float); ra, de = S["ra"][st].astype(float), S["dec"][st].astype(float)
    if shift: ra = (ra + shift / np.cos(np.radians(de))) % 360
    X = vec(ra, de); T = cKDTree(X); r = float(2. * p[st].max() / AS); H, C, D = [], [], []; pc = np.quantile(p[st], [0, .5, .9, .99, .999, 1])  # near stars need wide circles: do them in slices
    for lo, hi in zip(pc[:-1], pc[1:]):
        u = np.flatnonzero((p[st] >= lo) & (p[st] <= hi)); T = cKDTree(X[u]); R = 2. * hi / AS; near = np.flatnonzero((p > lo * .6 - 1) & (p < hi * 1.4 + 3))
        for c in np.array_split(near, max(1, len(near) // 2_000_000)):
            Y = vec(S["ra"][c], S["dec"][c]); h = T.query_ball_point(Y, R, workers=3); m = np.array([len(x) for x in h]);
            if not m.sum(): continue
            k = np.repeat(np.arange(len(c)), m); v = np.concatenate([np.asarray(x, int) for x in h if len(x)]); th = np.linalg.norm(Y[k] - X[u[v]], axis=1) * AS; a, b = st[u[v]], c[k]; q = (a != b) & (th < 2. * p[a]) & (th > .05); a, b, th = a[q], b[q], th[q]
            q = abs(p[a] - p[b]) < np.where(th < 4, 6, 3) * np.hypot(e[a], e[b]); a, b, th = a[q], b[q], th[q]; dm = np.hypot(S["pmra"][a] - S["pmra"][b], S["pmdec"][a] - S["pmdec"][b]); lim = LIM * p[a] ** 1.5 * th ** -.5 + 2 * np.maximum(np.hypot(S["pmra_error"][a], S["pmra_error"][b]), np.hypot(S["pmdec_error"][a], S["pmdec_error"][b])); q = dm < lim; H.append(a[q]); C.append(b[q]); D.append(th[q])
        print("parallax %.2f to %.2f done" % (lo, hi), flush=True)
    a, b, th = map(np.concatenate, (H, C, D)); k = np.unique(np.stack([a, b], 1), axis=0, return_index=True)[1]; a, b, th = a[k], b[k], th[k]; print("shift %.1f: companions within 2 thousand au:" % shift, len(a), "around", len(np.unique(a)), "of", len(st), "stars"); np.savez(OUT / ("third%s.npz" % (name or ("" if not shift else "_%+.0f" % shift))), host=a, comp=b, th=th)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True); S = full()
    if sys.argv[1] == "pairs": pairs(S)
    elif sys.argv[1] == "extra":                                           # the stars of the reading's pairs that are not in pairs.npz (close pairs; pairs outside the search's cuts)
        sys.path.insert(0, str(HERE.parent / "WBM18_a_reading_without_orbit_shapes")); from wbm18_known import sample; z = np.load(OUT / "pairs.npz"); ids = S["source_id"]; o = np.argsort(ids); P2 = [np.stack([D["id1"], D["id2"]], 1) for D in map(sample, ("old", "solved", "new"))]; P2 = np.unique(np.concatenate(P2), axis=0); at = o[np.searchsorted(ids, P2, sorter=o)]; assert np.array_equal(ids[at], P2); np.savez(OUT / "pairs_read.npz", i=at[:, 0], j=at[:, 1]); third(S, 0., np.setdiff1d(at.ravel(), np.r_[z["i"], z["j"]]), "_extra")
    else: third(S, float(sys.argv[2]) if len(sys.argv) > 2 else 0.)
