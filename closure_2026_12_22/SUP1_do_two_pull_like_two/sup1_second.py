"""SUP1 independent repeat of the measurement (after the main number was read): own shear estimator on the raw shapes with a tree search, own random points, errors by bootstrap over pairs instead of sky patches. Shares only cat.npz, the shapes and the sky mask with the main program."""
import os, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; import numpy as np; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(HERE, "..", "..", "_external_data"); T0 = time.time(); ED = np.array([100, 160, 250, 400, 630, 1000.]); L_ = []
def P(s): print(s, flush=True); L_.append(s)
zz = np.linspace(0, 2.5, 5001); chi = np.r_[0, np.cumsum(np.diff(zz) / np.sqrt(.3 * (1 + (zz[1:] + zz[:-1]) / 2) ** 3 + .7))] * 299792.458 / 70; X = lambda z: np.interp(z, zz, chi)
s = np.array(np.load(os.path.join(E, "fsk1", "legacy_north.npy"), mmap_mode="r")[:6]); s = s[:, (s[4] > 0) & (s[5] > .28)]; cx = X(s[5]); vec = lambda a, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]; T = cKDTree(vec(s[0], s[1])); P(f"tree on {s.shape[1]:,} sources")
KS = 4 * np.pi * 4.30091e-9 / 299792.458 ** 2 * 1e12          # G in Mpc (km/s)^2 / Msun; Msun/pc^2 per Mpc^-2 -> 1/Sigma_cr in pc^2/Msun with distances in Mpc
def sums(a, d, z):
    """per centre and ring: tangential, cross, weight, in Msun/pc^2"""
    out = np.zeros((len(a), 3, 5)); cl = X(z); DA = cl / (1 + z); v = vec(a, d)
    for i in range(0, len(a), 2000):
        k = slice(i, i + 2000); nb = T.query_ball_point(v[k], 1. / DA[k], workers=3); m = np.array([len(x) for x in nb]); I = np.repeat(np.arange(i, i + len(m)), m); J = np.concatenate([np.asarray(x, int) for x in nb]); g = s[5][J] > z[I] + .2; I, J = I[g], J[g]
        dx = (s[0][J] - a[I]) * np.cos(np.radians(.5 * (s[1][J] + d[I]))); dy = s[1][J] - d[I]; r2 = dx * dx + dy * dy; R = np.radians(np.sqrt(r2)) * DA[I] * 1e3; b = np.searchsorted(ED, R) - 1; g = (b >= 0) & (b < 5); I, J, dx, dy, r2, b = I[g], J[g], dx[g], dy[g], r2[g], b[g]
        isc = KS * DA[I] * (1 - cl[I] / cx[J]); c2, s2 = (dx * dx - dy * dy) / r2, 2 * dx * dy / r2; et = -(s[2][J] * c2 + SG * s[3][J] * s2); ex = s[2][J] * s2 - SG * s[3][J] * c2; w = s[4][J]; q = I * 5 + b
        for n, x in enumerate((w * isc * et, w * isc * ex, w * isc ** 2)): out[:, n] += np.bincount(q, x, len(a) * 5).reshape(-1, 5)
    return out
c = {k: v for k, v in np.load(os.path.join(E, "sup1", "cat.npz")).items()}; n = len(c["z"]); K = c["fz"].shape[1] // 2; pk = np.r_[0:4, K:K + 4]; fa, fd, fz = (c[k][:, pk] for k in ("fra", "fde", "fz")); best = None
for SG in (1, -1):
    S = sums(fa[:, ::4].ravel(), fd[:, ::4].ravel(), fz[:, ::4].ravel()); t = S.sum(0); P(f"sign {SG:+d} of the second shape number, some singles: {np.round(t[0] / t[2], 1)}"); best = (t[0].sum(), SG) if best is None or t[0].sum() > best[0] else best
SG = best[1]; sk = np.load(os.path.join(E, "fsk1", "sky.npz")); M = sk["FRESH"] | sk["OLD"]; a, b = np.nonzero(M); rng = np.random.default_rng(77); w = np.cos(np.radians(float(sk["D0"]) + (b + .5) * .1)); t = rng.choice(len(a), 12 * n, p=w / w.sum()); ra, rd = float(sk["R0"]) + (a[t] + rng.random(len(t))) * .1, float(sk["D0"]) + (b[t] + rng.random(len(t))) * .1; near, _ = T.query(vec(ra, rd)); g = near < np.radians(.02); rz = np.tile(c["z"], 12)[g]
Pp, Ss, Rr = sums(c["ra"], c["dec"], c["z"]), sums(fa.ravel(), fd.ravel(), fz.ravel()).reshape(n, 8, 3, 5), sums(ra[g], rd[g], rz); P(f"{time.time() - T0:.0f} s; random points {g.sum():,}")
rt = Rr.sum(0); rw = rt[2] / g.sum()                          # mean weight at a random point, for the dilution by cluster members
def Q(cnt, comp=0, rings=slice(None)):
    N = cnt.sum(); e = lambda x, N_: x[comp] / (rw * N_) - rt[comp] / rt[2]; p = e(np.tensordot(cnt, Pp, 1), N); y = sum(e(np.tensordot(cnt, Ss[:, 4 * m:4 * m + 4].sum(1), 1), 4 * N) for m in (0, 1)); return p, y
wt = np.array([.04, .09, .17, .27, .42]); p, y = Q(np.ones(n)); B = [Q(np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(400)]; q = np.array([(a_ @ wt) / (b_ @ wt) for a_, b_ in B]); P(f"pair by ring {np.round(p, 2)} +- {np.round(np.std([a_ for a_, _ in B], 0), 2)}; sum {np.round(y, 2)} +- {np.round(np.std([b_ for _, b_ in B], 0), 2)}"); P(f"Q = {(p @ wt) / (y @ wt):.3f}, bootstrap 68 per cent {np.percentile(q, 16):.2f} to {np.percentile(q, 84):.2f}, 95 per cent {np.percentile(q, 2.5):.2f} to {np.percentile(q, 97.5):.2f}; share of draws below the law's 0.77: {np.mean(q < .77):.3f}")
wi = np.r_[wt[:3], 0, 0]; qi = np.array([(a_ @ wi) / (b_ @ wi) for a_, b_ in B]); P(f"rings within 400 kpc: Q = {(p @ wi) / (y @ wi):.3f}, 68 per cent {np.percentile(qi, 16):.2f} to {np.percentile(qi, 84):.2f}; {time.time() - T0:.0f} s"); open("sup1_second.out", "w").write("\n".join(L_) + "\n")
