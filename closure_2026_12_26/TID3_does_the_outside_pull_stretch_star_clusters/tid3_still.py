"""TID3, a check of the physics on the processor (float64, own code for the pull): star clusters in MOND's uneven pull (AQUAL, canonical, at the Sun's distance) WITHOUT tide and turning. Born in balance they must stay drawn out along x by sqrt(1+L) = 1.150; born round they must move toward it. No real data.
python3 -B -W ignore tid3_still.py <part> ; python3 -B tid3_still.py sum -> tid3_still.out"""
import glob, os, sys, numpy as np
HERE3 = os.path.dirname(os.path.abspath(__file__)); BIG3 = os.path.join(HERE3, "..", "..", "_external_data", "tid3"); G = 4.30091e-3; X0 = 27.2e-3 ** 2 * 8178 / (9.3603e-11 * 3.0857e16 / 1e6); MU, L = X0 / (1 + X0), 1 / (1 + X0); S = G / MU / (1 + L) ** .5
def pull(x, m, e2=.05 ** 2): d = x[None] - x[:, None]; d[..., 0] /= 1 + L; q = d[..., 0] ** 2 * (1 + L) + d[..., 1] ** 2 + d[..., 2] ** 2 + e2; w = m[None] * q ** -1.5; return S * np.einsum("ij,ijk->ik", w, d)
def born(n, b, balance, g):
    m = np.full(n, .7); M = m.sum(); r = np.minimum(b / np.sqrt(g.random(n) ** (-2 / 3) - 1), 10 * b); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(g.normal(size=(n, 3))); x = r[:, None] * u(); z = np.zeros(n); k = np.ones(n, bool)
    while k.any(): a, c = g.random(k.sum()), .1 * g.random(k.sum()); ok = c < a * a * (1 - a * a) ** 3.5; i = np.flatnonzero(k)[ok]; z[i] = a[ok]; k[i] = False
    s = S if balance else S * ((1 + L) ** .5 + 2) / 3; v = (z * np.sqrt(2 * s * M) * (r * r + b * b) ** -.25)[:, None] * u()
    if balance: x[:, 0] *= (1 + L) ** .5
    return x - x.mean(0), v - v.mean(0), m
def long(x):
    """axis ratio x to z and y to z, from the stars in the inner half: the stretch that makes mean cos 2a vanish"""
    o = []
    for u in (0, 1):
        x_ = x - np.median(x, 0); lo, hi = .5, 2.
        for _ in range(30): f = (lo * hi) ** .5; p, q = x_[:, u] / f, x_[:, 2]; r2 = p * p + q * q; k = r2 < np.median(r2); c = ((p[k] ** 2 - q[k] ** 2) / r2[k]).mean(); lo, hi = (f, hi) if c > 0 else (lo, f)
        o.append(f)
    return o
if __name__ == "__main__":
    if sys.argv[1] != "sum":
        w = int(sys.argv[2 - 1]); R = []
        for bal in (True, False):
            for j in range(6):
                g = np.random.default_rng([5, w, j, bal]); x, v, m = born(300, 1.5, bal, g); a = pull(x, m); dt = .02; row = [np.array(long(x))]
                for k in range(1, 6001):
                    v += .5 * dt * a; x += dt * v; a = pull(x, m); v += .5 * dt * a
                    if k % 1500 == 0: row.append(np.array(long(x)))
                R.append(np.r_[bal, np.ravel(row)])
        np.savez(os.path.join(BIG3, "still_%d.npz" % w), R=np.array(R))
    else:
        R = np.concatenate([np.load(f)["R"] for f in sorted(glob.glob(os.path.join(BIG3, "still_*.npz")))]); OUT = ["pull inside: outside pull %.2f a0, L %.3f, sqrt(1+L) %.3f; clusters of 300 stars, 210 suns, half inside 2.0 pc; no tide, no turning" % (X0, L, (1 + L) ** .5)]
        for bal in (1, 0):
            q = np.log(R[R[:, 0] == bal][:, 1:]).reshape(-1, 5, 2); OUT.append(("born in balance" if bal else "born round") + ", %d clusters: long axis over height at 0, 29, 59, 88, 117 million years: %s ; the other axis over height: %s" % (len(q), " ".join("%.3f+-%.3f" % (np.exp(a), b) for a, b in zip(q[:, :, 0].mean(0), q[:, :, 0].std(0) / len(q) ** .5)), " ".join("%.3f+-%.3f" % (np.exp(a), b) for a, b in zip(q[:, :, 1].mean(0), q[:, :, 1].std(0) / len(q) ** .5))))
        print("\n".join(OUT)); open(os.path.join(HERE3, "tid3_still.out"), "w").write("\n".join(OUT) + "\n")
