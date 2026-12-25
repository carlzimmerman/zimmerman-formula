"""WBM17 addendum B: how many made-up skies the comparison spreads need, judged on made-up skies only. The same random draws serve all four boosts.  make SET FOOT BOOST REPS | test REPS"""
import os, sys; os.environ.setdefault("WBM17_SHAPES", "own")
import wbm17_read as R
from wbm17_read import *
A = OUT / "mend"; A.mkdir(exist_ok=True)
def kepler(M, e):
    """WBM8's solver, the same steps, but each orbit stops once it no longer moves (1e-13)"""
    E = M + e * np.sin(M) / (1 - np.sin(M + e) + np.sin(M)); E = np.clip(np.where(np.isfinite(E), E, M), 0, 2 * np.pi); lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi); i = np.arange(len(M))
    for _ in range(40):
        x, ei = E[i], e[i]; f = x - ei * np.sin(x) - M[i]; n = f < 0; lo[i[n]] = x[n]; hi[i[~n]] = x[~n]; y = x - f / (1 - ei * np.cos(x)); y = np.where((y > lo[i]) & (y < hi[i]), y, .5 * (lo[i] + hi[i])); E[i] = y; i = i[np.abs(y - x) > 1e-13]
        if not len(i): break
    return E


W.kepler, kepler0 = kepler, W.kepler
def use(s, n): R.tfile = lambda row, ft, j: A / ("n%d_s%d_%s_%s_%d.npy" % (n, s, row, ft, j))
def common(row, ft, jb, nrep, off=0):
    """one set of spreads: nrep skies for every pair, weak or strong, the same draws for every boost"""
    D, o = setup(row); k = cls(D, ft); w = weights(D, o, ft); al = shape(D, o, None); H = np.zeros((2, 7, 140)); n = list(ROWS).index(row)
    for h in (0, 1):
        for r in range(nrep):
            v = made(D, al, 2 * 10 ** 9 + 10 ** 8 * off + 10 ** 6 * n + 10 ** 5 * (ft == "alt") + 10 ** 4 * h + r, lawof(ft, BET[jb]), f=float(h), **extra(o)); x = np.log(np.hypot(v[:, 0], v[:, 1]) / D["vc"]); ok = np.isfinite(x); H[h] += np.histogram2d(k[ok], np.clip(x[ok], -4.49, 2.49), [np.arange(8), LX], weights=w[ok])[0]
    H = gaussian_filter1d(H, 1.2, axis=2, mode="nearest") + 1e-3; np.save(R.tfile(row, ft, jb), H / H.sum(2, keepdims=True) / DX)
if __name__ == "__main__":
    if sys.argv[1] == "make": s, n = int(sys.argv[2]), int(sys.argv[5]); use(s, n); common("main", sys.argv[3], int(sys.argv[4]), n, s)
    else:
        n = int(sys.argv[2]); D, o = setup("main"); w = np.ones(len(D["s"]))
        for ft in ("can", "alt"):
            S = [made(D, shape(D, o, 300 + i), 3 * 10 ** 8 + i, lawof(ft, i % 2), f=FH) for i in range(12)]; b = []
            for s in (1, 2, 3): use(s, n); F = R.Fit2("main", ft); b.append([F(D, u, w)[0] for u in S])
            b = np.array(b); print(ft, "%d skies a spread: beta of twelve made-up skies from set to set, scatter" % n, b.std(0, ddof=1).round(2), "typical %.3f" % np.sqrt(b.var(0, ddof=1).mean()), "| Newton %.2f, law %.2f" % (b[:, ::2].mean(), b[:, 1::2].mean()))
