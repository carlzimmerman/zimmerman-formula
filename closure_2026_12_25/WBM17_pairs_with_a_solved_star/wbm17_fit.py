"""WBM17: the whole spread of scaled speeds, fitted at once. Three free numbers: beta (0 Newton, 1 the law's boost), k (one scale for all pairs, held by the strong ones), h (share of pairs with a star not solved).
Templates come from made-up skies on the same pairs, clean and with a hidden star in every pair, at four boosts.
  wbm17_fit.py templates FOOT BOOST(0..3) NREP   |   wbm17_fit.py power FOOT TRUTH(0|1) n SEED [name=value ...]"""
import sys, time
from wbm17_lib import *
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter1d
BET = np.array([-1., 0., 1., 2.]); YE = np.array([0, .35, .7, 1.2, 2, 4, 10, 1e9]); LX = np.linspace(-4.5, 2.5, 141); DX = LX[1] - LX[0]; MAIN = dict(smin=2., errmax=.15, pmax=1e9)


def lawof(ft, beta): return None if beta == 0 else (1 + beta * (W.TARGET[ft] - 1), W.A0[ft])


def cls(D, ft): return np.digitize(D["gN"] / W.A0[ft], YE) - 1


def templates(ft, jb, nrep):
    D = pairs(**MAIN); c = corners(1, seed=0) * 0 + np.array(__import__("json").loads((OLD / "wbm8_fit.json").read_text())["main"]["c"]); k = cls(D, ft); H = np.zeros((2, 7, 140))
    for h in (0, 1):
        for part, reps in ((k < 4, nrep), (k >= 4, max(nrep // 5, 3))):
            E = cut(D, part); E["L"] = tuple(x[part] for x in D["L"]); ke = k[part]; al = W.alpha_of(E["s"], c[0])
            for r in range(reps):
                v = made(E, al, 50000 + 1000 * jb + 100 * h + r + (500000 if ft == "alt" else 0), lawof(ft, BET[jb]), f=float(h)); x = np.log(np.hypot(v[:, 0], v[:, 1]) / E["vc"]); ok = np.isfinite(x); H[h] += np.histogram2d(ke[ok], np.clip(x[ok], -4.49, 2.49), [np.arange(8), LX])[0]
    H = gaussian_filter1d(H, 1.2, axis=2, mode="nearest") + 1e-3; np.save(OUT / ("templ_%s_%d.npy" % (ft, jb)), H / H.sum(2, keepdims=True) / DX)


class Fit:
    def __init__(self, ft):
        self.ft = ft; T = np.array([np.load(OUT / ("templ_%s_%d.npy" % (ft, j))) for j in range(4)]); self.lT = np.log(T); self.mid = .5 * (LX[1:] + LX[:-1])
        # smooth in beta: cubic through the four boosts, in log density
        self.cf = np.tensordot(np.linalg.inv(np.vander(BET, 4, increasing=True)), self.lT, 1)

    def dens(self, beta): return np.exp(sum(self.cf[j] * beta ** j for j in range(4)))

    def nll(self, p, x, k):
        beta, kap, h = p; T = self.dens(np.clip(beta, -1.5, 2.5)); d = (1 - h) * T[0] + h * T[1]; u = np.clip((x - kap - self.mid[0]) / DX, 0, 138.999); i = u.astype(int); w = u - i; q = (1 - w) * d[k, i] + w * d[k, i + 1]; return -np.log(np.maximum(q, 1e-9)).sum() + 5e3 * max(0, -h) ** 2 + 5e3 * max(0, h - .9) ** 2 + 1e3 * max(0, abs(beta - .5) - 1.9) ** 2

    def __call__(self, D, v):
        x = np.log(np.hypot(v[:, 0], v[:, 1]) / D["vc"]); ok = np.isfinite(x); x, k = np.clip(x[ok], -4.4, 2.4), cls(D, self.ft)[ok]; best = min((minimize(self.nll, (b, 0., .1), args=(x, k), method="Nelder-Mead", options=dict(initial_simplex=[(b, 0, .1), (b + .4, 0, .1), (b, .05, .1), (b, 0, .2)], xatol=1e-3, fatol=1e-2, maxiter=400)) for b in (0., 1.)), key=lambda r: r.fun); return best.x, best.fun


if __name__ == "__main__":
    m, ft = sys.argv[1:3]
    if m == "templates": templates(ft, int(sys.argv[3]), int(sys.argv[4]))
    if m == "power":
        tr, n, sd = float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); kw = dict(a.split("=") for a in sys.argv[6:]); shp = kw.pop("shape", "main"); eok = float(kw.pop("shift", 0)); kw = {a: float(b) for a, b in kw.items()}; D = pairs(**MAIN); F = Fit(ft); c = corners(n, seed=77 + sd); o = []; g = []
        for i in range(n):
            al = (W.alpha_of(D["s"], c[i]) + eok) if shp == "main" else W.alpha_pub(D["s"], (1.30, 1.32, 1.17)); v = made(D, al, 900000 + 1000 * sd + i, lawof(ft, tr), **kw); o.append(F(D, v)[0]); g.append(readings(D, v)[ft])
        o, g = np.array(o), np.array(g); print("%s truth %.0f %-28s beta %.2f +- %.2f (each %.2f)  scale %.3f  hidden %.3f +- %.3f | registered gamma %.3f (each %.3f)" % (ft, tr, " ".join(sys.argv[6:]), o[:, 0].mean(), o[:, 0].std(ddof=1) / np.sqrt(n), o[:, 0].std(ddof=1), o[:, 1].mean(), o[:, 2].mean(), o[:, 2].std(ddof=1), g.mean(), g.std(ddof=1)))
