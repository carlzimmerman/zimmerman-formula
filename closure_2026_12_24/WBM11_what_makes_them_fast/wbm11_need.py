"""WBM11: which factor k on the stated errors do the SPEEDS of the strong pairs ask for?  ln of the middle speed in seven steps of (error / orbital speed), against made-up pairs with errors times k and hidden stars as let through (or none).
One free level for each list (masses, distances), one k^2 for all."""
from wbm11_slip import *
KN = np.array([1., 1.25, 1.5, 1.75, 2.]); POP = {"central": "C", "more": "HI", "fewer": "LO", "none": None}


class Need:
    def __init__(self, ls, which="central", n=10, seed=11):
        S = np.load(os.path.join(OUT, "stars.npz")); self.P = {}; self.Y, self.i, self.use, self.A = {}, {}, {}, {}; self.sl, self.pool = track(), clean_pool(); self.which = which; self.pop = RC1.pop_of(POP[which] or "C"); g = np.random.default_rng(seed); self.cores = {}
        for l in ls:
            p = load(l, S); self.P[l] = p = cutout(p, p["strong"]); c = np.concatenate([p["st"]["ruwe" + m] for m in "12"]); self.cores[l] = np.minimum(c[np.isfinite(c)], 1.05); i = np.digitize(p["ratio"], STEP); self.i[l] = i; self.use[l] = [j for j in range(1, 8) if (i == j).sum() > 200]
            self.Y[l] = np.array([np.mean([self.mid(l, self.draw(l, k, g)) for _ in range(n)], 0) for k in KN]); self.A[l] = np.array([np.polyfit(KN ** 2, self.Y[l][:, j], 2) for j in range(len(self.use[l]))])

    def draw(self, l, k, g): return make_slip(self.P[l], k, self.pool, g, self.pop, self.sl, self.cores[l], self.which != "none")["s"]

    def mid(self, l, s, w=None):
        x = np.log(np.maximum(s, 1e-3)); o = []
        for j in self.use[l]:
            k = self.i[l] == j
            if w is None: o.append(np.nanmedian(x[k]))
            else: q = np.argsort(x[k]); c = np.cumsum(w[k][q]); o.append(x[k][q][np.searchsorted(c, c[-1] / 2)])
        return np.array(o)

    def fit(self, D, E):
        """D[l]: measured ln middles, E[l]: their errors. k^2 on a grid with the level of each list free -> k^2, chi2, degrees, levels"""
        x = np.linspace(0, 6, 601); c = np.zeros(len(x)); L = {}
        for l in D: r = D[l][:, None] - np.array([np.polyval(a, x) for a in self.A[l]]); w = E[l][:, None] ** -2; L[l] = (r * w).sum(0) / w.sum(0); c += ((r - L[l]) ** 2 * w).sum(0)
        m = int(np.argmin(c)); return x[m], c[m], sum(len(D[l]) for l in D) - len(D) - 1, {l: round(float(L[l][m]), 3) for l in D}

    def errors(self, l, s, g, n=40): return np.std([self.mid(l, s, g.exponential(size=len(s))) for _ in range(n)], axis=0, ddof=1)
