"""The forecast of every galaxy, the measured number with its error, the words."""
from sample import *
from scipy.interpolate import PchipInterpolator
import pickle

SHARE = {4: 0.41536, 1.5: 0.36658}                   # stars inside a sphere of Re
SYS = 0.02
REAL = {"main": 0.78, "kind": 0.70}


def split(y, Rkpc, foot, n=4):
    """dynamical mass inside Re of a lone galaxy -> x, u, log ordinary mass, by the law"""
    a0 = A0[foot]
    e = G * 10 ** y / Rkpc ** 2 / a0
    D = np.maximum(D0, e / (1 + e)) + EPS * e
    M = (10 ** y - D * a0 * Rkpc ** 2 / G) / SHARE[n]
    V = (G * M * a0) ** 0.25
    return Rkpc / np.sqrt(G * M / a0), V / a0, np.log10(M)


class Forecast:
    def __init__(self):
        self.g = pickle.load(open(os.path.join(OUT, "grid.pkl"), "rb"))
        t = np.load(os.path.join(OUT, "rates.npy"))
        self.ls, self.rate = np.log(t[:, 0]), dict(main=np.log(t[:, 1]), kind=np.log(t[:, 2]))
        self.zrate = np.log(t[:, 3:])

    def gam(self, sig, kind, zone=None):
        y = self.rate[kind] if zone is None else self.zrate[:, zone]
        return np.interp(np.log(sig), self.ls, y)

    def table(self, kind, n, x, u, lg):
        """F and F_s of the whole effect, mean over the times"""
        q = self.g[(kind, n)]
        lx = np.clip(np.log(x), q["x"][0], q["x"][-1])
        lu = np.clip(np.log(u), q["u"][0], q["u"][-1])
        lg = np.clip(lg, q["g"][0], q["g"][-1])
        A = PchipInterpolator(q["x"], q["F"].mean(3), axis=0)(lx)          # galaxies, u, rate, 2
        out = np.empty((len(x), 2))
        for i in range(len(x)):
            B = PchipInterpolator(q["u"], A[i], axis=0)(lu[i])             # rate, 2
            for k in range(2):
                out[i, k] = np.interp(lg[i], q["g"], B[:, k])
        return out

    def of(self, kind, foot, y, Rkpc, sig, n=4, zone=None):
        x, u, M = split(y, Rkpc, foot, n)
        return REAL[kind] * self.table(kind, n, x, u, self.gam(sig, kind, zone))


class Measure:
    """fit on lone galaxies, mean of the galaxies inside about it"""

    def __init__(self, g, lone, ins, key="mfl", colour=True, own=False, sysidx=None):
        self.g, self.l, self.i = g, np.asarray(lone), np.asarray(ins)
        sysidx = g["sys"][self.i] if sysidx is None else sysidx
        cols = lambda idx, s: at_distance(g, idx, s, own)
        L, R, z, _ = cols(self.l, None)
        self.Xl = design(L, R, g["col"][self.l], g["n"][self.l], g["q"][self.l], z, colour)
        L, R, z, d = cols(self.i, sysidx)
        self.Xi = design(L, R, g["col"][self.i], g["n"][self.i], g["q"][self.i], z, colour)
        self.R = 10 ** R
        self.yl = g[key][self.l].copy()
        self.yi = g[key][self.i] + (d if key != "s2" else 0)
        self.cl = sysidx
        self.b, self.s = fit(self.Xl, self.yl)

    def expected(self):
        return self.Xi @ self.b

    def value(self, sel=None):
        r = self.yi - self.Xi @ self.b
        return mean_clipped(r if sel is None else r[sel], self.s)

    def error(self, nb=1000, seed=5, sel=None):
        """one spread of the value over redraws of clusters (whole) and lone galaxies; sel: list of subsets"""
        rng = np.random.default_rng(seed)
        sels = [np.arange(len(self.i))] if sel is None else sel
        u, inv = np.unique(self.cl, return_inverse=True)
        out = np.empty((nb, len(sels)))
        for k in range(nb):
            w = np.bincount(rng.integers(0, len(self.l), len(self.l)), minlength=len(self.l)).astype(float)
            b, s = fit(self.Xl, self.yl, w, start=(self.b, self.s))
            c = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u)).astype(float)[inv]
            r = self.yi - self.Xi @ b
            for j, q in enumerate(sels):
                out[k, j] = mean_clipped(r[q], s, c[q])[0]
        e = np.nanstd(out, axis=0)
        return e[0] if sel is None else e


def word(d, err, fm, fk):
    """d, own error, main and kind forecast -> the page's word (its order), and the three distances in errors"""
    e = np.hypot(err, SYS)
    a, b, c = (fm - d) / e, (fk - d) / e, d / e
    if a >= 5 and b >= 3:
        w = "RULED OUT"
    elif a >= 3:
        w = "STRAINED"
    elif c >= 3 and b < 3:
        w = "SEEN"
    else:
        w = "CANNOT TELL"
    return w, a, b, c
