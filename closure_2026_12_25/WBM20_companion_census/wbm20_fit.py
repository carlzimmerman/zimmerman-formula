"""WBM20 step 4: the population of companions of wide-pair stars, and Gaia's power to see them apart, fitted to the census (positions and brightness only).
Companions per star = F0 (m/0.6)^al x (s/5 kAU)^c x normal law of log P (mu, sd) x mass ratios q^ga plus a share tw of near twins (q > 0.9), orbits under STAB x the pair's separation.
Seen as a star of its own if the brightness difference is below lim = k0 + k1 log2(angle / 1 arcsec), softened by w. argv: fit
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_versus import *
from scipy.optimize import least_squares
from scipy.special import ndtr
NAMES = ("F0", "al", "c", "mu", "sd", "ga", "tw", "k0", "k1", "w")
START = np.array([.33, .5, .0, 5.0, 1.8, .3, .08, 3., 2.5, .8]); LOW = np.array([.05, -1, -.6, 3., .6, -.9, 0, -1, .3, .2]); UP = np.array([1.5, 2, .6, 6.5, 4, 3, .5, 8, 8, 3.])
PRI = {3: (4.9, .6), 4: (1.9, .5)}                                     # the short orbits are out of the census's sight: log P keeps to the known stars (Raghavan 2010: 5.03 and 2.28; red dwarfs, Winters 2019: shorter and narrower)
EB = [np.array(x, float) for x in ((0, 60, 100, 150, 200, 250, 350, 500), (30, 60, 100, 200, 300, 500, 1000), (0, 1, 2.5, 4, 6, 9), (.1, .4, .7, 3), (2, 4.5, 11, 30))]
SH = tuple(len(x) - 1 for x in EB); RMIN, GMAX, STAB = .6, 19.5, .2


def bins(d, a, dG, m, s, ok):
    I = [np.digitize(x, e) - 1 for x, e in zip((d, a, dG, m, s), EB)]; ok = ok & np.all([(i >= 0) & (i < n) for i, n in zip(I, SH)], 0)
    return np.where(ok, np.ravel_multi_index([np.clip(i, 0, n - 1) for i, n in zip(I, SH)], SH), -1)


class Sky:
    """made-up companions of the real stars, drawn evenly in ln a and q; the population is put on as weights"""
    def __init__(self, d, m, MG, s, n, seed=1, alo=2., ahi=6000.):
        g = np.random.default_rng([20, seed]); i = g.integers(0, len(d), n); self.i = i; self.d, self.m, self.s, self.MG = d[i], m[i], s[i], MG[i]; self.la = g.uniform(np.log(alo), np.log(ahi), n); self.a = np.exp(self.la); self.q = g.uniform(.1, 1, n)
        self.norm = len(d) / n * np.log(ahi / alo) * .9; self.lP = np.log10(np.sqrt(self.a ** 3 / (self.m * (1 + self.q))) * 365.25); self.e = .95 * g.random(n) ** .7; M = g.uniform(0, 2 * np.pi, n); E = M.copy()
        for _ in range(25): E = E - (E - self.e * np.sin(E) - M) / (1 - self.e * np.cos(E))
        x, y = np.cos(E) - self.e, np.sqrt(1 - self.e ** 2) * np.sin(E); o, ci = g.uniform(0, 2 * np.pi, n), g.uniform(-1, 1, n); self.r = self.a * np.hypot(x * np.cos(o) - y * np.sin(o), (x * np.sin(o) + y * np.cos(o)) * ci)
        self.mg2 = RC1.mg_of_mass_ext(self.q * self.m); self.dG = self.mg2 - self.MG; self.rho = self.r / self.d; self.G2 = self.mg2 + 5 * np.log10(self.d / 10)

    def rate(self, p):
        """companions each draw stands for"""
        F0, al, c, mu, sd, ga, tw = p[:7]; f = F0 * (self.m / .6) ** al * (self.s / 5) ** c * np.exp(-.5 * ((self.lP - mu) / sd) ** 2) / (sd * np.sqrt(2 * np.pi)) * 1.5 / np.log(10)
        g = (1 - tw) * (ga + 1) * self.q ** ga / (1 - .1 ** (ga + 1)); return self.norm * f * (g + tw * 10 * (self.q > .9)) * (self.a < STAB * self.s * 1e3)

    def seen(self, p): return ndtr((p[7] + p[8] * np.log2(np.maximum(self.rho, 1e-3)) - self.dG) / p[9])


def data():
    D, C = load(); D, T, DG = once(D, C); a, q, mh, MG = qs(D, T, DG); d, s = np.repeat(D["d"], 2), np.repeat(D["s"], 2); m, M = np.stack([D["M1"], D["M2"]], 1).ravel(), MG.ravel(); T, DG, a = T.ravel(), DG.ravel(), a.ravel() * 1e3
    ok = np.isfinite(T) & (T > RMIN) & (DG + M + 5 * np.log10(d / 10) < GMAX); k = bins(d, np.nan_to_num(a), np.nan_to_num(DG, nan=-9), m, s, ok); return d, m, M, s, np.bincount(k[k >= 0], minlength=int(np.prod(SH)))


def model(Y, p, k): return np.maximum(np.bincount(k[k >= 0], weights=(Y.rate(p) * Y.seen(p))[k >= 0], minlength=int(np.prod(SH))).reshape(SH), 1e-9)


def dev(n, u): return np.sign(n - u) * np.sqrt(np.maximum(2 * (u - n + n * np.log(np.maximum(n, 1e-9) / u)), 0))


if __name__ == "__main__":
    d, m, M, s, N = data(); Y = Sky(d, m, M, s, 1_500_000); k = bins(Y.d, Y.r, Y.dG, Y.m, Y.s, (Y.rho > RMIN) & (Y.G2 < GMAX)); n = N.reshape(SH); print("stars", len(d), "companions in the census bins", N.sum())

    def res(p):
        u = model(Y, p, k); r = [dev(n.sum(x), u.sum(x)).ravel() for x in ((3, 4), (2, 4), (0, 2, 3))]; return np.concatenate([r[0], r[1] * .5, r[2] * .5, [(p[i] - a) / b for i, (a, b) in PRI.items()]])
    r = least_squares(res, START, bounds=(LOW, UP), x_scale=np.maximum(abs(START), .1), diff_step=.02); C = np.linalg.inv(r.jac.T @ r.jac); e = np.sqrt(np.diag(C)); u = model(Y, r.x, k)
    for a, b, c in zip(NAMES, r.x, e): print("  %-3s %+.3f +- %.3f" % (a, b, c))
    n1, u1 = n.sum((3, 4)), u.sum((3, 4)); g = u1 > 3; print("fit: chi2 %.0f in %d bins of distance x size x brightness" % ((dev(n1, u1)[g] ** 2).sum(), g.sum())); np.savez(OUT / "fit.npz", p=r.x, C=C)

    def show(t, ax, i=None):
        A, U = n.sum(ax), u.sum(ax); print(t)
        for x, y in zip(np.atleast_2d(A), np.atleast_2d(U)): print("    ", "  ".join("%4d/%6.1f" % z for z in zip(x, y)))
    show("census / fit: rows distance (0, 60, 100, 150, 200, 250, 350, 500 pc), columns size (30, 60, 100, 200, 300, 500, 1000 au)", (2, 3, 4)); show("rows size, columns brightness difference (0, 1, 2.5, 4, 6, 9)", (0, 3, 4)); show("star mass (0.1, 0.4, 0.7, 3)", (0, 1, 2, 4)); show("the pair's separation (2, 4.5, 11, 30 kAU)", (0, 1, 2, 3))
    h = ~(np.isin(np.arange(len(Y.d)), np.flatnonzero(Y.rho > 0)) & False); w = Y.rate(r.x); un = w * (1 - Y.seen(r.x) * (Y.G2 < 20.5))
    print("companions per 100 stars: all from 2 au", round(100 * w.sum() / len(d), 1), "| not seen as a star of their own, by distance and orbit size (2-10, 10-30, 30-100, 100-300, 300+ au)")
    for lo, hi in ((0, 100), (100, 175), (175, 250), (250, 350), (350, 500)): t = (Y.d >= lo) & (Y.d < hi); print("   %3d-%3d pc" % (lo, hi), " ".join("%5.1f" % (100 * un[t & (Y.a >= x) & (Y.a < y)].sum() / ((d >= lo) & (d < hi)).sum()) for x, y in ((2, 10), (10, 30), (30, 100), (100, 300), (300, 6000))))
