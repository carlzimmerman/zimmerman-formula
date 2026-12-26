"""WBM19: the law of orbit sizes of the outer orbits, from separations alone. Each system could have been seen from max(0.6 kAU, 5 times its inner separation) to 60 kAU; the likelihood is taken inside that range. Orbits a^-x, x changing at 5 and 15 kAU, up to 200 kAU, as in WBM3."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "WBM18_a_reading_without_orbit_shapes"))
from wbm19_table import *
import wbm18_lib as V
from scipy.optimize import minimize
rng = np.random.default_rng(19); n = 1_500_000; a = np.exp(rng.uniform(np.log(.2), np.log(200), n)); e = np.minimum(rng.random(n) ** (1 / 2.3), .99); E = rng.uniform(0, 2 * np.pi, n); w = 1 - e * np.cos(E); ls = np.log(a * w * np.sqrt(1 - rng.uniform(-1, 1, n) ** 2)); g = np.linspace(np.log(.5), np.log(70), 100); la = np.log(a); ba = np.linspace(np.log(.2), np.log(200), 81); ia = np.clip(np.digitize(la, ba) - 1, 0, 79); is_ = np.digitize(ls, g) - 1; q = (is_ >= 0) & (is_ < 99); K = np.zeros((80, 99)); np.add.at(K, (ia[q], is_[q]), w[q]); A = .5 * (ba[1:] + ba[:-1]); mid = .5 * (g[1:] + g[:-1])
def H(x): l5, l15 = np.log(5), np.log(15); h = (1 - x[0]) * (np.minimum(A, l5) - l5) + (1 - x[1]) * (np.clip(A, l5, l15) - l5) + (1 - x[2]) * (np.maximum(A, l15) - l15); return np.exp(h) @ K
def nll(x, s, lo, hi=60.):
    d = np.maximum(H(x), 1e-300) / (g[1] - g[0]); c = np.r_[0, np.cumsum(d) * (g[1] - g[0])]; return -np.sum(np.interp(np.log(s), mid, np.log(d)) - np.log(np.interp(np.log(hi), g, c) - np.interp(np.log(lo), g, c)))
def fit(s, lo):
    r = minimize(nll, [1.3, 1.4, 1.6], (s, lo), method="Nelder-Mead", options=dict(maxiter=600, xatol=1e-3, fatol=1e-3)); x = r.x; h = .1; F = np.zeros((3, 3))
    for i in range(3):
        for j in range(3): I, J = np.eye(3)[i] * h, np.eye(3)[j] * h; F[i, j] = (nll(x + I + J, s, lo) - nll(x + I - J, s, lo) - nll(x - I + J, s, lo) + nll(x - I - J, s, lo)) / 4 / h / h
    return x, np.sqrt(np.diag(np.linalg.inv(F)))
if __name__ == "__main__":
    S = stars(); R = dict(np.load(OUT / "triples.npz")); q, _ = base(S, R); q = lonely(R, q); s = R["so"][q]; lo = np.maximum(.6, 5 * R["si"][q]); k = s < 60; s, lo = s[k], lo[k]; x, ex = fit(s, lo); print("systems", len(s), " x under 5, 5 to 15, over 15 kAU:", np.round(x, 2), "+-", np.round(ex, 2), " (ordinary pairs: 1.48, 1.83, 1.99)")
    for nm, m in (("to 30 kAU only", s < 30), ("M over 1.8", None)):
        if m is not None: y, ey = fit_ = minimize(nll, x, (s[m], lo[m], 30.), method="Nelder-Mead").x, None; print("   %-16s" % nm, m.sum(), np.round(y, 2))
    d = H(x); c = np.r_[0, np.cumsum(d)]; F = lambda t: np.interp(np.log(t), g, c); u = np.sort((F(s) - F(lo)) / (F(60.) - F(lo))); print("fit: largest gap to an even spread %.3f (5 per cent line %.3f)" % (np.max(abs(u - (np.arange(len(u)) + .5) / len(u))), 1.36 / len(u) ** .5))
    np.savez(OUT / "sizes.npz", x=x, ex=ex)
