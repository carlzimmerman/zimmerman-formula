"""WBM27 step 2: companions that Gaia DR4 shows apart, around stars nearer than 70 pc; positions, distances and brightness only, no motion.
Star: brighter one, brightness MG 4 to 12, on the main sequence, distance error under 2 per cent, G over 5. Companion: 1.3 arcsec or more away, 25 to 1,000 au on the sky, same distance (within 6 errors + 10 per cent), fainter by less than 7 mag. The companion's MG is taken at the star's distance. A companion counts for the nearest brighter star.
argv: count (numbers by separation only) | read [ROW] -> companions with mass ratios to _external_data/wbm27/pairs.npz, fits
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm27_sight import *
SEP = np.array([25., 50, 100, 200, 500, 1000]); TMIN, DGMAX, DMAX = 1.3, 7., 70.


def white(MG, c): return np.isfinite(c) & (MG > 9.5 + 2.9 * c)                 # below the main sequence by some 3 mag or more: white dwarf (colour of a close companion is mixed with the star's, so this is a row, not a fact)


def main_seq(MG, c): return np.isfinite(c) & (MG < 9.5 + 2.9 * c) & (MG > 2.1 * c + .4)


def find(shift=0., tmin=TMIN):
    T = table(); near = T["parallax"] > 1e3 / DMAX / 1.3; T = {k: v[near] for k, v in T.items()}; p, e, G, c = T["parallax"], T["parallax_error"].astype(float), T["phot_g_mean_mag"].astype(float), T["bp_rp"].astype(float); MG = G + 5 * np.log10(p / 100); star = (p > 1e3 / DMAX) & (e / p < .02) & (MG > 4) & (MG < 12) & (G > 5) & main_seq(MG, c); i = np.flatnonzero(star); X = unit(T["ra"], T["dec"]); tree = cKDTree(X); Xi = unit(T["ra"][i], T["dec"][i] + shift * np.where(T["dec"][i] > 0, -1, 1))
    L = tree.query_ball_point(Xi, 1000 / (1e3 / p[i]) * AS); n = np.fromiter(map(len, L), int, len(L)); a = np.repeat(np.arange(len(i)), n); b = np.concatenate([np.asarray(x, int) for x in L]); th = np.linalg.norm(Xi[a] - X[b], axis=1) / AS; a_ = i[a]; q = (a_ != b) & (th >= tmin) & (G[b] >= G[a_]) & (G[b] - G[a_] < DGMAX) & (abs(p[a_] - p[b]) < 6 * np.hypot(e[a_], e[b]) + .1 * p[a_]); a_, b, th = a_[q], b[q], th[q]; s = th * 1e3 / p[a_]; o = np.lexsort((s, b)); _, f = np.unique(b[o], return_index=True); k = o[f]; k = k[s[k] >= SEP[0]]
    return T, MG, star, a_[k], b[k], th[k], s[k]


if __name__ == "__main__" and sys.argv[1] == "count":
    T, MG, star, a, b, th, s = find(); _, _, _, a1, _, _, s1 = find(1.); d = 1e3 / T["parallax"][star]; h = lambda x: np.histogram(x, SEP)[0]; print("stars", star.sum(), "within 20, 40, 70 pc", [(d < x).sum() for x in (20, 40, 70)]); print("companions by separation", SEP.astype(int), h(s), "| at places moved by one degree", h(s1)); print("stars around which each separation is seen in full (1.3 arcsec at its inner edge)", [(d < x / TMIN).sum() for x in SEP[:-1]])
