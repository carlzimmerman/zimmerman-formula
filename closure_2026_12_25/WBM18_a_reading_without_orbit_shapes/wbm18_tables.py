"""WBM18: the comparison tables, made from many orbits with the SAME random numbers for Newton and for both laws, so that they carry next to no noise of their own (WBM17's fault).
argv: `part SEED` writes one part (2 million orbits a law); `sum` adds the parts, prints how far two halves of them differ, and writes tables.npz.
Table: mean of the sum over Newton's analytic value, by ln(s/r_M), ln r_M (kAU), shape and law of orbit sizes. Information only."""
from wbm18_lib import *
LX = np.linspace(np.log(.012), np.log(12), 71); RM = np.exp(np.linspace(np.log(4.), np.log(22), 6)); LAWS = ("newton", "can", "alt"); D_ = LX[1] - LX[0]
SIZES = {"main": SIZE, "wbm3": (1.50, 1.78, 2.13), "steep": tuple(a + b for a, b in zip(SIZE, SIZE_ERR)), "flat": tuple(a - b for a, b in zip(SIZE, SIZE_ERR))}


def part(seed):
    N = counts(); H = np.zeros((3, len(SIZES), len(SHAPES), len(RM), len(LX))); Y = H.copy()
    for l, nm in enumerate(LAWS):
        a, e, s, r2, t2, w = orbits(Law(None if nm == "newton" else nm), 2_000_000, np.random.default_rng([18, 70, seed]), .004, 40.); b = np.floor((np.log(s) - LX[0]) / D_ + .5).astype(int); g = (b >= 0) & (b < len(LX)); a, e, s, r2, t2, w, b = [x[g] for x in (a, e, s, r2, t2, w, b)]; le = np.log(np.maximum(e, 1e-9))
        for j, rm in enumerate(RM):
            A, S = a * rm, s * rm; y = (t2 + N.k(S) * r2) / N.C(S); on = (A < 200) & (A > .05)
            for z, sz in enumerate(SIZES):
                Z = W.Size(SIZES[sz], amax=200., amin=.05); ws = w * on * np.exp(np.interp(np.log(A), Z.g, Z.h))
                for k, sh in enumerate(SHAPES): al = SHAPES[sh](A); q = ws * (1 + al) * np.exp(al * le); H[l, z, k, j] += np.bincount(b, q, len(LX)); Y[l, z, k, j] += np.bincount(b, q * y, len(LX))
    np.savez(OUT / ("part_%d.npz" % seed), H=H, Y=Y)


def finish(H, Y):
    """Newton's level depends on the separation in kAU only: the six r_M are averaged as one curve in ln s. The boosts are smooth: a curve of 6th order in ln(s/r_M) for each r_M. Returns the same shape of table"""
    R = Y / H; n = R[0]; o = np.empty_like(R); g = np.linspace(np.log(.2), np.log(45), 56)
    for z in np.ndindex(n.shape[:2]):
        c = np.nanmean([np.interp(g, LX + np.log(RM[j]), n[z][j]) for j in range(len(RM))], 0)
        for j in range(len(RM)):
            s = LX + np.log(RM[j]); q = (s > np.log(.2)) & (s < np.log(45)); o[0][z][j] = np.interp(s, g, c)
            for l in (1, 2): v = R[l][z][j] / n[z][j]; w = np.sqrt(H[l][z][j]); w = np.clip(w / np.median(w[q]), .2, 3); x = (LX - LX[q].mean()) / np.ptp(LX[q]) * 2; f = np.polyval(np.polyfit(x[q], v[q], 6, w=w[q]), np.clip(x, *x[q][[0, -1]])); o[l][z][j] = o[0][z][j] * f
    return o


if __name__ == "__main__":
    if sys.argv[1] == "part": part(int(sys.argv[2]))
    else:
        F = sorted(OUT.glob("part_*.npz")); Z = [np.load(f) for f in F]; S = lambda q: finish(sum(z["H"] for z in q), sum(z["Y"] for z in q)); T = S(Z); a, b = S(Z[::2]), S(Z[1::2]); np.savez(OUT / "tables.npz", T=T, LX=LX, RM=RM)
        m = (LX > np.log(.1)) & (LX < np.log(4)); print("parts", len(F)); R = lambda t: t[:, 0, 0, 2][:, m]
        print("Newton's level: halves differ by %.4f (rms); law over Newton: can %.4f, alt %.4f" % tuple(np.sqrt(np.mean((x - y) ** 2)) for x, y in ((R(a)[0], R(b)[0]), (R(a)[1] / R(a)[0], R(b)[1] / R(b)[0]), (R(a)[2] / R(a)[0], R(b)[2] / R(b)[0]))))
        for x in (.1, .3, .6, 1, 1.5, 2.5): i = np.argmin(abs(LX - np.log(x))); print("s/r_M %.1f (r_M %.1f kAU): Newton's level %s | boost of the sum can %s alt %s  (shapes measured, published, round, long)" % (x, RM[2], np.round(T[0, 0, :, 2, i], 3), np.round(T[1, 0, :, 2, i] / T[0, 0, :, 2, i] - 1, 3), np.round(T[2, 0, :, 2, i] / T[0, 0, :, 2, i] - 1, 3)))
