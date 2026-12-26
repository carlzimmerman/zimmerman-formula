"""WBM18, first test, made-up orbits only: does the sum forget the shapes, under Newton and in the law's own force? argv: newton, can or alt"""
from wbm18_lib import *
from multiprocessing import get_context
ED = np.exp(np.linspace(np.log(2), np.log(30), 7))


def wmed(x, w): i = np.argsort(x); c = np.cumsum(w[i]); return x[i][np.searchsorted(c, .5 * c[-1])]


def one(j):
    foot, seed, M = j; law = Law(None if foot == "newton" else foot); a, e, s, r2, t2, w = orbits(law, 700_000, np.random.default_rng([18, seed])); rM = np.sqrt(P.G * M * P.MSUN / W.A0["can" if foot == "newton" else foot]) / P.KAU
    A, S = a * rM, s * rM; Z = W.Size(SIZE, amax=200., amin=.05); ws = np.exp(np.interp(np.log(A), Z.g, Z.h)) * (A > .1) * (A < 200) * w; b = np.digitize(S, ED) - 1; g = (b >= 0) & (b < 6); y = (t2 + N0.k(S) * r2) / N0.C(S); u = np.sqrt(r2 + t2); o = []
    for nm in SHAPES:
        al = SHAPES[nm](A); q = ws * (1 + al) * np.maximum(e, 1e-9) ** al; B = lambda x: np.bincount(b[g], (q * x)[g], 6)
        o.append([B(1 + 0 * y), B(y), [wmed(u[g & (b == i)], q[g & (b == i)]) for i in range(6)], B(u > UC), B(y * y)])
    return np.array(o)


N0 = counts()
if __name__ == "__main__":
    foot = sys.argv[1]; x = np.array([.5, 2, 5, 15, 30]); print("k at 0.5, 2, 5, 15, 30 kAU", np.round(N0.k(x), 2), " C", np.round(N0.C(x), 3), " separation bins", np.round(ED, 1))
    with get_context("fork").Pool(2) as Q: R = np.array(Q.map(one, [(foot, i, 1.4) for i in range(6)]))
    n, y, m, t, y2 = R[:, :, 0].sum(0), R[:, :, 1].sum(0), R[:, :, 2].mean(0), R[:, :, 3].sum(0), R[:, :, 4].sum(0); yy = y / n
    for i, nm in enumerate(SHAPES): print("%-7s %-10s sum over Newton's" % (foot, nm), np.round(yy[i], 3), "| middle speed", np.round(m[i], 3), "| share over UC %.5f" % (t[i].sum() / n[i].sum()), "| spread of one pair", np.round(np.sqrt(y2[i] / n[i] - yy[i] ** 2), 2))
    print("%-7s largest step between shapes: sum %.3f, middle speed squared %.3f; between 'measured' and 'published': %.3f and %.3f" % (foot, np.max(np.ptp(yy, 0) / yy.mean(0)), np.max(np.ptp(m ** 2, 0) / (m ** 2).mean(0)), np.max(abs(yy[0] / yy[1] - 1)), np.max(abs((m[0] / m[1]) ** 2 - 1))), flush=True)
