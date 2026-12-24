#!/usr/bin/env python3
"""WBM10, addendum B: does the excess of pairs with a strong pull rise with the error over the orbital speed also among pairs never used before (WBM7)?
  python3 -B wbm10_predict.py old     the slope among the old strong pairs, and the numbers (no speeds) of the new ones   -> wbm10_predict_old.out
  python3 -B wbm10_predict.py new     the one reading of the new pairs, after addendum B is committed                      -> wbm10_predict_new.out
r = ln speed minus Newton's middle speed for a pair of that separation, distance and error (smooth formula fitted to the made-up skies of the old pairs). Slope: per unit of ln(error over orbital speed), between 1 and 20 per cent,
in an additive median regression with smooth curves in the kind of star (brightness and redness of both, RUWE, error too large for the magnitudes)."""
from wbm10_new import *
KIND = ["MGb", "MGf", "xb", "xf", "ruwe", "errx"]; LO, HI = np.log(.01), np.log(.20); A4 = 4 * A0["canonical"]


def lad(C, y, w=None, it=30):
    w = np.ones(len(y)) if w is None else w; q = np.linalg.lstsq(C, y, rcond=None)[0]; I = 1e-6 * np.eye(C.shape[1])
    for _ in range(it): v = w / np.maximum(abs(y - C @ q), 3e-2); q = np.linalg.solve((C * v[:, None]).T @ C + I, (C * v[:, None]).T @ y)
    return q


def basis(x):
    c = np.quantile(x, [.01, .2, .4, .6, .8, .98]); x = np.clip(x, c[0], c[-1]); s = c[-1] - c[0]; return np.stack([(x - c[0]) / s] + [np.maximum(x - t, 0) / s for t in c[1:-1]], 1)


def table(p):
    p = dict(p); mu = 5 * np.log10(p["dist"] / 10); g1, g2 = p["MGb"] + mu, p["MGf"] + mu; p["rel"] = p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3) - np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); k = p["gN"] > A4; p = {a: b[k] for a, b in p.items()}; g1, g2 = g1[k], g2[k]
    A = np.polynomial.polynomial.polyvander2d((g1 - 14) / 2, (g2 - 16) / 2, [3, 3]); p["errx"] = p["lnerr"] - A @ lad(A, p["lnerr"]); return p, k


def slope(T, r, w=None, kind=True):
    """T: list of tables read together, one level each"""
    P = {k: np.concatenate([t[k] for t in T]) for k in KIND + ["rel"]}; lev = np.concatenate([np.full(len(t["rel"]), i) for i, t in enumerate(T)]); C = [np.stack([lev == i for i in range(len(T))], 1).astype(float), np.clip(P["rel"], LO, HI)[:, None]] + ([basis(P[k]) for k in KIND] if kind else [])
    return float(lad(np.concatenate(C, 1), r, w)[len(T)])


def give(nm, T, r, n=30, sky=None):
    g = np.random.default_rng(3); o = {}
    for kind in (True, False):
        s = slope(T, r, None, kind); e = float(np.std([slope(T, r, g.exponential(size=len(r)), kind) for _ in range(n)], ddof=1)); t = "" if sky is None else "   made-up Newton skies %+.3f +- %.3f" % ((lambda q: (np.mean(q), np.std(q, ddof=1)))([slope(T, y, None, kind) for y in sky])); o[kind] = (s, e)
        print("   %-34s %-28s slope %+.3f +- %.3f%s   pairs %d" % (nm, "freed of the kind of star" if kind else "as it is", s, e, t, len(r)), flush=True)
    return o


def main(step):
    D = New(); T = {l: table(D.P[l]) for l in L9.SAM}; f = lambda p: D.base(p) @ D.co; ln = lambda l, v: np.log(v.astype(float))[T[l][1]] - f(T[l][0])
    if step == "old":
        for nm, ls in (("old wide pairs, near and far", ("U", "R")), ("old wide pairs, far", ("R",)), ("old close pairs", ("cU", "cR"))):
            give(nm, [T[l][0] for l in ls], np.concatenate([ln(l, D.real(l, "all")) for l in ls]), sky=[np.concatenate([ln(l, D.sky("main", l, "N")[i]) for l in ls]) for i in range(16)])
        for l in ("N", "cN"):
            p, k = table(D.S7[l]); q = np.exp(p["rel"]) * 100; print("   new list %-2s above 4 a0: %d of %d pairs, error over speed at the 5, 25, 50, 75, 95th of 100: %s per cent; far share %.2f" % (l, k.sum(), len(k), np.quantile(q, [.05, .25, .5, .75, .95]).round(1), (p["dist"] > 250).mean()))
    else:
        for nm, l in (("new wide pairs", "N"), ("new close pairs", "cN")):
            p, k = table(D.S7[l]); v = W.arr({c: D.N["%s_main|%s" % (l, c)] for c in W.COLS})[1][k]; r = np.log(v) - f(p); give(nm, [p], r); red = np.maximum(p["xb"], p["xf"]) < .05; m = red; give(nm + ", no red star", [{a: b[m] for a, b in p.items()}], r[m])
            e = np.log([.01, .02, .03, .045, .07, .12]); i = np.digitize(p["rel"], e); print("      middle of r below 1, then 1-2, 2-3, 3-4.5, 4.5-7, 7-12, above 12 per cent:", " ".join("%+.3f(%.3f)" % (np.median(r[i == j]), .8 / np.sqrt((i == j).sum())) if (i == j).sum() > 30 else "-" for j in range(7)))


if __name__ == "__main__": main(sys.argv[1])
