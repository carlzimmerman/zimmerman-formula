#!/usr/bin/env python3
"""WBM12, afterwards, no vote: are the red stars hidden twins?
shape LIST: middle ln speed by the redness of the redder star, real pairs against made-up Newton pairs with hidden stars (WBM11's central population, nothing tuned to speeds). A made-up star's redness = own scatter + what the hidden star adds. Own scatter: from the blue side of the real stars at that brightness, where a hidden star cannot put a star.
trend LIST: part B's slope on ln mass with all pairs, and without pairs that hold a star more than 0.05 mag too red.
python3 -B wbm12_twins.py shape|trend LIST"""
import sys
from wbm12_corr import *
import wbm11_slip as SL
RC1 = SL.RC1; what, nm = sys.argv[1:3]; SET = {"U": ("U",), "R": ("R",), "close": ("cU", "cR"), "N": ("N",), "cN": ("cN",)}; ls = SET[nm]; tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); P = {l: pairs(tr, l, S) for l in ls}; y = {l: np.log(P[l]["v"] / P[l]["vc"]) for l in ls}; g = np.random.default_rng(3); CUT = .05
raw = lambda p, n: p["st"]["bp_rp" + n] - tr(p["MG" + n]); red = lambda p: np.fmax(raw(p, "1"), raw(p, "2"))


def slip2(p, k, pool, pop, slope, cores):
    """WBM11's make_slip with the redness each hidden star adds kept star by star"""
    n = len(p["M"]); s, r, has = np.full(n, np.nan), np.zeros((n, 2)), np.zeros((n, 2), bool); todo = np.arange(n); dm = 5 * np.log10(p["d"] / 10)
    for _ in range(40):
        m = len(todo); v = g.choice(pool, m); t = g.random(m) * 2 * np.pi; X = [SL.star(p["MG" + a][todo], p["MG" + a][todo] + dm[todo], p["d"][todo], p["sep"][todo] * 1e3, g.choice(cores, m), g, pop, slope) for a in "12"]
        up = np.sqrt((X[0]["m"] + X[1]["m"]) / p["M"][todo]); ax = p["axis"][todo]; ex, ey = g.normal(size=m) * k * p["long"][todo], g.normal(size=m) * k * p["short"][todo]; q = (X[1]["k"] - X[0]["k"]) * p["u"][todo][:, None]
        x = v * up * np.cos(t) + ex + q[:, 0] * np.cos(ax) + q[:, 1] * np.sin(ax); z = v * up * np.sin(t) + ey - q[:, 0] * np.sin(ax) + q[:, 1] * np.cos(ax); h = np.hypot(x, z); al = np.sqrt((x * p["long"][todo]) ** 2 + (z * p["short"][todo]) ** 2) / np.maximum(h, 1e-9)
        ok = (h < p["lim"][todo] + 2 * al) & ~X[0]["caught"] & ~X[1]["caught"]; i = todo[ok]; s[i] = h[ok]
        for j in (0, 1): r[i, j] = X[j]["red"][ok]; has[i, j] = X[j]["has"][ok]
        todo = todo[~ok]
        if not len(todo): break
    return s, r, has


if what == "shape":
    sl, pool, pop = SL.track(), SL.clean_pool(), RC1.pop_of("C"); ed = (-1, -.05, 0, .03, .06, .1, .15, .2, .3, 1.)
    for l in ls:
        k = P[l]["strong"]; p = L11.cutout(P[l], k); c = np.concatenate([p["st"]["ruwe" + a] for a in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05); R = red(p); Y = y[l][k]; b = np.concatenate([raw(p, a) for a in "12"]); b = b[np.isfinite(b)]; mode = np.median(b[abs(b) < .1]); sg = 1.4826 * np.median(mode - b[b < mode]); T = [slip2(p, 1.17 ** .5, pool, pop, sl, cores) for _ in range(6)]; ms = np.concatenate([np.log(t[0]) for t in T]); mr = np.concatenate([(t[1] + g.normal(mode, sg, t[1].shape)).max(1) for t in T]); base = np.log(np.median(pool)); tw = np.concatenate([(t[1] > .1).any(1) for t in T])
        print("%s: own scatter of the colours %.3f; share of pairs with a star over 0.1 too red: real %.3f, made-up %.3f; made-up pairs holding a hidden star that reddens by more than 0.1: %.3f" % (L11.NAME[l], sg, np.nanmean(R > .1), (mr > .1).mean(), tw.mean()))
        for u, w in zip(ed, ed[1:]):
            i, j = (R >= u) & (R < w), (mr >= u) & (mr < w) & np.isfinite(ms)
            if i.sum() > 60: print("   redder star %+.2f to %+.2f: real %+.3f +- %.3f (%d)   made-up %+.3f" % (u, w, np.median(Y[i]) - base, 1.25 * np.std(np.clip(Y[i] - np.median(Y[i]), -1.5, 1.5)) / i.sum() ** .5, i.sum(), np.median(ms[j]) - base))
else:
    L = lambda x: np.log(x) - np.log(x).mean(); Z = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))
    if nm == "N": sky = {"N": np.concatenate([np.atleast_2d(np.load(os.path.join(EXT, "wbm11/wide_sky7_%02d.npy" % i))) for i in (0, 3, 6, 9)]).astype(float)}
    elif nm == "cN": sky = {"cN": np.array([L11.make(P["cN"], 1., SL.clean_pool(), g)[0] for _ in range(16)])}
    else: sky = {l: Z[l + "|N"][:24].astype(float) for l in ls}
    for tag, keep in (("all pairs", lambda p: p["strong"]), ("no star over 0.05 too red", lambda p: p["strong"] & (red(p) < CUT)), ("both within 0.05 of the line", lambda p: p["strong"] & (red(p) < CUT) & (np.minimum(raw(p, "1"), raw(p, "2")) > -CUT))):
        K = {l: np.flatnonzero(keep(P[l])) for l in ls}; F = [np.concatenate(x) for x in zip(*([L((P[l]["ratio"] / (P[l]["d"] * np.sqrt(P[l]["sep"] / P[l]["M"])))[K[l]]), L(P[l]["d"][K[l]]), L(P[l]["sep"][K[l]]), L(P[l]["M"][K[l]])] for l in ls))]; D = [np.concatenate([np.full(len(K[l]), float(l == m)) for l in ls]) for m in ls]; X = np.stack(D + F, 1); m = len(ls)
        B = np.array([med(X, np.log(np.concatenate([sky[l][i][K[l]] for l in ls])), n=30) for i in range(len(next(iter(sky.values()))))]); cat = lambda q: np.concatenate([q[l][K[l]] for l in ls]); r = med(X, cat(y)); a = med(np.column_stack([X[:, :-1], X[:, -1] + cat({l: pair_lnr(P[l]) - pair_lnr(P[l])[K[l]].mean() for l in ls})]), cat({l: y[l] - pair_lnr(P[l]) / 2 for l in ls}))
        print("%-6s %-30s %6d pairs: slope on mass %+.3f +- %.3f, with measured masses %+.3f; level %s" % (nm, tag, len(X), r[m + 3] - B[:, m + 3].mean(), B[:, m + 3].std(ddof=1), a[m + 3] - B[:, m + 3].mean(), np.round(r[:m] - B[:, :m].mean(0), 3)))
