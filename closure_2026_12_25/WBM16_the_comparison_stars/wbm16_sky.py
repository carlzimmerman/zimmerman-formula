#!/usr/bin/env python3
"""WBM16: WBM15's second-program skies made again with a new link between a star's misfit and Gaia's RUWE.
python3 -B wbm16_sky.py test                    known answer: is the link that made a sky found again from that sky's stars? (WBM15's stars, no new star)
python3 -B wbm16_sky.py link                    after DONE: the link on the field, listed stars included -> _external_data/wbm16/link.npy, and gate G4's field side
python3 -B wbm16_sky.py KIND first last RATIO   new skies -> _external_data/wbm16/sky_KIND_first.npz (wbm16_sky.sh has the list; same kinds, seeds and ratios as WBM15)
The link: RUWE^2 = core^2 + L * x, x = part of the misfit of single CCD positions that the 9-number path takes off the straight one, over the usual misfit of that brightness (s2_ruwe.py's x). s2_ruwe.py took the middle of (RUWE^2 - core^2) / x over all stars with D > 13.8, chance bends among them; those pull it down, and so does our cut at RUWE 1.4. Here: stars with D > 30 only, and the likelihood of each star's RUWE given x, L and the cores of quiet stars, cut at 1.4. Noise adds to x its own four numbers' worth (x is lowered by 4 / Dc) and blurs it by 2 / sqrt(Dc); Dc: fall of chi square from 5 to 9 numbers."""
import sys
from wbm16_lib import *
from wbm16_half import engine
KIND = {"none": 0, "C": 1, "slow30": 2, "LO": 3, "HI": 4}


def fitlink(x, ruwe, D, Dc, b, line=30., cap=1.4):
    """best L for each of five groups of brightness (two bins each), with its error; fewer than 8 stars in a group: the value of all groups together"""
    x = x * np.maximum(1 - 4 / np.maximum(Dc, 5), .2); blur = 2 / np.sqrt(np.maximum(Dc, 5)); nd, wd = np.polynomial.hermite_e.hermegauss(9); wd = wd / wd.sum(); grid = np.linspace(.2, 14, 277); out, err, num = [], [], []

    def like(sel, groups):
        T = np.zeros(len(grid))
        for i in groups:
            core = np.sort(ruwe[(b == i) & (D < 9.2) & (ruwe < cap)]); h = 1.06 * core.std() * len(core) ** -.2; q = np.flatnonzero(sel & (b == i))
            if not len(q): continue
            ce = np.linspace(.6, 1.6, 501); pdf = np.exp(-.5 * ((ce[:, None] - core[:: max(len(core) // 400, 1)]) / h) ** 2).sum(1); pdf /= pdf.sum() * (ce[1] - ce[0]); cdf = np.r_[0, np.cumsum((pdf[1:] + pdf[:-1]) / 2)] * (ce[1] - ce[0])
            up = dn = 0.
            for e, a in zip(nd, wd): y = (x[q] * np.maximum(1 + e * blur[q], .02))[:, None] * grid; c0 = np.sqrt(np.maximum(ruwe[q][:, None] ** 2 - y, 0)); up = up + a * np.interp(c0, ce, pdf, 0, 0) * ruwe[q][:, None] / np.maximum(c0, .3); dn = dn + a * np.interp(np.sqrt(np.maximum(cap ** 2 - y, 0)), ce, cdf, 0, 1)
            T += np.log(np.maximum(up, 1e-4) / np.maximum(dn, 1e-3)).sum(0)
        return T
    sel = (D > line) & (ruwe < cap) & (x > .02); best = lambda T: (lambda p: (float((p * grid).sum()), float(np.sqrt((p * grid ** 2).sum() - (p * grid).sum() ** 2))))((lambda p: p / p.sum())(np.exp(T - T.max()))); al = best(like(sel, range(10)))
    for lo in range(0, 10, 2): n = (sel & ((b == lo) | (b == lo + 1))).sum(); v = best(like(sel, (lo, lo + 1))) if n >= 8 else al; out += [v[0]] * 2; err += [v[1]] * 2; num += [int(n)]
    return np.array(out), np.array(err), num, al


def oldway(x, ruwe, D, b):
    core = np.array([np.median(ruwe[b == i]) for i in range(10)]); y = ruwe ** 2 - core[b] ** 2; o = []
    for lo in range(0, 10, 2): k = np.isin(b, (lo, lo + 1)) & (x > .05) & (x < .4) & (D > LINE); o += [float(np.median(y[k] / x[k]))] * 2
    return np.array(o)


def misfit(E, A, X, w, D, unit, line=LINE):
    """x of the stars that bend (0 for the others)"""
    q = np.flatnonzero(D > line); o = E.finder(X[q], w[q], A["e"][q], A["ok"][q], full=True); x = np.zeros(len(D)); x[q] = (A["n"][q] * o["use"] * (o["r5"] ** 2 - o["r9"] ** 2)).sum(1) / ((A["n"] * A["ok"])[q].sum(1) - 5) / unit[q]; return x


def field2():
    """the field in the second program's manner: tables, its own finder, misfit unit by brightness"""
    need_open(); E = engine(); B = load(os.path.join(O, "second.npz")); W = load(os.path.join(O, "who.npz")); at = np.minimum(np.searchsorted(B["sid"], W["field"]), len(B["sid"]) - 1); n = np.diff(B["off"]); q = np.flatnonzero((B["sid"][at] == W["field"]) & (n[at] >= 25)); idx = at[q]; m = n[idx].max(); col = np.arange(m)[None] < n[idx][:, None]; pos = np.concatenate([np.arange(B["off"][i], B["off"][i + 1]) for i in idx]); A = dict(ok=col.copy())
    for k in ("t", "s", "c", "f", "w", "e", "n", "ss"): v = np.zeros(col.shape); v[col] = B[k][pos]; A[k] = v
    d = (np.diff(A["t"], axis=1) * 365.25 * 1440 < 1) & A["ok"][:, 1:] & A["ok"][:, :-1]; two = np.zeros_like(A["ok"]); two[:, 1:] |= d; two[:, :-1] |= d; A["ok"] &= ~two; A["e"][~A["ok"]] = 1.; A["w"] = np.where(A["ok"], A["w"], 0.); X = E.design(A); o = E.go(A, X, A["w"], True); return E, A, X, o, q, W


if __name__ == "__main__":
    if sys.argv[1] == "test":
        E = engine(); np.set_printoptions(precision=2, suppress=True); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
        for true in (E.SL * 1.0, E.SL * 2.0):
            keep = E.SL; E.SL = true; D, R, X_, DC = [], [], [], []
            for k in range(2):
                g = np.random.default_rng([16, 5, seed, k]); o = E.draw(np.arange(E.n), g, E.R.pop_of("C"), False); W = o["W"].copy(); W[o["bad"]] = 0; ru = np.where(o["bad"], g.permutation(o["ruwe"]), o["ruwe"]); ru = np.where(ru > 1.4, 1.0, ru); sg = np.take_along_axis(g.choice([-1., 1.], (E.n, E.m)), E.A["blk"], 1); w = np.where(E.A["ok"], E.S["r"] * sg + W, 0); f = E.go(E.A, E.X, w); d = f["D"] / E.middle(f["D"], E.b)[E.b]; D.append(d); DC.append(f["Dc"] / np.array([np.median(f["Dc"][E.b == i]) / 3.3567 for i in range(10)])[E.b]); R.append(ru); X_.append(misfit(E, E.A, E.X, w, d, E.S["S2med"]))
            D, R, X_, b = np.concatenate(D), np.concatenate(R), np.concatenate(X_), np.tile(E.b, 2); E.SL = keep; v, e, n, al = fitlink(X_, R, D, np.concatenate(DC), b); t = np.array([np.median(true[E.b == i]) for i in range(0, 10, 2)]); print("true link   ", t, "\n   this fit ", v[::2], "+-", e[::2], "stars", n, "; all together %.2f +- %.2f" % al, "\n   the old way", oldway(X_, R, D, b)[::2])
    elif sys.argv[1] == "link":
        E, A, X, o, q, W = field2(); c = catalogue(W["field"][q]); G, ru = c["phot_g_mean_mag"], c["ruwe"]; un = W["fk"][q] == 0; ed = edges(G[un]); b = np.searchsorted(ed, G); k = middle(np.where(un, o["D"], np.nan), b); D = o["D"] / k[b]; Nc = (A["n"] * A["ok"]).sum(1); S2 = ((A["ss"] + A["n"] * o["r5"] ** 2) * A["ok"]).sum(1) / (Nc - 5); med = np.array([np.median(S2[b == a]) for a in range(10)]); lc = np.array([np.median(G[b == a]) for a in range(10)]); unit = np.exp(np.interp(G, lc, np.log(med))); x = misfit(E, A, X, A["w"], D, unit)
        Dc = o["Dc"] / np.array([np.nanmedian(np.where(un, o["Dc"], np.nan)[b == a]) / 3.3567 for a in range(10)])[b]; v, e, n, al = fitlink(x, ru, D, Dc, b); lp = np.array([np.median(E.G[E.b == a]) for a in range(10)]); np.save(os.path.join(O, "link.npy"), np.interp(lp, lc, v)); np.savez(os.path.join(O, "field2.npz"), row=q, D=D, ruwe=ru, G=G, x=x); print("link by brightness", v[::2].round(2), "+-", e[::2].round(2), "stars", n, "all together %.2f +- %.2f; WBM15's %s" % (*al, np.load(os.path.join(O2, "ruwe_slope.npy"))[::2].round(2)))
    else:
        kind, a, z, ratio = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); link = np.load(os.environ.get("WBM16_LINK", os.path.join(O, "link.npy"))); E = engine(); E.SL = link[E.b]; r = [E.one(kind, k, ratio) for k in range(a, z)]; out = os.environ.get("WBM16_SKYDIR", O); np.savez(os.path.join(out, "sky_%s_%d.npz" % (kind, a)), **{k: np.array([y[k] for y in r]) for k in r[0]}); D = np.array([y["D"].max(1) for y in r])
        print(kind, a, z, "first try passes %.3f, middle over real %.3f, fast %.1f, D 13.8-30 %.1f, >30 %.1f" % (np.mean([y["first"] for y in r]), np.mean([y["mid"] for y in r]), np.mean([(y["s"][0] > 1.2).sum() for y in r]), ((D > LINE) & (D < 30)).sum(1).mean(), (D > 30).sum(1).mean()), flush=True)
