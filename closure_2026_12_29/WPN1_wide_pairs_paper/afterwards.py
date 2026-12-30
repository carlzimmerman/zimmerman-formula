"""WPN1: what a hard referee would ask of the draft. Made after every single number was known; no word, no vote.
1 the joined number with the set it had left out (WBM19) and with the older line read the other way (WBM25's gap); 2 can the split of Gaia's binaries by stated error make 'poor = light' by itself?; 3 the eclipsing masses if all temperatures are off by 100 K
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import re, sys; from pathlib import Path
sys.dont_write_bytecode = True; H = Path(__file__).resolve().parent; R = H.parents[1]; sys.path.insert(0, str(H.parent / "WPD5_how_heavy_are_the_stars")); import eclipsing as E; from eclipsing import np
sys.path.insert(0, str(R / "closure_2026_12_02" / "BMS1_binary_mass_scale_and_veto")); FOOT = ("can", "alt")


def join(L):
    b, st, t = np.array(L).T; w = t ** -2 / (t ** -2).sum(); m = w @ b; e = np.sqrt(((w * st) ** 2).sum() + (w @ np.sqrt(t * t - st * st)) ** 2); return m, e, m / e, (1 - m) / e, w


def joined():
    g4 = (H.parent / "WPD4_the_fresh_samples_with_binary_masses" / "read.out").read_text()
    s = (H.parent / "WPD6_why_gaias_binaries_weigh_less" / "sum.out").read_text(); W19 = (R / "closure_2026_12_25" / "WBM19_wide_companions_of_resolved_pairs" / "wbm19_read.out").read_text(); s32, s33 = s.split("WBM32, masses: ecl\n")[1], s.split("WBM33, masses: ecl\n")[1]; OLD = dict(can=(.30, .11, .25), alt=(.24, .11, .22)); GAP = dict(can=(.34, .11), alt=(.31, .08))
    def one(x, f):
        e = float(re.search(r"^%s mass factor.*error with it ([\d.]+)" % f, x, re.M)[1]); m = re.search(r"^%s [\d,]+ pairs.*?boost (-?[\d.]+) \+- [\d.]+.*?'stat': ([\d.]+)" % f, x, re.M); return float(m[1]), float(m[2]), e
    for f in FOOT:
        A, B = one(s32, f), one(s33, f); GA, GB = one(g4.split("WBM32, masses: main\n")[1], f), one(g4.split("WBM33, masses: main\n")[1], f); m = re.search(r"^%s 839 systems.*?boost (-?[\d.]+) \+- ([\d.]+).*?'stat': ([\d.]+)" % f, W19, re.M); C = (float(m[1]), float(m[3]), float(m[2])); O = OLD[f]; g, eg = GAP[f]; O2 = (O[0] + g, O[1], O[2]); O3 = (O[0] + g / 2, O[1], float(np.hypot(O[2], g / 2)))
        for t, L in (("as in the draft", [A, B, O]), ("with the 839 triples", [A, B, O, C]), ("fresh sets only, with the triples", [A, B, C]), ("older line read the other way (+gap)", [A, B, O2]), ("the same, with the triples", [A, B, O2, C]), ("older line half way, half the gap as error, triples", [A, B, O3, C]), ("Gaia's binaries as the scale, with the triples", [GA, GB, O, C]), ("the same, older line read the other way", [GA, GB, O2, C])): j = join(L); print("%s %-52s %.2f +- %.2f, from Newton %.1f, from the law %.1f | weights %s" % (f, t, *j[:4], np.round(j[4], 2)))


def split():
    import bms1_mass_scale as S; from astropy.table import Table
    t = Table.read(S.HERE / "data" / "bms1_dr4_masses.fits"); d, _, _ = S.select(t); MG, lr, _, ix = S.per_component(d); lm = np.log([[d["m1"][i], d["m2"][i]] for i in ix]) - np.log(S.mass_of_MG(MG))[:, None]; j = np.abs(lm - lr[:, None]).argmin(1); sl = np.stack([d["sl1"][ix], d["sl2"][ix]], 1)[np.arange(len(ix)), j]
    C = np.array([-.020, -.037, -.040, .008, .079, .075]); q = (MG >= 3.5) & (MG <= 7); y = (lr - C[np.clip(MG.astype(int) - 3, 0, 5)])[q]; sl = sl[q]; ix = ix[q]; G = d["G"][ix]; BIN = ((0, .03), (.03, .06), (.06, .12), (.12, .3001)); rng = np.random.default_rng(9)
    print("\nA split that the masses can not steer: by brightness. Stated error, middle: bright third %.3f, middle %.3f, faint third %.3f" % tuple(np.median(sl[(G > a) & (G <= b)]) for a, b in zip([0, *np.quantile(G, [1 / 3, 2 / 3])], [*np.quantile(G, [1 / 3, 2 / 3]), 99])))
    def show(nm, k): u = np.unique(ix[k]); b = [np.median(np.concatenate([y[k][ix[k] == s] for s in rng.choice(u, len(u))])) for _ in range(500)]; print("  %-28s %3d stars  middle %+.3f +- %.3f" % (nm, k.sum(), np.median(y[k]), np.std(b)))
    a, b = np.quantile(G, [1 / 3, 2 / 3]); show("bright third (G < %.1f)" % a, G <= a); show("middle", (G > a) & (G <= b)); show("faint third (G > %.1f)" % b, G > b); D = d["plx"][ix]; a, b = np.quantile(D, [1 / 3, 2 / 3]); show("near third", D > b); show("far third", D <= a)
    print("Made-up binaries with the true masses, Gaia's stated errors as they are, 5 per cent of real spread; split by stated error in the same way: middles")
    for nm, k in (("errors as stated", 1.), ("errors 1.5 times the stated", 1.5)):
        X = []
        for _ in range(400): f = rng.choice(sl, 4 * len(sl)); z = rng.standard_normal((2, len(f))); o = np.exp(.05 * z[0]) * np.maximum(1 + k * f * z[1], .05); sf = f * np.exp(.05 * z[0]) / o; X.append([np.median(np.log(o[(sf > a) & (sf <= b)])) for a, b in BIN])
        print("  %-28s %s" % (nm, "  ".join("%+.3f" % v for v in np.mean(X, 0))))
    print("  real (WPD6)                  +0.007  -0.014  -0.053  -0.093")
    # added after the first run
    ab = sl * np.exp(lr[q]); e = np.quantile(ab, [.25, .5, .75]); print("Added after the first run. Split by the absolute error over the formula's mass, in quarters; here a mass that scatters low has the SMALLER error or an equal one")
    for nm, k in (("smallest (< %.3f)" % e[0], ab <= e[0]), ("second", (ab > e[0]) & (ab <= e[1])), ("third", (ab > e[1]) & (ab <= e[2])), ("largest (> %.3f)" % e[2], ab > e[2])): show(nm, k)
    w = lambda v: np.diff(np.quantile(v, [.16, .84]))[0] / 2; print("Half width of ln mass over the eclipsing middle, by group of stated error: %s; middle stated error there: %s" % (np.round([w(y[(sl > a) & (sl <= b)]) for a, b in BIN], 3), np.round([np.median(sl[(sl > a) & (sl <= b)]) for a, b in BIN], 3)))
    print("Made-up binaries, all light by 0.042, NO link between error and lightness; true errors k times the stated, absolute error going as mass^p: middles by stated error | by quarters of absolute error | half widths")
    for k in (1., 2., 3.):
        for p in (0., 2 / 3):
            X = []
            for _ in range(200):
                f = rng.choice(ab, 4 * len(ab)); z = rng.standard_normal((2, len(f))); o = np.exp(.05 * z[0] - .042) * np.maximum(1 + k * f * z[1], .05); A = f * o ** p; F = A / o; t = np.log(o); r = F <= .30; t, A, F = t[r], A[r], F[r]; E4 = np.quantile(A, [0, .25, .5, .75, 1]); X.append([np.median(t[(F > a) & (F <= b)]) for a, b in BIN] + [np.median(t[(A >= a) & (A <= b)]) for a, b in zip(E4, E4[1:])] + [w(t[(F > a) & (F <= b)]) for a, b in BIN])
            m = np.mean(X, 0); print("  k %.0f p %.2f  %s | %s | %s" % (k, p, *("  ".join("%+.3f" % v for v in m[u:u + 4]) for u in (0, 4, 8))))


def warm():
    yes = np.ones(E.LM.shape, bool); T0 = E.LT.copy(); print("\nEclipsing binaries with every temperature off, radii kept (luminosity follows)")
    for d in (-200, -100, 0, 100, 200):
        E.LT = np.where(T0 > 0, np.log10(np.maximum(10 ** np.maximum(T0, 0) + d, 1.)), T0); L = np.where(E.LL > -5, E.LL + 4 * (E.LT - T0), E.LL); mg, y, _ = E.stars(L, yes); m, n = E.middles(mg, y); print("  %+4d K: %3d stars, mean factor of the 772 widest pairs %.3f | %s" % (d, len(mg), E.factor(m).mean(), np.round(m, 3)))
    E.LT = T0


if __name__ == "__main__": joined(); split(); warm()
