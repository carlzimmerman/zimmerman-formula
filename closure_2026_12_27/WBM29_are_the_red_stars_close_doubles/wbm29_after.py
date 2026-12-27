"""WBM29, afterwards, no vote. Quiet bright stars are too red in the far list and not in the near one. Suspect: stars that have begun to leave the main sequence are redder than their brightness says and their fainter partners are not. So: the share t of too red stars by the star's own brightness MG, and WBM26's fit (t and phi, three laws of weight) on pairs whose stars are both too faint to have aged.
argv: parts LAW [FOOT]  | read
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MINE_ = sys.argv[1:]; sys.argv[1:] = ["none"]
from wbm29 import *
A_ = MINE_; ME = (-9, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 9.5, 12)


def free(X, S, i1, i2, n, phi=None, w=None):
    """t of n classes (star 1 in class i1, star 2 in i2) and one phi"""
    Od = S / (1 - S); w = np.ones(len(S)) if w is None else w

    def f(p):
        t1, t2 = p[:-1][i1], p[:-1][i2]; ph = np.exp(p[-1]) if phi is None else phi; s = ph * Od / (1 + ph * Od); A = (1 - t1) * (1 - t2) * X[:, 0] + t1 * (1 - t2) * X[:, 1] + (1 - t1) * t2 * X[:, 2] + t1 * t2 * X[:, 3]; B = (1 - t2) * X[:, 4] + t2 * X[:, 5] + (1 - t1) * X[:, 6] + t1 * X[:, 7]; L = (1 - s) * A + s * B; g = np.zeros(len(p)); a = w / L
        d1 = (1 - s) * ((1 - t2) * (X[:, 1] - X[:, 0]) + t2 * (X[:, 3] - X[:, 2])) + s * (X[:, 7] - X[:, 6]); d2 = (1 - s) * ((1 - t1) * (X[:, 2] - X[:, 0]) + t1 * (X[:, 3] - X[:, 1])) + s * (X[:, 5] - X[:, 4]); np.add.at(g, i1, a * d1); np.add.at(g, i2, a * d2); g[-1] = (a * (B - A) * s * (1 - s)).sum() * (phi is None); return -(w * np.log(L)).sum(), -g
    r = minimize(f, np.r_[np.full(n, .08), -.3], jac=True, method="L-BFGS-B", bounds=[(0, .95)] * n + [(-5, 2)]); return np.r_[r.x[:-1], np.exp(r.x[-1]) if phi is None else phi], -r.fun


def boot(X, S, i1, i2, n, N=30, **k): g = np.random.default_rng(3); m = len(S); return np.std([free(X, S, i1, i2, n, w=np.bincount(g.integers(0, m, m), minlength=m).astype(float), **k)[0] for _ in range(N)], 0)


if A_[0] == "parts":
    ft = A_[2] if len(A_) > 2 else "can"; A = [eight(z, "1", A_[1], ft) for z in LISTS]; r = lambda a, k: np.take_along_axis(a[k], np.stack([a["b"], 1 - a["b"]], 1), 1); np.savez(O29 / ("after_%s_%s.npz" % (A_[1], ft)), l=np.concatenate([np.full(len(a["S"]), i) for i, a in enumerate(A)]), M=np.concatenate([r(a, "M") for a in A]), x=np.concatenate([r(a, "x") for a in A]), **{k: np.concatenate([a[k] for a in A]) for k in ("X", "S", "r", "y", "v", "c")}); print("parts", *A_[1:])
if A_[0] == "read":
    T = {k: v for k, v in np.load(O29 / "after_zones_can.npz").items()}; u0 = (T["r"] < 1.1) & np.isfinite(T["X"]).all(1); nb = len(ME) - 1; I_ = np.digitize(T["M"], ME) - 1; I_ = np.clip(I_, 0, nb - 1)
    print("A. share t of too red stars by the star's own MG (zones, canonical; one phi a list)")
    for nm, u in (("all lists", u0), ("near", u0 & (T["l"] == 0)), ("far", u0 & (T["l"] == 1)), ("never used", u0 & (T["l"] == 2))): p, L = free(T["X"][u], T["S"][u], I_[u, 0], I_[u, 1], nb); e = boot(T["X"][u], T["S"][u], I_[u, 0], I_[u, 1], nb, 12); N = np.bincount(I_[u].ravel(), minlength=nb); print("  %-11s phi %.2f +- %.2f |" % (nm, p[-1], e[-1]), "  ".join("MG %g to %g: %.3f+-%.3f (%d)" % (max(ME[i], 0), ME[i + 1], p[i], e[i], N[i]) for i in range(nb) if N[i] > 150), flush=True)
    print("B. quiet bright stars (y under 1.3) by MG: t of the bright star, all other stars one t")
    q = u0 & (T["y"] < 1.3); i1 = np.where(q, I_[:, 0], nb); p, L = free(T["X"][u0], T["S"][u0], i1[u0], np.full(u0.sum(), nb), nb + 1); e = boot(T["X"][u0], T["S"][u0], i1[u0], np.full(u0.sum(), nb), nb + 1, 12); N = np.bincount(i1[u0], minlength=nb + 1); print("  ", "  ".join("MG %g to %g: %.3f+-%.3f (%d)" % (max(ME[i], 0), ME[i + 1], p[i], e[i], N[i]) for i in range(nb) if N[i] > 60)); nz = u0 & (T["y"] > 2); i1 = np.where(nz, np.where(T["M"][:, 0] > 4.5, 0, 1), 2); p, L = free(T["X"][u0], T["S"][u0], i1[u0], np.full(u0.sum(), 2), 3); print("   noisy (y over 2): MG over 4.5: %.2f (%d), under: %.2f (%d)" % (p[0], (i1[u0] == 0).sum(), p[1], (i1[u0] == 1).sum()))
    print("C. WBM26's fit again on pairs whose bright star is fainter than a limit: one t a list, one phi; ln L against the best law")
    for lim in (-9, 4.5, 5., 5.5):
        for ft in ("can", "alt"):
            top = {}
            for law in LAWS:
                Z = np.load(O29 / ("after_%s_%s.npz" % (law, ft))); u = u0 & (Z["M"].min(1) > lim); X, S, l = Z["X"][u], Z["S"][u], Z["l"][u]; p, L = free(X, S, l, l, 3); e = boot(X, S, l, l, 3, 12); al = [free(X[l == i], S[l == i], 0 * l[l == i], 0 * l[l == i], 1) for i in range(3)]; ea = [boot(X[l == i], S[l == i], 0 * l[l == i], 0 * l[l == i], 1, 12) for i in range(3)]; top[law] = (L, p, e, al, ea, u.sum())
            b = max(v[0] for v in top.values()); [print("  MG over %4.1f %s %-5s %6d pairs | t near/far/never used %s | phi %.2f +- %.2f | list by list phi %s | ln L behind the best law %.0f" % (max(lim, 0), ft, law, v[5], v[1][:3].round(3).tolist(), v[1][3], v[2][3], "  ".join("%.2f+-%.2f" % (a[0][1], x[1]) for a, x in zip(v[3], v[4])), b - v[0]), flush=True) for law, v in top.items()]
if A_[0] == "clean":
    print("D. pairs whose two stars are both neither aged nor red dwarfs (MG 4.5 to 8): each list its own t and phi")
    for ft in ("can", "alt"):
        for z, nm in enumerate(("near", "far", "never used")):
            top = {}
            for law in LAWS: Z = np.load(O29 / ("after_%s_%s.npz" % (law, ft))); u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1) & (Z["M"].min(1) > 4.5) & (Z["M"].max(1) < 8) & (Z["l"] == z); X, S, i = Z["X"][u], Z["S"][u], np.zeros(u.sum(), int); p, L = free(X, S, i, i, 1); e = boot(X, S, i, i, 1, 40); top[law] = (L, p, e, u.sum(), S.mean(), free(X, S, i, i, 1, phi=1.)[1], free(X, S, i, i, 1, phi=1e-6)[1])
            b = max(v[0] for v in top.values()); print("  %s %-11s %5d pairs | " % (ft, nm, top["old"][3]) + " | ".join("%s: t %.3f+-%.3f phi %.2f+-%.2f, ln L behind the best law %.1f, phi = 1 costs %.1f, phi = 0 %.1f" % (law, v[1][0], v[2][0], v[1][1], v[2][1], b - v[0], v[0] - v[5], v[0] - v[6]) for law, v in top.items()), flush=True)
if A_[0] == "unaged":
    print("E. bright stars that have not aged (MG over a limit), classes by speed error; the other stars one t a list"); T = load(); Z = {k: v for k, v in np.load(O29 / "after_zones_can.npz").items()}
    for lim in (4.5, 5.):
        u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1); br = np.isfinite(Z["y"]) & (Z["M"][:, 0] > lim); X, S = Z["X"][u], Z["S"][u]; i1 = np.where(br, cls(Z["y"]), 3 + np.where(np.isfinite(Z["y"]), 3, Z["l"]))[u]; i2 = (3 + Z["l"])[u]; g = np.random.default_rng(3); N = np.bincount(i1, minlength=7)[:3]; p, L = free(X, S, i1, i2, 7); B = []
        for _ in range(60): w = np.bincount(g.integers(0, len(S), len(S)), minlength=len(S)).astype(float); q = free(X, S, i1, i2, 7, w=w)[0]; Nw = np.array([w[i1 == j].sum() for j in range(3)]); B.append(np.r_[q[:3], (Nw * q[:3]).sum() / Nw.sum()])
        B = np.array(B); print("  MG over %.1f: quiet %.3f (16 to 84 per cent %.3f to %.3f, highest of 60 %.3f; %d stars), middle %.3f +- %.3f (%d), noisy %.2f +- %.2f (%d), all bright %.3f +- %.3f" % (lim, p[0], *np.quantile(B[:, 0], (.16, .84)), B[:, 0].max(), N[0], p[1], B[:, 1].std(), N[1], p[2], B[:, 2].std(), N[2], (N * p[:3]).sum() / N.sum(), B[:, 3].std()), flush=True)
if A_[0] == "sb2":
    os.chdir(ROOT if "ROOT" in globals() else R_); sys.path.insert(0, str(R_ / "closure_2026_12_24/WBM12_are_light_stars_weighed_too_light")); import wbm12_lib as L12
    print("F. is the reddening as large as the model says? Gaia's double-lined stars with a measured light ratio, both stars MG 4.5 to 8.5"); tr = L12.track(); d = L12.systems(tr); k = L12.both(d) & np.isfinite(d["e"]); MG, c = d["MG"][k], d["col"][k]; pred = L12.blend(d["M1"][k], tr(d["M1"][k]), d["M2"][k], tr(d["M2"][k])) - tr(MG); ob = c - tr(MG); g = np.random.default_rng(1)
    def med(x, y): r = lambda b: y - b * x; bs = np.linspace(-.5, 3, 351); s = [np.abs(r(b) - np.median(r(b))).sum() for b in bs]; return bs[int(np.argmin(s))]
    n = len(ob); bt = [med(pred[i], ob[i]) for i in g.integers(0, n, (300, n))]; print("  %d systems; expected reddening middle %.3f, 10 to 90 per cent %.3f to %.3f; seen middle %.3f; seen minus expected: middle %.3f +- %.3f, scatter %.3f" % (n, np.median(pred), *np.quantile(pred, (.1, .9)), np.median(ob), np.median(ob - pred), np.std([np.median((ob - pred)[i]) for i in g.integers(0, n, (300, n))]), np.diff(np.quantile(ob - pred, (.16, .84)))[0] / 2)); print("  seen against expected, slope %.2f +- %.2f (least absolute deviations, free level); ratio of the sums %.2f" % (med(pred, ob), np.std(bt), ob.sum() / pred.sum()))
if A_[0] == "limit":
    print("G. how much t(quiet) could be, bright stars that have not aged: ln L below the best when t(quiet) is held (everything else free)"); Z = {k: v for k, v in np.load(O29 / "after_zones_can.npz").items()}
    for lim in (4.5, 5.):
        u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1); br = np.isfinite(Z["y"]) & (Z["M"][:, 0] > lim); X, S = Z["X"][u], Z["S"][u]; i1 = np.where(br, cls(Z["y"]), 3 + np.where(np.isfinite(Z["y"]), 3, Z["l"]))[u]; i2 = (3 + Z["l"])[u]; q = i1 == 0; best = free(X, S, i1, i2, 7)[1]; o = []
        for t in (0, .01, .02, .04, .06):                                 # holding t for a class: the class's four sums are mixed beforehand, so that its star has no t left
            Y = X.copy(); Y[q, 0] = (1 - t) * X[q, 0] + t * X[q, 1]; Y[q, 2] = (1 - t) * X[q, 2] + t * X[q, 3]; Y[q, 1], Y[q, 3] = Y[q, 0], Y[q, 2]; Y[q, 6] = (1 - t) * X[q, 6] + t * X[q, 7]; Y[q, 7] = Y[q, 6]; o.append("%.2f: %.1f" % (t, best - free(Y, S, i1, i2, 7)[1]))
        print("  MG over %.1f (%d quiet stars) | " % (lim, q.sum()) + "  ".join(o))
if A_[0] == "held":
    print("H. pairs with both stars at MG 4.5 to 8, t held at what the bright unaged stars show (0.021): phi, and ln L below the free t"); from scipy.optimize import minimize_scalar
    for law in LAWS:
        Z = np.load(O29 / ("after_%s_can.npz" % law)); g = np.random.default_rng(3); o = []
        for z, nm in enumerate(("near", "far", "never used", "all")):
            u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1) & (Z["M"].min(1) > 4.5) & (Z["M"].max(1) < 8) & ((Z["l"] == z) | (z == 3)); X, S = Z["X"][u], Z["S"][u]; i = np.zeros(u.sum(), int); fr = free(X, S, i, i, 1)
            def hold(t, w=None):
                C = np.array([(1 - t) ** 2, t * (1 - t), t * (1 - t), t * t]); A = X[:, :4] @ C; B = (1 - t) * X[:, 4] + t * X[:, 5] + (1 - t) * X[:, 6] + t * X[:, 7]; Od = S / (1 - S); w = np.ones(len(S)) if w is None else w; r = minimize_scalar(lambda q: -(w * np.log((A + np.exp(q) * Od * B) / (1 + np.exp(q) * Od))).sum(), bounds=(-5, 3), method="bounded"); return np.exp(r.x), -r.fun
            v = [hold(t) for t in (.011, .021, .031)]; e = np.std([hold(.021, np.bincount(g.integers(0, len(S), len(S)), minlength=len(S)).astype(float))[0] for _ in range(30)]); o.append("%s %.2f+-%.2f (t 0.011: %.2f, 0.031: %.2f; ln L %.1f below t %.3f)" % (nm, v[1][0], e, v[0][0], v[2][0], fr[1] - v[1][1], fr[0][0]))
        print("  %-5s | " % law + " | ".join(o), flush=True)
if A_[0] == "why":
    print("I. where the extra red stars of the farther lists sit: pairs with both stars at MG 4.5 to 8; one t and one phi in each step (zones, canonical)"); Z = {k: v for k, v in np.load(O29 / "after_zones_can.npz").items()}; E_ = []
    for z in LISTS:
        y = np.load(R_ / "_external_data" / ("wbm7/pairs7.npz" if z == "N" else "wbm_shared/pairs.npz")); D, ok = lists(z); f = lambda k: y[z + "_main|" + k][ok].astype(float); d, s_ = f("d_pc"), f("sep_kAU"); E_.append(np.c_[d, s_ * 1e3 / d, np.zeros(len(d)), np.abs(f("b_gal"))])
    E_ = np.concatenate(E_); E_[:, 2] = Z["M"].max(1) + 5 * np.log10(E_[:, 0] / 10); u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1) & (Z["M"].min(1) > 4.5) & (Z["M"].max(1) < 8)
    for z, nm in enumerate(("near", "far", "never used")):
        for j, (n, bb) in enumerate((("distance", (0, 150, 250, 350, 500, 999)), ("angle", (0, 5, 8, 15, 40, 9999)), ("fainter G", (0, 12, 13, 14, 15, 20)), ("latitude", (0, 25, 40, 60, 91)))):
            o = []
            for lo, hi in zip(bb, bb[1:]):
                k = u & (Z["l"] == z) & (E_[:, j] >= lo) & (E_[:, j] < hi)
                if k.sum() > 150: i = np.zeros(k.sum(), int); p, _ = free(Z["X"][k], Z["S"][k], i, i, 1); e = boot(Z["X"][k], Z["S"][k], i, i, 1, 12); o.append("%g to %g: t %.3f+-%.3f phi %.2f (%d)" % (lo, hi, p[0], e[0], p[1], k.sum()))
            print("  %-10s %-9s " % (nm, n) + " | ".join(o), flush=True)
if A_[0] == "bright":
    print("J. all lists together, both stars at MG 4.5 to 8, by the fainter star's brightness: t and phi free, and phi with t held at 0.021"); L_ = []
    for z in LISTS: y = np.load(R_ / "_external_data" / ("wbm7/pairs7.npz" if z == "N" else "wbm_shared/pairs.npz")); L_.append(y[z + "_main|d_pc"][lists(z)[1]].astype(float))
    d = np.concatenate(L_)
    for law in LAWS:
        Z = np.load(O29 / ("after_%s_can.npz" % law)); G = Z["M"].max(1) + 5 * np.log10(d / 10); u = (Z["r"] < 1.1) & np.isfinite(Z["X"]).all(1) & (Z["M"].min(1) > 4.5) & (Z["M"].max(1) < 8); o = []
        for lo, hi in ((0, 13), (13, 13.5), (13.5, 14), (14, 14.5), (14.5, 15), (15, 20), (0, 13.5), (0, 14)):
            k = u & (G >= lo) & (G < hi); X, S = Z["X"][k], Z["S"][k]; i = np.zeros(k.sum(), int); p, L = free(X, S, i, i, 1); e = boot(X, S, i, i, 1, 40); l1, l0 = free(X, S, i, i, 1, phi=1.)[1], free(X, S, i, i, 1, phi=1e-6)[1]; o.append("G %g to %g (%d): t %.3f+-%.3f phi %.2f+-%.2f, ln L over 0 %.1f, over 1 %.1f" % (lo, hi, k.sum(), p[0], e[0], p[1], e[1], L - l0, L - l1))
        print("  " + law + "\n     " + "\n     ".join(o), flush=True)
if A_[0] == "plain":
    print("K. without any model: bright stars at MG 4.5 to 7, RUWE under 1.10; how many are redder than the middle line by more than a limit, beyond what the partner's own excess says (partner MG 4.5 to 9: its excess is taken off)"); Z = np.load(O29 / "after_zones_can.npz"); x, M, y = Z["x"], Z["M"], Z["y"]; u = (Z["r"] < 1.1) & np.isfinite(x).all(1) & np.isfinite(y) & (M[:, 0] > 4.5) & (M[:, 0] < 7) & (M[:, 1] < 9); D_ = x[:, 0] - x[:, 1]; med = np.median(D_[u & (y < 1.3)]); D_ = D_ - med
    for nm, k in (("quiet", u & (y < 1.3)), ("middle", u & (y >= 1.3) & (y < 2)), ("noisy", u & (y >= 2))): print("  %-6s %4d stars | redder by 0.05: %d, 0.08: %d, 0.12: %d | bluer by 0.05: %d, 0.08: %d, 0.12: %d | middle %.3f" % (nm, k.sum(), *[(D_[k] > a).sum() for a in (.05, .08, .12)], *[(D_[k] < -a).sum() for a in (.05, .08, .12)], np.median(D_[k])))
    k = (Z["r"] < 1.1) & np.isfinite(x).all(1) & np.isfinite(y) & (M[:, 0] > 4.5) & (y >= 2); o = np.argsort(x[k, 0]); print("  the noisy ones with MG over 4.5, excess of the star / of its partner (partner's MG):", "  ".join("%.2f/%.2f (%.1f)" % (a, b, c) for a, b, c in zip(x[k, 0][o], x[k, 1][o], M[k, 1][o]))); q = (Z["r"] < 1.1) & np.isfinite(x).all(1) & np.isfinite(y) & (M[:, 0] > 4.5) & (y < 1.3); print("  share with the star's own excess over 0.05, 0.08, 0.12: noisy", [round(float((x[k, 0] > a).mean()), 2) for a in (.05, .08, .12)], "quiet", [round(float((x[q, 0] > a).mean()), 3) for a in (.05, .08, .12)])
