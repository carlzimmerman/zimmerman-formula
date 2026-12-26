"""WBM20 step 2: the census of resolved companions in wide pairs. Positions, brightness, distances only; no speed. argv: table | show
table: small table of pairs and companions (`_external_data/wbm20/census.npz`). Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_find import *
MASS = P.mass_of_MG


def table():
    S = full(); z = np.load(OUT / "pairs.npz"); i, j = z["i"], z["j"]; t = np.load(OUT / "third.npz"); av = np.load(B.SIDE / "AV_sfd98.npz")["av"]; e = S["parallax_error"].astype(float); p = S["parallax"].astype(float); w = e ** -2.; pm = (w[i] * p[i] + w[j] * p[j]) / (w[i] + w[j]); d = 1e3 / pm; X = [vec(S["ra"][k], S["dec"][k]) for k in (i, j)]; th = np.linalg.norm(X[0] - X[1], axis=1) * AS; G = S["phot_g_mean_mag"]
    o = dict(id1=S["source_id"][i], id2=S["source_id"][j], i=i, j=j, d=d, s=th * d / 1e3, th=th, G1=G[i], G2=G[j], M1=MASS(G[i] - 5 * np.log10(d / 10)), M2=MASS(G[j] - 5 * np.log10(d / 10)), av=np.maximum(av[i], av[j]), snr=np.minimum(p[i] / e[i], p[j] / e[j]), b=S["b"][i])
    for k in ("ruwe", "ipd_frac_multi_peak"): o[k + "1"], o[k + "2"] = S[k][i], S[k][j]
    n = np.bincount(np.r_[i, j], minlength=len(p)); o["n1"], o["n2"] = n[i], n[j]
    h, c = t["host"], t["comp"]; o.update(c_host=h, c_comp=c, c_th=t["th"], c_G=G[c], c_GH=G[h], c_dp=(p[h] - p[c]) / np.hypot(e[h], e[c]), c_pmdiff=np.hypot(S["pmra"][h] - S["pmra"][c], S["pmdec"][h] - S["pmdec"][c]) / (LIM * p[h] ** 1.5 * t["th"] ** -.5), c_snr=p[c] / e[c])
    np.savez(OUT / "census.npz", **o); print("pairs", len(i), "companions", len(h))


def load(smin=2., smax=30.):
    """pairs with every cut of the lists that has nothing to do with a companion, and for each star its nearest companion"""
    z = dict(np.load(OUT / "census.npz")); q = (z["d"] < 500) & (z["snr"] > 40) & (z["av"] < .5) & (z["s"] > smin) & (z["s"] < smax) & (z["M1"] + z["M2"] > .464) & (z["M1"] + z["M2"] < 4.31) & (abs(z["b"]) > 15); D = {k: v[q] for k, v in z.items() if not k.startswith("c_") and len(v) == len(q)}; C = {k[2:]: v for k, v in z.items() if k.startswith("c_")}; return D, C


def attach(D, C):
    """nearest companion of each star of each pair, not the partner itself and not nearer to the partner; arrays of shape (pairs, 2): angle, brightness difference (companion minus star), or nan"""
    o = np.argsort(C["th"]); h, c, t, g = C["host"][o], C["comp"][o], C["th"][o], C["G"][o] - C["GH"][o]; f = {}
    for a, b, x, y in zip(h.tolist(), c.tolist(), t.tolist(), g.tolist()): f.setdefault(a, []).append((b, x, y))
    T, DG, N = [np.full((len(D["i"]), 2), np.nan) for _ in range(3)]
    for k, (a, b, th) in enumerate(zip(D["i"].tolist(), D["j"].tolist(), D["th"].tolist())):
        for m, (s, r) in enumerate(((a, b), (b, a))):
            for q, x, y in f.get(s, ()):
                if q != r and x < .5 * th: T[k, m], DG[k, m] = x, y; break
    return T, DG


def once(D, C):
    """each system once: a triple whose inner two stars are both brighter than 17 stands in the list twice (each of them with the outer star); the entry seen from the fainter of the two is left out"""
    T, DG = attach(D, C); k = ~(DG < 0).any(1); return {a: b[k] for a, b in D.items()}, T[k], DG[k]


if __name__ == "__main__":
    if sys.argv[1] == "table": table()
    else:
        D, C = load(); D, T, DG = once(D, C); d, s = D["d"], D["s"]; a = T * d[:, None] / 1e3; MH = np.stack([D["M1"], D["M2"]], 1); print("pairs", len(d), "| with a resolved companion of either star:", int(np.isfinite(T).any(1).sum()), "| near", int((d < 250).sum()), "far", int((d >= 250).sum()))
        print("share of stars with a companion at a given projected distance (kAU), by distance (pc); all brightness differences")
        AB = np.array([.02, .05, .1, .2, .3, .5, 1, 2]); print("          n stars ", " ".join("%9s" % ("%g-%g" % x) for x in zip(AB[:-1], AB[1:])))
        for lo, hi in ((0, 60), (60, 100), (100, 150), (150, 200), (200, 250), (250, 350), (350, 500)):
            q = (d >= lo) & (d < hi); n = 2 * q.sum(); print("%3d-%3d %9d  " % (lo, hi, n), " ".join("%.4f(%3d)" % (((a[q] >= x) & (a[q] < y)).sum() / n, ((a[q] >= x) & (a[q] < y)).sum()) for x, y in zip(AB[:-1], AB[1:])))
        print("brightness difference against angle (counts, d < 150 pc)"); q = d < 150; TB = np.array([.1, .3, .5, .7, 1, 1.5, 2, 3, 5, 10, 30]); GB = np.array([-8, -1, 1, 2, 3, 4, 5, 6, 7, 8, 12]); H = np.histogram2d(T[q].ravel(), DG[q].ravel(), (TB, GB))[0].astype(int); print("  angle   dG:", " ".join("%5d" % x for x in GB[1:])); [print("  %4.1f-%4.1f  " % (TB[k], TB[k + 1]), " ".join("%5d" % x for x in H[k])) for k in range(len(TB) - 1)]
        print("share with a companion at 0.1 to 0.2 / 0.2 to 0.3 kAU by the pair's separation, d < 150 / < 250 pc"); SB = np.array([2, 3, 4.5, 7, 11, 18, 30])
        for dm in (150, 250): print("  d <", dm, " ".join("%g-%g: %s" % (x, y, "/".join("%.4f(%d)" % (((a[q] >= l) & (a[q] < h)).sum() / max(1, 2 * q.sum()), ((a[q] >= l) & (a[q] < h)).sum()) for l, h in ((.1, .2), (.2, .3)))) for x, y in zip(SB[:-1], SB[1:]) for q in [(d < dm) & (s >= x) & (s < y)]))
