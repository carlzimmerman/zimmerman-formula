"""WFI5: a second set of images (KiDS DR4 bright sample) round the same hosts. a2: companions missing from DESI's target list; d: the same companions' brightness in both;
f: noise of DESI's star masses from three sets of masses. stages: check (KiDS moved by 5 arcmin), real. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import json, os, sys
import numpy as np, wfi5_lib as L
from scipy.spatial import cKDTree
OUT = []; ZN = {"IN": [0, 1], "IN60": [1], "HEAVY": [0, 1, 2, 3, 4], "HEAVY60": [1, 2, 3, 4]}


def say(t): print(t, flush=True); OUT.append(t)


def kids():
    from astropy.io import fits
    p = os.path.join(L.EXT, "lam1_kids_bright_2026_11_03", "KiDS_DR4_brightsample"); a = fits.open(p + ".fits", memmap=True)[1].data; b = fits.open(p + "_LePhare.fits", memmap=True)[1].data; g = lambda t, k: np.asarray(t[k]).astype(float)
    return dict(ra=g(a, "RAJ2000"), de=g(a, "DECJ2000"), m=g(a, "MAG_AUTO_CALIB"), z=g(a, "zphot_ANNz2"), ok=np.asarray(a["masked"]) == 0, lm=g(b, "MASS_BEST"))


ang = lambda arcsec: 2 * np.sin(np.radians(arcsec / 3600) / 2)


def match(X, Y, r=2.):
    d, j = cKDTree(Y).query(X, distance_upper_bound=ang(r)); return np.where(np.isfinite(d), j, -1)


def near(X, T, hx, DA, rmax=1000.):
    """pairs host, target, distance in kpc"""
    i, j = L.flat(T.query_ball_point(hx, 2 * np.sin(rmax / DA / 2), workers=3), 0); return i, j, 2 * np.arcsin(np.linalg.norm(hx[i] - X[j], axis=1) / 2) * DA[i]


def boot(num, den, w, area=None, n=200, seed=3):
    """ratio per ring from per-host sums, with redraws of hosts (first row: real). area: ring over far ring; then chance neighbours are taken off the inner columns first (the last column is the far ring)"""
    g = np.random.default_rng(seed); M = np.vstack([np.ones(len(w)), g.poisson(1., (n, len(w)))]) * w; a, b = M @ num, M @ den; r = a[:, -1:] / np.maximum(b[:, -1:], 1e-9)
    if area is not None: a, b = a[:, :-1] - a[:, -1:] * area, b[:, :-1] - b[:, -1:] * area
    v = a / np.maximum(b, 1e-9); return np.hstack([v, r]) if area is not None else v


if __name__ == "__main__":
    st = sys.argv[1]; W = L.cached("world", L.world); K = L.cached("kids", kids); de = K["de"] + (5 / 60. if st == "check" else 0.); KX = L.unit(K["ra"], de); KX0 = L.unit(K["ra"], K["de"]); S = {s: L.cached("sky_" + s, None) for s in L.SM}
    q = np.flatnonzero((W["de"] > -4.5) & (W["de"] < 4.5) | (W["de"] < -25)); DX = W["X"]; k2d = np.full(len(K["m"]), -1); m = match(KX0, DX[q]); k2d[m >= 0] = q[m[m >= 0]]; d2k = np.full(len(W["z"]), -1); m = match(DX[q], KX0); d2k[q[m >= 0]] = m[m >= 0]
    # inside DESI's footprint: of the KiDS galaxies brighter than 19.0 between 1 and 6 arcmin at least five, and at least 70 per cent of them DESI targets; and the other way round for DESI targets
    def inside(X, Y, good):
        T = cKDTree(Y); a = T.query_ball_point(X, ang(360), workers=3); b = T.query_ball_point(X, ang(60), workers=3); n = np.array([[len(x), good[x].sum() if len(x) else 0, len(y), good[y].sum() if len(y) else 0] for x, y in zip(a, b)]).reshape(-1, 4); c, g = n[:, 0] - n[:, 2], n[:, 1] - n[:, 3]; return (c >= 5) & (g >= .7 * c)
    br = np.flatnonzero(K["ok"] & (K["m"] < 19.)); hosts = {}; R = {k: [] for k in ("lost", "all", "klost", "kall", "dm", "n", "cls", "red", "s")}
    fld = np.flatnonzero((d2k >= 0) & W["ms"] & (W["z"] > .02) & (W["z"] < .22)); fk = d2k[fld]; fd = W["mag"][fld] - K["m"][fk]; good = K["ok"][fk] & (np.abs(fd) < 1.); fld, fd = fld[good], fd[good]; FT = cKDTree(np.c_[W["mag"][fld] / .3, W["gr"][fld] / .05, W["z"][fld] / .02])
    for s in L.SM:
        H = S[s]; h = H["h"]; c = np.flatnonzero(H["iso"] & (d2k[h] >= 0)); c = c[K["ok"][d2k[h[c]]]]; c = c[inside(DX[h[c]], KX0[br], k2d[br] >= 0)]; hx = DX[h[c]]; DA = L.DC(H["z"][c]) / (1 + H["z"][c]) * 1e3; n = len(c); mh = W["mag"][h[c]]
        i, j, r = near(KX, cKDTree(KX), hx, DA); g = L.ringof(r); k = (g >= 0) & K["ok"][j] & (K["m"][j] < 19.3) & (K["m"][j] > mh[i]) & (np.abs(K["z"][j] - H["z"][c][i]) < .06) & (r > 15); i, j, g = i[k], j[k], g[k]
        uj, iv = np.unique(j, return_inverse=True); f = inside(KX[uj], KX0[br], k2d[br] >= 0)[iv] if st == "real" else np.ones(len(j), bool); i, j, g = i[f], j[f], g[f]; lost = (match(KX[j], DX[q]) < 0) if st == "real" else (k2d[j] < 0)
        R["all"].append(np.bincount(i * 6 + g, minlength=n * 6).reshape(n, 6)); R["lost"].append(np.bincount(i * 6 + g, lost, n * 6).reshape(n, 6))
        I, J, Rr, dv = H["I"], H["J"], H["R"], H["dv"]; new = np.full(len(h), -1); new[c] = np.arange(n); k = new[I] >= 0; i, j, g = new[I[k]], J[k], L.ringof(Rr[k]); k = (W["mag"][j] < 19.2) & (W["mag"][j] > mh[i]); i, j, g = i[k], j[k], g[k]; R["kall"].append(np.bincount(i * 6 + g, minlength=n * 6).reshape(n, 6)); R["klost"].append(np.bincount(i * 6 + g, d2k[j] < 0, n * 6).reshape(n, 6))
        k = d2k[j] >= 0; i, j, g = i[k], j[k], g[k]; k = K["ok"][d2k[j]]; i, j, g = i[k], j[k], g[k]; x = W["mag"][j] - K["m"][d2k[j]]; k = np.abs(x) < 1.; i, j, g, x = i[k], j[k], g[k], x[k]; ref = FT.query(np.c_[W["mag"][j] / .3, W["gr"][j] / .05, W["z"][j] / .02], k=60)[1]; x = x - np.median(fd[ref], 1); R["dm"].append(np.bincount(i * 6 + g, np.clip(x, -.4, .4), n * 6).reshape(n, 6)); R["n"].append(np.bincount(i * 6 + g, minlength=n * 6).reshape(n, 6))
        R["cls"].append(H["lm"][c]); R["red"].append(H["red"][c]); R["s"].append(np.full(n, L.SM.index(s))); hosts[s] = n
    R = {k: np.concatenate(v) for k, v in R.items()}; w = np.ones(len(R["cls"])); pr = lambda v: " ".join(f"{x:+.3f}" for x in v)
    say(f"stage {st}; hosts with both sets of images: " + ", ".join(f"{s} {n}" for s, n in hosts.items()) + f"; rings {', '.join(f'{a:.0f}-{b:.0f}' for a, b in zip(L.ED[:-1], L.ED[1:]))}, 700-1000 kpc"); J = {"hosts": hosts}
    for nm, lab in (("all", np.ones(len(w), bool)), ("red", R["red"])):
        for z, rg in ZN.items():
            u = lab & ((R["cls"] >= 11.2) if z.startswith("HEAVY") else True); c = lambda k: np.c_[R[k][u][:, rg].sum(1), R[k][u][:, 5]].astype(float)
            ar = L.AR[rg].sum() / L.ARG; a = boot(c("lost"), c("all"), w[u], ar if st == "real" else None); b = boot(c("klost"), c("kall"), w[u], ar); d = boot(c("dm"), c("n"), w[u]); f = lambda v: -np.log((1 - v[:, 0]) / (1 - v[:, 1])); A, B, D = f(a), f(b), d[:, 0] - d[:, 1]
            J[f"{nm} {z}"] = dict(a2=[A[0], A[1:].std()], k=[B[0], B[1:].std()], d=[D[0], D[1:].std()], n=[float(c("all")[:, 0].sum()), float(c("n")[:, 0].sum())])
            say(f"{nm} {z}: in KiDS, not in DESI's list, S(a2) {A[0]:+.3f} +- {A[1:].std():.3f} (share lost {a[0, 0]:.3f}, far ring {a[0, 1]:.3f}, {c('all')[:, 0].sum():.0f} galaxies); in DESI, not in KiDS {B[0]:+.3f} +- {B[1:].std():.3f} (lost {b[0, 0]:.3f}, far {b[0, 1]:.3f}); DESI less KiDS magnitude, near less far {D[0]:+.3f} +- {D[1:].std():.3f}")
        a, b, d = boot(R["lost"][lab], R["all"][lab], w[lab], L.AR / L.ARG if st == "real" else None), boot(R["klost"][lab], R["kall"][lab], w[lab], L.AR / L.ARG), boot(R["dm"][lab], R["n"][lab], w[lab]); say(f"{nm} by ring: lost by DESI {pr(a[0])} (+- {pr(a[1:].std(0))}); lost by KiDS {pr(b[0])} (+- {pr(b[1:].std(0))}); magnitude {pr(d[0])} (+- {pr(d[1:].std(0))})")
    if st == "check":
        a = J["all IN"]["a2"]; g = abs(a[0]) < 2 * a[1]; J = dict(ok=bool(g)); say("check 4, KiDS moved by 5 arcmin: " + ("PASS" if g else "FAIL"))
    else:                                                          # f: three sets of masses
        Wi = np.load(os.path.join(L.EXT, "mss1_blind", "match.npz"))["wis"]; k = np.flatnonzero((W["fl"] == 0) & (d2k >= 0) & (Wi > 9) & (Wi < 12.5) & (W["z"] > .02) & (W["z"] < .2)); kk = d2k[k]; DL = lambda z: np.log10(L.DC(z) * (1 + z)); m3 = K["lm"][kk] + 2 * (DL(W["z"][k]) - DL(np.maximum(K["z"][kk], .005))); g = (np.abs(m3 - W["lm"][k]) < 1.5) & (np.abs(K["z"][kk] - W["z"][k]) < .06) & K["ok"][kk]; k, m3 = k[g], m3[g]; D, V = W["lm"][k], Wi[k]; rs = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
        for nm, u in (("all above 10.6", D > 10.6), ("red above 10.6", (D > 10.6) & W["q"][k]), ("red above 11.1", (D > 11.1) & W["q"][k])):
            def hat(q):
                a, b, c = D[q], V[q], m3[q]; t = lambda y: y - np.polyval(np.polyfit(a, y, 1), a) + a * 0; x1, x2, x3 = (rs(a - b), rs(a - c), rs(b - c)); return np.array([(x1 ** 2 + x2 ** 2 - x3 ** 2) / 2, (x1 ** 2 + x3 ** 2 - x2 ** 2) / 2, (x2 ** 2 + x3 ** 2 - x1 ** 2) / 2, x1, x2, x3])
            q = np.flatnonzero(u); g = np.random.default_rng(5); v = hat(q); e = np.std([hat(q[g.integers(0, len(q), len(q))]) for _ in range(200)], 0); sg = np.sign(v[:3]) * np.sqrt(np.abs(v[:3])); es = e[:3] / 2 / np.maximum(np.abs(sg), .02); J["hat " + nm] = [float(sg[0]), float(es[0])]; say(f"f, {nm}, {len(q)} galaxies: noise of DESI {sg[0]:.3f} +- {es[0]:.3f}, Wisconsin {sg[1]:.3f}, KiDS {sg[2]:.3f} dex; spreads DESI-Wisconsin {v[3]:.3f}, DESI-KiDS {v[4]:.3f}, Wisconsin-KiDS {v[5]:.3f}")
        U = L.cached("um", L.um); x = U["lm"] - U["true"]; u = U["lm"] > 10.5; J["um noise"] = float(rs(x[u])); say(f"the simulation's observed star masses already scatter round its true ones by {rs(x[u]):.3f} dex")
    json.dump(J, open(os.path.join(L.HERE, f"wfi5_kids_{st}.json"), "w"), indent=0); open(os.path.join(L.HERE, f"wfi5_kids_{st}.out"), "w").write("\n".join(OUT) + "\n")
