"""The galaxies, who lives where, the fit on lone galaxies. The dynamical masses and random speeds of galaxies that
are not lone stay hidden (NaN) unless load(open_inside=True) is asked for; only s6_read.py asks."""
from common2 import *
from astropy.io import fits
from scipy.spatial import cKDTree


def systems():
    s = np.load(os.path.join(OUT, "systems.npy"))
    return dict(ra=s[:, 0], dec=s[:, 1], z=s[:, 2], sig=s[:, 3], r200=s[:, 4], n=s[:, 5], u=unit(s[:, 0], s[:, 1]))


def load(open_inside=False):
    h = fits.open(JAM)
    t = h[1].data
    f = lambda c: np.array(t[c], float)
    g = dict(ra=f("obj_ra"), dec=f("obj_dec"), z=f("z"), DA=f("DA"), Re=f("Re_arcsec_MGE"), logL=f("Lum_tot_MGE"),
             n=f("nsa_sersic_n"), q=1 - f("Eps_MGE"), ms=f("nsa_elpetro_mass"), Q=f("Qual"), rmax=f("rmax_arcsec"), sig=f("Sigma_Re"))
    ab = np.array(t["nsa_elpetro_absmag"], float)
    g["col"] = ab[:, 3] - ab[:, 4]
    for i, k in ((2, "mfl"), (4, "nfw"), (8, "free")):
        y = np.array(h[i].data["log_Mt_Re"], float)
        y[~(y > 5)] = np.nan
        g[k] = y
    g["s2"] = 2 * np.log10(np.where(g["sig"] > 0, g["sig"], np.nan))
    ids = np.array([str(x).strip() for x in t["mangaid"]])
    N = len(ids)
    # one entry per mangaid: best quality, then the widest field
    o = np.lexsort((-g["rmax"], -g["Q"], ids))
    first = np.zeros(N, bool)
    first[o[np.r_[True, ids[o][1:] != ids[o][:-1]]]] = True
    g["u"] = unit(g["ra"], g["dec"])

    S = systems()
    # nearest system on the sky in units of its r200, among those close in redshift
    cl = (S["sig"] >= 500) & (S["n"] >= 30)
    lonesys = np.where((S["sig"] >= 300) & (S["n"] >= 10))[0]
    allsys = np.where((S["sig"] >= 200) & (S["n"] >= 10))[0]
    best = {k: (np.full(N, -1), np.full(N, np.inf), np.full(N, np.inf)) for k in ("cl", "all")}
    near = np.zeros(N, bool)
    bcg = {k: np.zeros(N, bool) for k in ("cl", "all")}
    for i in allsys:
        th = 2 * np.arcsin(np.clip(np.linalg.norm(g["u"] - S["u"][i], axis=1) / 2, 0, 1))
        R = th * DA(S["z"][i]) * 1e3 / S["r200"][i]
        dv = np.abs(g["z"] - S["z"][i]) * C / (1 + S["z"][i]) / S["sig"][i]
        if S["sig"][i] >= 300:
            near |= (R < 3) & (dv < 3)
        ok = (R < 3) & (dv < 1.5)
        for k in ("cl", "all"):
            if k == "cl" and not cl[i]:
                continue
            idx, bR, bv = best[k]
            up = ok & (R < bR)
            idx[up], bR[up], bv[up] = i, R[up], dv[up]
        # the brightest galaxy near the centre: the brightest of all MaNGA galaxies within 0.1 r200 and 3 sigma
        c = np.where((R < 0.1) & (dv < 3) & np.isfinite(g["logL"]))[0]
        if len(c):
            b = c[np.argmax(g["logL"][c])]
            bcg["all"][b] = True
            bcg["cl"][b] |= cl[i]
    good = first & (g["Q"] >= 1) & (g["z"] > 0.015) & (g["z"] < 0.13) & (g["ms"] > 9.8)
    for k in ("logL", "Re", "col", "n", "q", "DA"):
        good &= np.isfinite(g[k])
    good &= (g["Re"] > 0) & (g["n"] > 0) & (g["col"] > 0) & (g["col"] < 1.2) & (g["q"] > 0)
    g["good"], g["bcg"], g["abcg"], g["lone"] = good, bcg["cl"], bcg["all"], good & ~near
    g["sys"], g["R"], g["dv"] = best["cl"]
    g["asys"], g["aR"], g["adv"] = best["all"]
    g["in"] = good & ~g["bcg"] & (g["sys"] >= 0) & (g["R"] < 0.5)
    g["S"], g["ncl"] = S, cl
    if not open_inside:
        for k in ("mfl", "nfw", "free", "s2"):
            g[k][~g["lone"]] = np.nan
        g["sig"][~g["lone"]] = np.nan
    return g


def at_distance(g, idx, sysidx, own=False):
    """log light, log Re (kpc), log z and the shift of the mass, with the system's redshift as the distance"""
    logL, z = g["logL"][idx].copy(), g["z"][idx].copy()
    d = np.zeros(len(idx))
    if sysidx is not None and not own:
        zc = g["S"]["z"][sysidx]
        d = np.log10(DA(zc) / DA(z))
        z = zc
    # luminosity distance goes as DA (1+z)^2; the change of (1+z) is under half a per cent and is left out
    return logL + 2 * d, np.log10(g["Re"][idx] * g["DA"][idx] * 1e3 / 206264.8) + d, np.log10(z), d


PIV = (10.3, 0.7, 0.68)


def design(L, R, c, n, q, lz, colour=True):
    a, b, c = L - PIV[0], R - PIV[1], c - PIV[2]
    X = [np.ones_like(a), a, b, a * a, a * b, b * b]
    if colour:
        X += [c, c * c, a * c, b * c]
    X += [n - 3, q - 0.6, lz + 1.4]
    return np.array(X).T


def fit(X, y, w=None, clip=3.0, start=None):
    """least squares with outliers beyond clip spreads left out; w: whole-number weights of a redraw"""
    w = np.ones(len(y)) if w is None else w
    ok = np.isfinite(y) & (w > 0)
    s = np.inf
    if start is not None:
        b, s = start
    for _ in range(12):
        k = ok & (np.abs(y - X @ b) < clip * s) if np.isfinite(s) else ok
        A = X[k] * w[k, None]
        b = np.linalg.solve(X[k].T @ A, A.T @ y[k])
        r = y[k] - X[k] @ b
        s2 = np.sqrt(np.average(r * r, weights=w[k]))
        if np.isfinite(s) and abs(s2 - s) < 1e-5:
            break
        s = s2
    return b, s2


def mean_clipped(r, s, w=None, clip=3.0):
    """mean of r with those farther than clip * s from the sample's own middle left out"""
    w = np.ones(len(r)) if w is None else w
    ok = np.isfinite(r) & (w > 0)
    if ok.sum() == 0:
        return np.nan, 0
    m = np.median(r[ok])
    for _ in range(12):
        k = ok & (np.abs(r - m) < clip * s)
        if not k.any():
            return m, 0
        m2 = np.average(r[k], weights=w[k])
        if abs(m2 - m) < 1e-6:
            break
        m = m2
    return m2, int(k.sum())
