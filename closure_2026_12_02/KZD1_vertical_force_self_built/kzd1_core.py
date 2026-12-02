#!/usr/bin/env python3
"""KZD1 measurement core (criteria FROZEN_CRITERIA.md sections 1-4). Imported by kzd1_twin.py and kzd1_run.py.

prepare(table, cfg) -> star arrays in the Galactocentric frame (R, z folded, v_R, v_z, error terms, density / kinematic
flags); measure(stars, cfg) -> K_z / (2 pi G) per cell and the R0 quantities. KZD1_MUTATE=1 drops the d<v_z^2>/dz term
(twin T3 only). kappa = 1/2 FITTED. Adopts nothing.
"""
import os, math
import numpy as np

MUTATE = os.environ.get("KZD1_MUTATE", "0") == "1"
TWO_PI_G = 2 * math.pi * 4.30091e-6 * 1e6          # (km/s)^2 kpc^-1 per Msun pc^-2
R0_MODEL = 8.122
P1_R = [5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]
P1_Z = [0.5, 1.1, 2.0]
R0_Z = [1.1, 2.0]
SL_EDGES = np.round(np.arange(0.2, 3.0 + 1e-9, 0.1), 3)
SL_MID = 0.5 * (SL_EDGES[1:] + SL_EDGES[:-1])
AK = 4.740470463533348                                # km/s per (mas/yr * kpc)

BASE_CFG = dict(R0=8.178, zsun=0.0208, vsun=(5.1, 247.3, 7.8), b_min=20.0, d_max=6.3, M_lo=-1.0, M_hi=1.0,
                bias_mult=1.0, h_sigma=3.5, tilt=True, window=0.5, hemi="both", dered=False, half_width=0.5,
                min_slices=5, min_n=30, min_vol=0.002, hR_default=2.6, dlnR_span=1.5, grad_corr=True, hR_w=2.6, estimator="global")


# ------------------------------------------------------------------ frame
def _gal_to_icrs_matrix():
    # rows: ICRS unit vectors expressed in Galactic? We need M with v_gal = M v_icrs (Hipparcos / astropy definition).
    return np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                     [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                     [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])


M_IG = _gal_to_icrs_matrix()        # v_gal = M_IG @ v_icrs


def galactocentric(l, b, d, pml, pmb, rv, cfg):
    """Heliocentric Galactic (l, b in deg; d kpc; pm_l*, pm_b mas/yr; rv km/s) -> Galactocentric (x, y, z, vx, vy, vz)
    with the Sun at x = -R0 and height z_sun (astropy Galactocentric convention, small tilt from z_sun applied)."""
    lr, br = np.radians(l), np.radians(b)
    cl, sl, cb, sb = np.cos(lr), np.sin(lr), np.cos(br), np.sin(br)
    xh, yh, zh = d * cb * cl, d * cb * sl, d * sb
    vl, vb = AK * pml * d, AK * pmb * d
    vxh = rv * cb * cl - vl * sl - vb * sb * cl
    vyh = rv * cb * sl + vl * cl - vb * sb * sl
    vzh = rv * sb + vb * cb
    R0, zs = cfg["R0"], cfg["zsun"]
    th = math.asin(zs / R0)                     # rotation about y that puts the Sun at height z_sun
    c, s = math.cos(th), math.sin(th)
    x0 = xh - R0                                # Sun at (-R0, 0, 0) before the tilt
    x = c * x0 + s * zh; z = -s * x0 + c * zh
    vx = c * vxh + s * vzh; vz = -s * vxh + c * vzh
    vs = cfg["vsun"]
    return x, yh, z, vx + vs[0], vyh + vs[1], vz + vs[2]


def pm_icrs_to_gal(ra, dec, pmra, pmdec):
    """Rotate (pmra*, pmdec) to (pm_l*, pm_b) at each position."""
    ar, dr = np.radians(ra), np.radians(dec)
    # unit vectors of the local ICRS east / north in ICRS cartesian
    pE = np.stack([-np.sin(ar), np.cos(ar), np.zeros_like(ar)])
    pN = np.stack([-np.sin(dr) * np.cos(ar), -np.sin(dr) * np.sin(ar), np.cos(dr)])
    r = np.stack([np.cos(dr) * np.cos(ar), np.cos(dr) * np.sin(ar), np.sin(dr)])
    with np.errstate(all='ignore'):   # numpy/Accelerate emits spurious matmul warnings
        rg = M_IG @ r
    lg = np.arctan2(rg[1], rg[0]); bg = np.arcsin(np.clip(rg[2], -1, 1))
    gE = np.stack([-np.sin(lg), np.cos(lg), np.zeros_like(lg)])
    gN = np.stack([-np.sin(bg) * np.cos(lg), -np.sin(bg) * np.sin(lg), np.cos(bg)])
    with np.errstate(all='ignore'):   # numpy/Accelerate emits spurious matmul warnings
        v = M_IG @ (pE * pmra + pN * pmdec)
    return np.sum(v * gE, 0), np.sum(v * gN, 0), np.degrees(lg) % 360, np.degrees(bg)


def lb_to_radec(l, b):
    lr, br = np.radians(l), np.radians(b)
    rg = np.stack([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])
    with np.errstate(all='ignore'):   # numpy/Accelerate emits spurious matmul warnings
        r = M_IG.T @ rg
    return np.degrees(np.arctan2(r[1], r[0])) % 360, np.degrees(np.arcsin(np.clip(r[2], -1, 1)))


# ------------------------------------------------------------------ sample
def prepare(T, cfg):
    """T: dict of numpy arrays (query columns; for mocks the same names). Returns the star arrays."""
    plx = T["parallax"] - cfg["bias_mult"] * np.nan_to_num(T.get("tentative_parallax_bias", np.zeros_like(T["parallax"])))
    good = (plx > 0) & (T["parallax_error"] > 0)
    plx = np.where(good, plx, np.nan)
    d = 1.0 / plx
    Mobs = T["phot_g_mean_mag"] + 5 * np.log10(plx) - 10
    if cfg["dered"]:
        e = T.get("ebpminrp")
        Mobs = Mobs - 2.0 * e
    sel = good & np.isfinite(Mobs) & (Mobs >= cfg["M_lo"]) & (Mobs <= cfg["M_hi"]) & (T["bp_rp"] >= 0.9) & \
        (T["ruwe"] < 1.4) & (T["parallax"] / T["parallax_error"] >= 5) & (np.abs(T["b"]) >= cfg["b_min"]) & (d <= cfg["d_max"])
    ix = np.where(sel)[0]
    l, b, dd = T["l"][ix], T["b"][ix], d[ix]
    ra, dec = lb_to_radec(l, b)
    pml, pmb, _, _ = pm_icrs_to_gal(ra, dec, T["pmra"][ix], T["pmdec"][ix])
    rv = T["radial_velocity"][ix]
    kin = np.isfinite(rv)
    if "radial_velocity_origin" in T:
        kin &= (T["radial_velocity_origin"][ix] == "all_source_rvs")
    if "rv_chisq_pvalue" in T:
        p, gof, nt = T["rv_chisq_pvalue"][ix], T["rv_renormalised_gof"][ix], T["rv_nb_stat_transits_robust"][ix]
        var = (np.nan_to_num(p, nan=1.0) < 0.01) & (np.nan_to_num(gof, nan=0.0) > 4) & (np.nan_to_num(nt, nan=0.0) >= 10)
        kin &= ~var
    rv0 = np.where(kin, rv, 0.0)
    x, y, z, vx, vy, vz = galactocentric(l, b, dd, pml, pmb, rv0, cfg)
    R = np.hypot(x, y)
    vR = (x * vx + y * vy) / R
    vphi = (y * vx - x * vy) / R            # positive in the sense of Galactic rotation (the Sun's v_y > 0)
    # error propagation by finite differences (parallax, pmra, pmdec with correlation, rv)
    def vel(dplx=0.0, dpa=0.0, dpd=0.0, drv=0.0):
        p2 = plx[ix] + dplx
        pl2, pb2, _, _ = pm_icrs_to_gal(ra, dec, T["pmra"][ix] + dpa, T["pmdec"][ix] + dpd)
        X = galactocentric(l, b, 1.0 / p2, pl2, pb2, rv0 + drv, cfg)
        RR = np.hypot(X[0], X[1])
        return (X[0] * X[3] + X[1] * X[4]) / RR, X[5]
    eps = 1e-3
    sp, sa, sd = T["parallax_error"][ix], T["pmra_error"][ix], T["pmdec_error"][ix]
    srv = np.where(kin, np.nan_to_num(T["radial_velocity_error"][ix], nan=0.0), 0.0)
    J = {}
    for k, kw in (("p", dict(dplx=eps)), ("a", dict(dpa=eps)), ("d", dict(dpd=eps)), ("r", dict(drv=eps))):
        a, c = vel(**kw); J[k] = ((a - vR) / eps, (c - vz) / eps)
    rho = np.nan_to_num(T.get("pmra_pmdec_corr", np.zeros_like(T["pmra"]))[ix])
    def cov(i, j):
        v = (J["p"][i] * J["p"][j] * sp ** 2 + J["a"][i] * J["a"][j] * sa ** 2 + J["d"][i] * J["d"][j] * sd ** 2
             + (J["a"][i] * J["d"][j] + J["d"][i] * J["a"][j]) * rho * sa * sd + J["r"][i] * J["r"][j] * srv ** 2)
        return v
    S = dict(R=R, z=z, az=np.abs(z), sgn=np.sign(z), vR=vR, vz=vz, vphi=vphi, evz2=cov(1, 1), evRvz=cov(0, 1),
             kin=kin, src=ix, N=len(ix))
    vabs = np.sqrt(vR ** 2 + vz ** 2 + (vphi - 220.0) ** 2)
    S["kin"] = kin & (vabs < 600.0)
    return S


# ------------------------------------------------------------------ effective volume (Monte Carlo, seed 1)
_VOL = {}


def eff_volume(cfg, annuli, n=20_000_000):
    key = (cfg["R0"], cfg["zsun"], cfg["b_min"], cfg["d_max"], cfg["half_width"], tuple(np.round(annuli, 4)), cfg["hemi"])
    if key in _VOL:
        return _VOL[key]
    rng = np.random.default_rng(1)
    dm = cfg["d_max"]; V = np.zeros((len(annuli), len(SL_MID)))
    vol_sphere = 4 / 3 * math.pi * dm ** 3
    done = 0
    while done < n:
        m = min(2_000_000, n - done)
        u = rng.uniform(-dm, dm, size=(m, 3)); r = np.linalg.norm(u, axis=1); u = u[r <= dm]; r = r[r <= dm]
        b = np.degrees(np.arcsin(u[:, 2] / np.maximum(r, 1e-12)))
        u = u[np.abs(b) >= cfg["b_min"]]
        l = np.degrees(np.arctan2(u[:, 1], u[:, 0])); bb = np.degrees(np.arcsin(u[:, 2] / np.linalg.norm(u, axis=1)))
        x, y, z, _, _, _ = galactocentric(l, bb, np.linalg.norm(u, axis=1), 0 * l, 0 * l, 0 * l, cfg)
        if cfg["hemi"] == "north": keep = z > 0
        elif cfg["hemi"] == "south": keep = z < 0
        else: keep = np.ones(len(z), bool)
        R = np.hypot(x, y)[keep]; az = np.abs(z)[keep]
        iz = np.searchsorted(SL_EDGES, az) - 1
        okz = (iz >= 0) & (iz < len(SL_MID))
        for i, Rm in enumerate(annuli):
            k = okz & (np.abs(R - Rm) <= cfg["half_width"])
            V[i] += np.bincount(iz[k], minlength=len(SL_MID))
        done += m
    V *= (2 * dm) ** 3 / n
    _VOL[key] = V
    return V


# ------------------------------------------------------------------ measurement
def slice_moments(S, Rm, cfg, w=None):
    """Per-slice counts and moments in the annulus centred on Rm (measured frame)."""
    a = np.abs(S["R"] - Rm) <= cfg["half_width"]
    if cfg["hemi"] == "north": a &= S["z"] > 0
    elif cfg["hemi"] == "south": a &= S["z"] < 0
    iz = np.searchsorted(SL_EDGES, S["az"]) - 1
    a &= (iz >= 0) & (iz < len(SL_MID))
    W = np.ones(S["N"]) if w is None else w
    nb = len(SL_MID)
    # departure D1: radial gradients inside the annulus mapped to its centre (declared scales; varied as systematic (g))
    dR = S["R"] - Rm
    gd = np.exp(dR / cfg["hR_w"]) if cfg["grad_corr"] else np.ones(S["N"])
    gk = np.exp(dR / cfg["h_sigma"]) if cfg["grad_corr"] else np.ones(S["N"])
    Nd = np.bincount(iz[a], weights=(W * gd)[a], minlength=nb)
    k = a & S["kin"]
    Wk = W[k]; izk = iz[k]; f = np.sqrt(gk[k])
    vz = S["vz"][k] * S["sgn"][k] * f; vR = S["vR"][k] * f
    Nk = np.bincount(izk, weights=Wk, minlength=nb)
    def mean(x):
        return np.bincount(izk, weights=Wk * x, minlength=nb) / np.maximum(Nk, 1e-12)
    m2 = mean(vz ** 2); m4 = mean(vz ** 4)
    vz2 = m2 - mean(S["evz2"][k] * f ** 2)
    evz2 = np.sqrt(np.maximum(m4 - m2 ** 2, 1e-6) / np.maximum(Nk, 1))
    x = vR * vz
    mx = mean(x); mx2 = mean(x ** 2)
    vRvz = mx - mean(S["evRvz"][k] * S["sgn"][k] * f ** 2)
    evRvz = np.sqrt(np.maximum(mx2 - mx ** 2, 1e-6) / np.maximum(Nk, 1))
    return Nd, Nk, vz2, evz2, vRvz, evRvz


def cell_fit(mom, V, zc, cfg):
    Nd, Nk, vz2, evz2, vRvz, evRvz = mom
    win = (np.abs(SL_MID - zc) <= cfg["window"] + 1e-9) & (V > cfg["min_vol"]) & (Nd >= cfg["min_n"]) & (Nk >= cfg["min_n"])
    if win.sum() < cfg["min_slices"]:
        return None
    zz = SL_MID[win] - zc
    lnu = np.log(Nd[win] / V[win])
    cn = np.polyfit(zz, lnu, 2, w=np.sqrt(Nd[win]))
    cv = np.polyfit(zz, vz2[win], 2, w=1 / evz2[win])
    zt = SL_MID[win]; wt = 1 / evRvz[win] ** 2
    k = np.sum(wt * zt * vRvz[win]) / np.sum(wt * zt ** 2)
    return dict(lnu=cn[2], dlnu=cn[1], vz2=cv[2], dvz2=cv[1], vRvz=k * zc, nsl=int(win.sum()))


def _dexp(z, a1, h1, a2, h2):
    return np.logaddexp(a1 - z / h1, a2 - z / h2)


def annulus_fit_global(mom, V, cfg):
    """Departure D2: per annulus, ln nu(z) and ln P(z) (P = nu <v_z^2>) each fitted by a sum of two exponentials over
    every valid slice; <v_R v_z> = k z over every valid slice. None if fewer than 8 valid slices or a span < 1.0 kpc."""
    from scipy.optimize import curve_fit
    Nd, Nk, vz2, evz2, vRvz, evRvz = mom
    ok = (V > cfg["min_vol"]) & (Nd >= cfg["min_n"]) & (Nk >= cfg["min_n"]) & (vz2 > 0)
    if ok.sum() < 8 or SL_MID[ok].max() - SL_MID[ok].min() < 1.0:
        return None
    z = SL_MID[ok]; lnu = np.log(Nd[ok] / V[ok]); snu = 1 / np.sqrt(Nd[ok])
    lP = lnu + np.log(vz2[ok]); sP = np.sqrt(snu ** 2 + (evz2[ok] / vz2[ok]) ** 2)
    def fit(y, sy):
        best = None
        for h1, h2 in ((0.3, 0.9), (0.25, 1.2), (0.4, 1.5), (0.2, 0.7)):
            p0 = [y[0] + 0.3, h1, y[0] - 1.5, h2]
            try:
                p, _ = curve_fit(_dexp, z, y, p0=p0, sigma=sy, maxfev=20000, bounds=([-50, 0.05, -50, 0.05], [50, 20, 50, 20]))
            except Exception:
                continue
            r = float(np.sum(((y - _dexp(z, *p)) / sy) ** 2))
            if best is None or r < best[1]:
                best = (p, r)
        return best
    fn, fp = fit(lnu, snu), fit(lP, sP)
    if fn is None or fp is None:
        return None
    wt = 1 / evRvz[ok] ** 2
    k = float(np.sum(wt * z * vRvz[ok]) / np.sum(wt * z ** 2))
    return dict(pn=fn[0], pP=fp[0], k=k, zmin=float(z.min()), zmax=float(z.max()), nsl=int(ok.sum()))


def measure(S, cfg, w=None):
    """Returns {cells: {(Rcell, z): Kz/2piG}, info} for every grid cell + R0 cells (model-frame keys)."""
    sc = cfg["R0"] / R0_MODEL
    cells = [(R, z) for R in P1_R for z in P1_Z] + [(R0_MODEL, z) for z in R0_Z]
    Rgrid = sorted(set([c[0] for c in cells]))
    annuli = [R * sc for R in Rgrid]
    V = eff_volume(cfg, annuli)
    mom = {R: slice_moments(S, R * sc, cfg, w) for R in Rgrid}
    fits = {}
    glob_fit = {R: annulus_fit_global(mom[R], V[Rgrid.index(R)], cfg) for R in Rgrid} if cfg["estimator"] == "global" else {}
    for (R, z) in cells:
        f = cell_fit(mom[R], V[Rgrid.index(R)], z, cfg)          # its slice rule decides MEASURED (criteria section 2)
        if f is not None and cfg["estimator"] == "global":
            g = glob_fit[R]
            if g is None or not (g["zmin"] <= z <= g["zmax"]):
                f = None
            else:
                e = 1e-4
                lnu = float(_dexp(z, *g["pn"])); dlnu = float((_dexp(z + e, *g["pn"]) - _dexp(z - e, *g["pn"])) / (2 * e))
                lP = float(_dexp(z, *g["pP"])); dlP = float((_dexp(z + e, *g["pP"]) - _dexp(z - e, *g["pP"])) / (2 * e))
                vz2 = math.exp(lP - lnu)
                f = dict(lnu=lnu, dlnu=dlnu, vz2=vz2, dvz2=vz2 * (dlP - dlnu), vRvz=g["k"] * z, nsl=g["nsl"])
        fits[(R, z)] = f
    out = {}
    for (R, z) in cells:
        f = fits[(R, z)]
        if f is None:
            out[(R, z)] = None; continue
        nb = [(R2 * sc, fits[(R2, z)]["lnu"]) for R2 in Rgrid if abs(R2 - R) <= cfg["dlnR_span"] + 1e-9 and fits.get((R2, z)) and (R2, z) in fits]
        if len(nb) >= 3:
            a = np.array(nb); dlnR = np.polyfit(a[:, 0], a[:, 1], 1)[0]; flag = False
        else:
            dlnR = -1.0 / cfg["hR_default"]; flag = True
        T = f["vRvz"] * (dlnR - 1.0 / cfg["h_sigma"]) if cfg["tilt"] else 0.0
        dv = 0.0 if MUTATE else f["dvz2"]
        Kz = -f["vz2"] * f["dlnu"] - dv - T
        out[(R, z)] = dict(Kz=Kz / TWO_PI_G, T=T / TWO_PI_G, vz2=f["vz2"], dlnu=f["dlnu"], dvz2=f["dvz2"], vRvz=f["vRvz"],
                           dlnR=dlnR, dlnR_default=flag, nsl=f["nsl"])
    return out


def r0_quantities(cells, beta, Vc, Rm, sb11, sb20):
    """MW13 quantities from K_z(R0, 1.1), K_z(R0, 2.0). sb11, sb20: baryon columns (Msun/pc^2) of the model census."""
    k11, k20 = cells.get((R0_MODEL, 1.1)), cells.get((R0_MODEL, 2.0))
    if k11 is None:
        return None
    corr = lambda z: z * 2 * beta * Vc ** 2 / Rm ** 2 / TWO_PI_G
    o = dict(Kz11_R0=k11["Kz"], Sigma11_true=k11["Kz"] + corr(1.1))
    o["Sigma11_dark"] = o["Sigma11_true"] - sb11
    if k20 is not None:
        o["Kz20_R0"] = k20["Kz"]; o["Sigma20_true"] = k20["Kz"] + corr(2.0)
        o["rho_dark_slab_Msun_pc3"] = (o["Sigma20_true"] - o["Sigma11_true"] - (sb20 - sb11)) / 1800.0
    return o
