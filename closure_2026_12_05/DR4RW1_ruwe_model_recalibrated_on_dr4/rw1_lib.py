#!/usr/bin/env python3
"""DR4RW1 shared estimators (FROZEN_CRITERIA.md sections 2 and 3).

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402
import rw1_model as RM  # noqa: E402

NMIN_CORE, NMIN_BLEND, NBOOT, BOOT_CAP = 300, 40, 30, 100_000
STAR_KEYS = ("phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "parallax", "parallax_error", "absb", "beta", "half",
             "d1", "d2", "nbr_G", "nbr_plx", "nbr_plxe", "in_candD", "in_UV", "sid")


def load_samples(keys=STAR_KEYS, extra=()):
    z = np.load(os.path.join(IO.WORK, "samples.npz"))
    return {k: z[k] for k in tuple(keys) + tuple(extra)}


def base_mask(Z):
    return (Z["absb"] > 15) & (Z["phot_g_mean_mag"] < 17) & (Z["parallax"] / Z["parallax_error"] >= 40) & (Z["parallax"] > 2.0)


def chance_mask(Z):
    p, e = Z["parallax"], Z["parallax_error"]
    pn, en = Z["nbr_plx"].astype(float), Z["nbr_plxe"].astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        inc = (np.abs(p - pn) > 5 * np.hypot(e, en)) & (np.abs(1 / p - 1 / pn) > 0.25 / p)
    return np.isfinite(Z["d1"]) & ~np.isfinite(Z["d2"]) & inc


def field_iso_mask(Z):
    return base_mask(Z) & ~np.isfinite(Z["d1"]) & ~Z["in_candD"] & ~Z["in_UV"]


def chance_set_mask(Z):
    return base_mask(Z) & chance_mask(Z) & ~Z["in_candD"] & ~Z["in_UV"]


# ------------------------------------------------------------------ core estimator
def hsm(x):
    """half-sample mode (Bickel): x sorted ascending."""
    while len(x) > 3:
        h = (len(x) + 1) // 2
        wid = x[h - 1:] - x[:len(x) - h + 1]
        i = int(np.argmin(wid))
        x = x[i:i + h]
    return float(np.mean(x))


def core_stats(x, upper=False):
    """(c, w, f_core) of finite values x (any order). upper=True: the TW1 twin (width from the upper half)."""
    x = np.sort(np.asarray(x, float))
    n = len(x)
    if n < 5:
        return np.nan, np.nan, np.nan
    c = hsm(x)
    lo = x[x < c]; hi = x[x > c]
    if not upper:
        w = (c - np.median(lo)) / 0.6745 if len(lo) else np.nan
        f = min(1.0, 2.0 * len(lo) / n)
    else:
        w = (np.median(hi) - c) / 0.6745 if len(hi) else np.nan
        f = min(1.0, 2.0 * len(hi) / n)
    return c, w, f


def core_boot(x, rng, nboot=NBOOT):
    out = []
    for _ in range(nboot):
        xx = x[rng.integers(0, len(x), min(len(x), BOOT_CAP))]
        out.append(core_stats(xx)[:2])
    out = np.array(out)
    return np.nanstd(out[:, 0]), np.nanstd(out[:, 1])


def phi(x):
    from math import erf, sqrt
    return 0.5 * (1 + np.vectorize(lambda v: erf(v / sqrt(2)))(np.asarray(x, float)))


def fit_core(G, col, beta, ruwe, ipd, rng, upper=False, boot=True):
    """tables at three levels (L3 G x colour x |beta|, L2 G x colour, L1 G) with the fallback of section 2."""
    g, c, b = RM.gbin(G), RM.cbin(col), RM.bbin(beta)
    fin = np.isfinite(ruwe)
    nt = len(RM.TGRID)
    shapes = {"L3": (RM.NG, RM.NC, RM.NB), "L2": (RM.NG, RM.NC), "L1": (RM.NG,)}
    T = {}
    for lev, sh in shapes.items():
        for k in ("c", "w", "fcore", "c_err", "w_err", "miss", "i0", "i2", "n", "nfin"):
            T[f"{lev}_{k}"] = np.full(sh, np.nan)
        T[f"{lev}_P"] = np.full(sh + (nt,), np.nan)
        T[f"{lev}_q"] = np.full(sh + (len(RM.QLEV),), np.nan)
        for t in ("T115", "T125", "T140", "T115_err", "T125_err", "T140_err"):
            T[f"{lev}_{t}"] = np.full(sh, np.nan)
    keyv = {"L3": g * RM.NC * RM.NB + c * RM.NB + b, "L2": g * RM.NC + c, "L1": g}
    for lev, sh in shapes.items():
        key = keyv[lev]
        o = np.argsort(key, kind="stable")
        ks = key[o]
        uk, st = np.unique(ks, return_index=True)
        en = np.append(st[1:], len(ks))
        for kk, a, e in zip(uk, st, en):
            ii = o[a:e]
            idx = np.unravel_index(int(kk), sh)
            x = ruwe[ii][fin[ii]]
            T[f"{lev}_n"][idx] = len(ii); T[f"{lev}_nfin"][idx] = len(x)
            T[f"{lev}_miss"][idx] = 1 - len(x) / len(ii)
            if len(x) < 5:
                continue
            ci, wi, fi = core_stats(x, upper=upper)
            T[f"{lev}_c"][idx], T[f"{lev}_w"][idx], T[f"{lev}_fcore"][idx] = ci, wi, fi
            if boot and len(x) >= NMIN_CORE:
                T[f"{lev}_c_err"][idx], T[f"{lev}_w_err"][idx] = core_boot(x, rng)
            T[f"{lev}_P"][idx] = [(x >= t).mean() for t in RM.TGRID]
            T[f"{lev}_q"][idx] = np.quantile(x, RM.QLEV)
            ip = ipd[ii][fin[ii]]
            T[f"{lev}_i0"][idx] = (ip > 0).mean(); T[f"{lev}_i2"][idx] = (ip > 2).mean()
            for t, nm in ((1.15, "T115"), (1.25, "T125"), (1.4, "T140")):
                S = (x >= t).mean()
                T[f"{lev}_{nm}"][idx] = S - fi * (1 - float(phi((t - ci) / wi)))
                T[f"{lev}_{nm}_err"][idx] = np.sqrt((S * (1 - S) + 1 / len(x)) / len(x))
    # fallback: L3 -> L2 -> L1 where nfin < NMIN_CORE; L1 bins below NMIN_CORE take the nearest adequate G bin
    fields = [k[3:] for k in T if k.startswith("L1_")]
    for gi in range(RM.NG):
        if not (T["L1_nfin"][gi] >= NMIN_CORE):
            good = np.flatnonzero(T["L1_nfin"] >= NMIN_CORE)
            src = good[np.argmin(np.abs(good - gi))]
            for f in fields:
                if f not in ("n", "nfin"):
                    T["L1_" + f][gi] = T["L1_" + f][src]
    for gi in range(RM.NG):
        for ci in range(RM.NC):
            if not (T["L2_nfin"][gi, ci] >= NMIN_CORE):
                for f in fields:
                    if f not in ("n", "nfin"):
                        T["L2_" + f][gi, ci] = T["L1_" + f][gi]
            for bi in range(RM.NB):
                if not (T["L3_nfin"][gi, ci, bi] >= NMIN_CORE):
                    for f in fields:
                        if f not in ("n", "nfin"):
                            T["L3_" + f][gi, ci, bi] = T["L2_" + f][gi, ci]
    return T


# ------------------------------------------------------------------ blend estimator
def blend_cells(theta, dG, G):
    t, d, g, far = RM._bcells(theta, dG, G)
    return t, d, g


def fit_blend(theta, dG, G, col, beta, ruwe, ipd):
    """raw excess tables (section 3) with errors and counts; and the model tables (fallback, clip, running minimum).
    Needs the core tables loaded in rw1_model (the isolated probabilities of each star's own cell)."""
    t, d, g = blend_cells(theta, dG, G)
    ps = RM.p_single(G, col, beta)
    Piso, miso, i0iso, i2iso = ps["P"], ps["miss"], ps["i0"], ps["i2"]
    fin = np.isfinite(ruwe)
    nt = len(RM.TGRID)
    sh = (RM.NTH, RM.NDG, RM.NGC)
    out = {}
    levels = {"cell": (t, d, g), "pool_dG": (t, None, g), "pool_dG_G": (t, None, None)}
    for lev, (tt, dd, gg) in levels.items():
        E = np.full(sh + (nt,), np.nan); Ee = np.full(sh + (nt,), np.nan)
        M = np.full(sh, np.nan); Me = np.full(sh, np.nan); n = np.zeros(sh); nf = np.zeros(sh)
        I0 = np.full(sh, np.nan); I0e = np.full(sh, np.nan); I2 = np.full(sh, np.nan); I2e = np.full(sh, np.nan)
        for a in range(RM.NTH):
            for b_ in range(RM.NDG):
                for c_ in range(RM.NGC):
                    m = tt == a
                    if dd is not None:
                        m = m & (dd == b_)
                    if gg is not None:
                        m = m & (gg == c_)
                    nn = int(m.sum())
                    n[a, b_, c_] = nn
                    if nn == 0:
                        continue
                    S = np.isnan(ruwe[m]).mean(); Pb = miso[m].mean()
                    M[a, b_, c_] = (S - Pb) / (1 - Pb); Me[a, b_, c_] = np.sqrt((S * (1 - S) + 1 / nn) / nn) / (1 - Pb)
                    mf = m & fin
                    k = int(mf.sum()); nf[a, b_, c_] = k
                    if k == 0:
                        continue
                    for j, th in enumerate(RM.TGRID):
                        S = (ruwe[mf] >= th).mean(); Pb = Piso[mf, j].mean()
                        E[a, b_, c_, j] = (S - Pb) / (1 - Pb) if Pb < 1 else np.nan
                        Ee[a, b_, c_, j] = np.sqrt((S * (1 - S) + 1 / k) / k) / max(1 - Pb, 1e-6)
                    for arr, arre, thr, iso in ((I0, I0e, 0, i0iso), (I2, I2e, 2, i2iso)):
                        S = (ipd[mf] > thr).mean(); Pb = iso[mf].mean()
                        arr[a, b_, c_] = (S - Pb) / (1 - Pb); arre[a, b_, c_] = np.sqrt((S * (1 - S) + 1 / k) / k) / (1 - Pb)
        for nm, v in (("E", E), ("E_err", Ee), ("M", M), ("M_err", Me), ("I0", I0), ("I0_err", I0e), ("I2", I2),
                      ("I2_err", I2e), ("n", n), ("nfin", nf)):
            out[f"{lev}_{nm}"] = v
    # model tables: cell -> pool_dG -> pool_dG_G by n < NMIN_BLEND; clip to [0, 1]; E non-increasing in t
    model = {}
    for nm in ("E", "M", "I0", "I2"):
        v = out["cell_" + nm].copy()
        n0, n1 = out["cell_n"], out["pool_dG_n"]
        for a in range(RM.NTH):
            for b_ in range(RM.NDG):
                for c_ in range(RM.NGC):
                    if n0[a, b_, c_] < NMIN_BLEND:
                        v[a, b_, c_] = out["pool_dG_" + nm][a, b_, c_] if n1[a, b_, c_] >= NMIN_BLEND else out["pool_dG_G_" + nm][a, b_, c_]
        v = np.clip(np.nan_to_num(v, nan=0.0), 0.0, 1.0)
        if nm == "E":
            v = np.minimum.accumulate(v, axis=-1)
        model["B_" + nm + "_model"] = v
    return out, model
