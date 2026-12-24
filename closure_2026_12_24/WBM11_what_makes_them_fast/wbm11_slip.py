"""WBM11: hidden stars as Gaia would let them through. Population and Gaia's response are the record's (DR4RW1 rw1_comp.py: DR4TR1's central population, 70 visits in 5.5 years, RUWE^2 = core^2 + (left-over wobble / the magnitude's own error)^2);
nothing in them was fitted to a speed of a pair. New here: the false motion the wobble leaves in the fitted motion, the mass of the unseen star, its light in brightness and colour.
A hidden star changes a pair in three ways: false motion (km/s), more mass than its light tells (faster orbit), a redder colour. It is caught if RUWE > 1.4, if its image is seen double, or if it is seen as a star of its own."""
import os, sys
import numpy as np
from wbm11_lib import *
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4"))
import rw1_comp as RC1
SC = RC1.Scale(); QG = np.linspace(.1, 1, 46); MGG = np.linspace(.5, 14, 541); lnM = np.log(np.concatenate([np.exp(np.interp(MGG[MGG <= 11.1], RC1._MGs, RC1._xs)), np.exp(np.interp(11.1, RC1._MGs, RC1._xs)) * np.exp(-(MGG[MGG > 11.1] - 11.1) / RC1.MLR_SLOPE)])); mass = lambda MG: np.exp(np.interp(MG, MGG, lnM))
# true brightness of the visible star when it and a companion of mass ratio q together shine as MG
COMB = np.array([[-2.5 * np.log10(10 ** (-.4 * m) + 10 ** (-.4 * RC1.mg_of_mass_ext(q * mass(m)))) for m in MGG] for q in QG]).astype(float); INV = np.array([np.interp(MGG, c, MGG) for c in COMB])


def primary(MG, q):
    i = np.clip((q - .1) / .02, 0, 44.999); a = i.astype(int); j = np.clip((MG - .5) / .025, 0, 539.999); b = j.astype(int); u, v = i - a, j - b; return (1 - u) * ((1 - v) * INV[a, b] + v * INV[a, b + 1]) + u * ((1 - v) * INV[a + 1, b] + v * INV[a + 1, b + 1])


def wobble(C, g):
    """left-over variance per visit and the false motion (per year) of the best straight path, both for an orbit of size 1; separation on the sky at mid time"""
    n = len(C["e"]); e, ci, Om, om, M0, P = (C[k] for k in ("e", "ci", "Om", "om", "M0", "Pyr")); A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci; B = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci; F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci; G = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci

    def pos(t):
        m = np.mod(M0[:, None] + 2 * np.pi * t / P[:, None], 2 * np.pi); E = m + .85 * e[:, None] * np.sign(np.sin(m))
        for _ in range(9): E = E - (E - e[:, None] * np.sin(E) - m) / (1 - e[:, None] * np.cos(E))
        x, y = np.cos(E) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(E); return B[:, None] * x + G[:, None] * y, A[:, None] * x + F[:, None] * y
    t, psi = g.uniform(0, 5.5, (n, 70)), g.uniform(0, np.pi, (n, 70)); x, y = pos(t); s, c = np.sin(psi), np.cos(psi); w = x * s + y * c; X = np.stack([s, c, (t - 2.75) * s, (t - 2.75) * c], -1); q = np.linalg.solve(np.einsum("nki,nkj->nij", X, X) + 1e-12 * np.eye(4), np.einsum("nki,nk->ni", X, w)[..., None])[..., 0]; r = w - np.einsum("nki,ni->nk", X, q); a, b = pos(np.full((n, 1), 2.75)); return (r ** 2).sum(1) / 66, q[:, 2:], np.hypot(a[:, 0], b[:, 0])


def star(MG, G, d, sep_au, core, g, pop, slope):
    """one hidden-star draw per star: false motion (mas/yr, two parts), mass, RUWE, caught or not, colour excess. MG, G: as seen (the light of both)"""
    n = len(MG); out = dict(k=np.zeros((n, 2)), m=mass(MG), ruwe=core.copy(), caught=np.zeros(n, bool), red=np.zeros(n), has=np.zeros(n, bool)); C = RC1.draw_companions(mass(MG), sep_au, g, pop); i = np.flatnonzero(C["has"])
    if not len(i): return out
    C = {a: b[i] for a, b in C.items()}; m1g = primary(MG[i], C["q"]); m1 = mass(m1g); m2 = C["q"] * m1; mg2 = RC1.mg_of_mass_ext(m2); var, mu, rho = wobble(C, g); am = C["a"] * 1e3 / d[i]; rho = rho * am / 1e3; res = rho >= RC1.RHO_RES; G2 = mg2 + 5 * np.log10(d[i] / 10)
    m1g = np.where(res, MG[i], m1g); m1 = mass(m1g); m2 = np.where(res, C["q"] * m1, m2); l = np.where(res, 0, 10 ** (-.4 * np.where(np.isfinite(mg2), mg2 - m1g, 99))); f = l / (1 + l) - C["q"] / (1 + C["q"]); out["k"][i] = mu * (am * f)[:, None]; out["m"][i] = m1 + m2; out["has"][i] = True
    out["ruwe"][i] = np.sqrt(core[i] ** 2 + var * (am * f) ** 2 / SC.sig_eff(G[i]) ** 2); ipd = (rho >= RC1.RHO_IPD) & ~res & (G2 - G[i] < RC1.DG_IPD); out["caught"][i] = (out["ruwe"][i] > 1.4) | ipd | (res & (G2 < 20.7))
    c1, c2 = slope(m1g), slope(np.where(np.isfinite(mg2), mg2, 16)); r = l * 10 ** (.4 * .55 * (c2 - c1)); b = r * 10 ** (-.4 * (c2 - c1)); out["red"][i] = c1 - 2.5 * np.log10((1 + b) / (1 + r)) - slope(MG[i]); return out


def make_slip(p, k, pool, g, pop, slope, cores, hidden=True, fixed=False):
    """a made-up version of every pair: Newton's scaled speed from pool (no hidden stars), errors times k, hidden stars as let through; drawn again until it passes. Speeds are read with the mass the light tells, as for real pairs"""
    n = len(p["M"]); o = dict(s=np.full(n, np.nan), f=np.zeros(n), ruwe=np.zeros(n), red=np.zeros(n), has=np.zeros(n, int)); todo = np.arange(n); dm = 5 * np.log10(p["d"] / 10)
    for _ in range(40):
        m = len(todo); v = pool[todo] if fixed else g.choice(pool, m); t = g.random(m) * 2 * np.pi; X = [star(p["st"]["phot_g_mean_mag" + a][todo] - dm[todo], p["st"]["phot_g_mean_mag" + a][todo], p["d"][todo], p["sep"][todo] * 1e3, g.choice(cores, m), g, pop, slope) for a in "12"]
        if not hidden: [x.update(k=0 * x["k"], m=mass(p["st"]["phot_g_mean_mag" + a][todo] - dm[todo]), caught=x["caught"] & False, red=0 * x["red"], ruwe=np.ones(m), has=x["has"] & False) for x, a in zip(X, "12")]
        up = np.sqrt((X[0]["m"] + X[1]["m"]) / p["M"][todo]); ax = p["axis"][todo]; ex, ey = g.normal(size=m) * k * p["long"][todo], g.normal(size=m) * k * p["short"][todo]; q = (X[1]["k"] - X[0]["k"]) * p["u"][todo][:, None]
        x = v * up * np.cos(t) + ex + q[:, 0] * np.cos(ax) + q[:, 1] * np.sin(ax); y = v * up * np.sin(t) + ey - q[:, 0] * np.sin(ax) + q[:, 1] * np.cos(ax); r = np.hypot(x, y); al = np.sqrt((x * p["long"][todo]) ** 2 + (y * p["short"][todo]) ** 2) / np.maximum(r, 1e-9)
        ok = (r < p["lim"][todo] + 2 * al) & ~X[0]["caught"] & ~X[1]["caught"]; i = todo[ok]; o["s"][i] = r[ok]; o["f"][i] = np.arctan2(y, x)[ok]; o["ruwe"][i] = np.maximum(X[0]["ruwe"], X[1]["ruwe"])[ok]; o["red"][i] = np.maximum(X[0]["red"], X[1]["red"])[ok]; o["has"][i] = (X[0]["has"].astype(int) + X[1]["has"])[ok]; todo = todo[~ok]
        if not len(todo): break
    return o


def track():
    """middle colour at each brightness from the stars of all lists"""
    S = np.load(os.path.join(OUT, "stars.npz")); a, b = [], []
    for l in LISTS:
        p = load(l, S)
        for n in "12": a.append(p["st"]["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10)); b.append(p["st"]["bp_rp" + n])
    a, b = np.concatenate(a), np.concatenate(b); k = np.isfinite(b); e = np.arange(1, 11.2, .2); x = (e[1:] + e[:-1]) / 2; y = np.array([np.median(b[k & (a >= u) & (a < w)]) for u, w in zip(e, e[1:])]); z = np.polyfit(x[-8:], y[-8:], 1)[0]; x = np.r_[x, 16.]; y = np.r_[y, y[-1] + z * (16 - x[-2])]; return lambda q: np.interp(q, x, y)


def clean_pool():
    S = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); q = load("cU")["ratio"] < .01; return S["cU|N"].astype(float)[:, q].ravel()


STEP = np.array([.005, .01, .02, .03, .045, .07, .12, .20])
