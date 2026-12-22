"""RBS1 library (FROZEN_CRITERIA.md, 922493e47f): catalogue, hosts, pairs, the fit, the law's speeds. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); W_ = os.path.join(REPO, "_external_data", "rbs1")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, MS, KPC, C = 6.6743e-11, 1.98841e30, 3.0857e19, 299792.458; RG = np.array([30., 75., 130., 200., 300.])
def catalogue():
    from astropy.io import fits
    D = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de, z, lm, q, fl, M, ap, gr = (np.array(D[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "ABS_MAG_R", "APP_MAG_R", "G_R"))
    zz = np.linspace(0, 1.2, 6001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); DA = np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * C / 70 / (1 + z); u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
    return dict(z=z, lm=lm, q=q, meas=(fl == 0) | (fl == -1), M=M, ap=ap, gr=gr, DA=DA, u=u)
def pairs(c, shift=0., lo=10.6, hi=11.3):
    """all measured galaxies within 1 Mpc and 3000 km/s of every candidate host; shift (km/s) moves the hosts in redshift (KA3)"""
    h = np.flatnonzero(c["meas"] & (c["z"] > .02) & (c["z"] < .16) & (c["lm"] >= lo) & (c["lm"] < hi)); sp = np.flatnonzero(c["meas"] & (c["z"] > .005) & (c["z"] < .25)); T = cKDTree(c["u"][sp]); un = np.flatnonzero(~c["meas"]); TU = cKDTree(c["u"][un]); zh = c["z"] + shift / C * (1 + c["z"]); I, J = [], []; miss = np.full(len(h), 99.)
    for a in range(0, len(h), 5000):
        s = h[a:a + 5000]; nb = T.query_ball_point(c["u"][s], 1. / c["DA"][s], workers=4); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(a, a + len(s)), n); j = sp[np.concatenate([np.array(x, int) for x in nb])]; k = (j != h[i]) & (np.abs(C * (c["z"][j] - zh[h[i]]) / (1 + zh[h[i]])) < 3000); I.append(i[k]); J.append(j[k])
        for t, x in enumerate(TU.query_ball_point(c["u"][s], .3 / c["DA"][s], workers=4)): miss[a + t] = np.min(c["ap"][un[x]]) - c["ap"][s[t]] if len(x) else 99.
    I, J = np.concatenate(I), np.concatenate(J); H = h[I]
    return dict(h=h, i=I, j=J, R=np.sqrt(((c["u"][J] - c["u"][H]) ** 2).sum(1)) * c["DA"][H] * 1e3, dv=C * (c["z"][J] - zh[H]) / (1 + zh[H]), dm=c["M"][J] - c["M"][H], dl=c["lm"][J] - c["lm"][H], miss=miss)
def sample(c, p, iso=1., by="mag", lone=True, R=(30., 300.), mass=(10.9, 11.3), zr=(.02, .16), W=2000., col="q", keep=None, pb=None):
    """host and pair lists. pb = isolation taken from another pair table (KA3)"""
    b = p if pb is None else pb; d, lim = (b["dm"], iso) if by == "mag" else (-b["dl"], .5); h = p["h"]; near = np.zeros(len(h), bool); near[b["i"][(np.abs(b["dv"]) < 1500) & (d < (lim if lone else 0.))]] = True
    ok = ~near & (p["miss"] > (iso if lone else 0.)) & (c["lm"][h] >= mass[0]) & (c["lm"][h] < mass[1]) & (c["z"][h] > zr[0]) & (c["z"][h] < zr[1]); ok = ok if keep is None else ok & keep
    dd = p["dm"] if by == "mag" else -p["dl"]; k = np.flatnonzero(ok[p["i"]] & (dd >= lim) & (np.abs(p["dv"]) < W) & (p["R"] < R[1])); o = k[np.argsort(p["R"][k], kind="stable")]; _, f = np.unique(p["j"][o], return_index=True); k = o[np.sort(f)]; k = k[p["R"][k] >= R[0]]
    red = (c["q"][h] == 1) if col == "q" else (c["gr"][h] > .85)
    return dict(ok=ok, red=red, i=p["i"][k], j=p["j"][k], R=p["R"][k], dv=p["dv"][k], lm=c["lm"][h], z=c["z"][h], W=W, dl=p["dl"][k], rg=np.unique(np.r_[R[0], RG[(RG > R[0]) & (RG < R[1])], R[1]]))
def cellw(S, hosts_mult=None):
    """red hosts weighted to the blue hosts' mass (0.1 dex) and redshift (0.02) cells, counted on hosts that have pairs"""
    n = len(S["ok"]); has = np.zeros(n, bool); has[S["i"]] = True; m = has.astype(float) if hosts_mult is None else has * hosts_mult; ce = np.clip(((S["lm"] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + np.clip((S["z"] / .02).astype(int), 0, 19); nb = np.bincount(ce, m * ~S["red"], 200); nr = np.bincount(ce, m * S["red"], 200)
    return np.where(S["red"], np.divide(nb, nr, out=np.zeros(200), where=nr > 0)[ce], 1.) * m
GRID = np.exp(np.linspace(np.log(.25), np.log(2.6), 60))
def ratios(x, Vh, W, s, floor=None):
    """Gaussian over floor, both normalised in the window, at widths s (n x m); x = dv / Vh"""
    e = np.exp(-.5 * (x[:, None] / s) ** 2) / (np.sqrt(2 * np.pi) * s) / erf(W / (Vh[:, None] * s * np.sqrt(2))); return e / ((Vh / (2 * W)) if floor is None else floor * Vh)[:, None]
def profile(A, w, rk, nk):
    """for weights w (b x n) and ratio table A (n x m): best floor shares and log-likelihood. Returns L (b x m), f (b x m x nk)"""
    b, m = len(w), A.shape[1]; L = np.zeros((b, m)); F = np.zeros((b, m, nk))
    for k in range(nk):
        q = rk == k; a = A[q].T[None]; ww = w[:, None, q]; lo = np.full((b, m), 1e-6); hi = np.full((b, m), 1 - 1e-6); f = np.full((b, m), .4)
        for _ in range(14):
            r = (1 - a) / (a + f[..., None] * (1 - a)); g = (ww * r).sum(-1); g2 = -(ww * r * r).sum(-1); lo = np.where(g > 0, f, lo); hi = np.where(g > 0, hi, f); t = f - g / np.where(g2 < 0, g2, -1); f = np.where((t > lo) & (t < hi), t, .5 * (lo + hi))
        L += (ww * np.log(a + f[..., None] * (1 - a))).sum(-1); F[..., k] = f
    return L, F
def fit(x, Vh, W, w, rk, nk, floor=None, one_s_per_ring=False):
    """w: b x n. Returns s (b), f (b x nk)"""
    i0 = profile(ratios(x, Vh, W, GRID, floor), w[:1], rk, nk)[0][0].argmax(); s = GRID[max(i0, 1)] * np.exp(np.linspace(-.36, .36, 19)); sb, fb = [], []
    for a in range(0, len(w), 100):
        L, F = profile(ratios(x, Vh, W, s, floor), w[a:a + 100], rk, nk); j = np.clip(L.argmax(1), 1, len(s) - 2); r = np.arange(len(L)); y0, y1, y2 = L[r, j - 1], L[r, j], L[r, j + 1]; d = np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1); sb.append(np.exp(np.log(s[j]) + d * np.log(s[1] / s[0]))); fb.append(F[r, j])
    return np.concatenate(sb), np.concatenate(fb)
GG = np.linspace(1.3, 3.6, 47)
def gamma(n, rg):
    """number slope from ring counts n (b x k): n_k ~ int R^(2 - g) dR"""
    e = 3 - GG; e = np.where(np.abs(e) < 1e-9, 1e-9, e); p = (rg[1:, None] ** e - rg[:-1, None] ** e) / (rg[-1] ** e - rg[0] ** e); L = n @ np.log(p); j = np.clip(L.argmax(1), 1, len(GG) - 2); r = np.arange(len(n)); y0, y1, y2 = L[r, j - 1], L[r, j], L[r, j + 1]; return GG[j] + np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1) * (GG[1] - GG[0])
# ---- the law's speeds. F(R / r0, g, beta) = sigma_los^2 / V^2, V^4 = G M a0, r0 = sqrt(G M / a0)
XR = np.exp(np.linspace(np.log(.3), np.log(400), 40))
def Ftab(g, beta=0., flat=False):
    lr = np.linspace(np.log(.25), np.log(4e6), 3000); r = np.exp(lr); d = lr[1] - lr[0]; b = 1 / r ** 2; acc = 1 / r if flat else b / 2 + np.sqrt(b * b / 4 + b); y = r ** (2 * beta - g) * acc * r; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * d)[::-1])[::-1], 0]; sr = I * r ** (g - 2 * beta); out = []
    for R in XR:
        t = np.linspace(0, 9, 1200); rr = R * np.cosh(t); rr = rr[rr < 1e6]; n = rr ** (1 - g); s = np.interp(np.log(rr), lr, sr); out.append((n * s * (1 - beta * (R / rr) ** 2)).sum() / n.sum())          # dR-substitution r = R cosh t: r dr / sqrt(r^2 - R^2) = r dt
    return np.array(out)
NG = np.exp(np.linspace(np.log(.1), np.log(40), 60)); GT = np.linspace(1.4, 3.4, 11); _C = {}
def slaw_table(R, lm, w, foot, beta=0.):
    """mean law speed over the pairs' own R and star mass: s(N, g) in units of (G M* a0)^(1/4)"""
    out = np.zeros((len(NG), len(GT))); r0 = np.sqrt(G * MS * 10 ** lm / A0[foot]) / KPC
    for j, g in enumerate(GT):
        F = _C.setdefault((round(g, 3), beta), Ftab(g, beta))
        for i, N in enumerate(NG): out[i, j] = np.sqrt(np.sqrt(N) * np.average(np.interp(np.log(R / (r0 * np.sqrt(N))), np.log(XR), F), weights=w))
    return out
def N_of(s, g, tab):
    j = np.clip(((g - GT[0]) / (GT[1] - GT[0])).astype(int), 0, len(GT) - 2); t = (g - GT[j]) / (GT[1] - GT[0]); T = tab[:, j] * (1 - t) + tab[:, j + 1] * t; return np.array([np.exp(np.interp(np.log(a), np.log(T[:, k]), np.log(NG))) for k, a in enumerate(s)])
def Vh(lm, foot): return (G * MS * 10 ** lm * A0[foot]) ** .25 / 1e3
def twobody(q): return 2 / 3 * (1 + q) / q * ((1 + q) ** 1.5 - 1 - q ** 1.5)
