"""GOC1 (FROZEN_CRITERIA.md 1b57d9dba0): reading the ACT pressure map around clusters, and the gas shells whose weight makes the pressure. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; no a0 anywhere."""
import math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from colossus.cosmology import cosmology
from colossus.halo import concentration
from scipy.ndimage import uniform_filter
from scipy.special import i0e
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); ACT = os.path.join(os.path.dirname(REPO), "_external_data", "act_dr6_nilc"); COS = cosmology.setCosmology("planck18")
NX, PIX, CB, FB = 43200, 0.5, 0.156, 0.175; XE = np.array([0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8.]); NB = len(XE) - 1
KY = 6.6524587e-25 * 3.0856776e24 / 510.99895                                      # y = KY * P[keV cm^-3] * L[Mpc]
P500 = lambda M5, E: 1.65e-3 * E ** (8 / 3) * (M5 / 3e14) ** (2 / 3)
BINS = {"light": (.5e14, 1.5e14), "middle": (1.5e14, 2.5e14), "heavy": (2.5e14, 1e17)}; FSTAR = {"light": .57, "middle": .32, "heavy": .22}
# ---------------------------------------------------------------- the map
class YMap:
    def __init__(s, m="ComptonY"): s.a = np.memmap(os.path.join(ACT, f"south_{m}.f32be"), ">f4", "r", shape=(3239, NX)); s.b = np.memmap(os.path.join(ACT, f"strip_{m}.f32be"), ">f4", "r", shape=(4802, NX)); s.NR = 8041
    def cut(s, i0, i1, c0, c1):
        def part(j0, j1): return np.concatenate(([np.asarray(s.a[i0:min(i1, 3239), j0:j1], "f4")] if i0 < 3239 else []) + ([np.asarray(s.b[max(i0 - 3239, 0):i1 - 3239, j0:j1], "f4")] if i1 > 3239 else []))
        c0, c1 = c0 % NX, c0 % NX + (c1 - c0); return part(c0, c1) if c1 <= NX else np.concatenate([part(c0, NX), part(0, c1 - NX)], axis=1)
BLANK = 1.5e-6                                                                       # the map's blank areas are not zero but smooth at 1e-8; real pixels scatter by 5e-6 (9 x 9 pixel window)
col = lambda ra: 21600.0 - 120.0 * (ra - 360 if ra >= 180 else ra); row = lambda de: 7559.5 + 120.0 * de
def annuli(M, ra, de, th, others=None):
    """mean y, good fraction per annulus, and pixel scatter in x 5-8; others = (ra, de, radius in arcmin) of clusters to cut out"""
    cd = math.cos(math.radians(de)); X = XE[-1] * 1.01; hw = int(math.ceil(X * th / PIX / cd)) + 2; hh = int(math.ceil(X * th / PIX)) + 2; cx, cy = col(ra), row(de); ic, iy = int(round(cx)), int(round(cy))
    if iy - hh < 0 or iy + hh + 1 > M.NR or 2 * hw + 1 >= NX: return None
    dy = (np.arange(-hh, hh + 1) - (cy - iy)) * PIX; dx = (np.arange(-hw, hw + 1) - (cx - ic)) * PIX; f = np.sqrt(np.cos(np.radians(de + dy / 60)) * cd)[:, None]; xx = dx[None, :] * f; rr = np.hypot(xx, dy[:, None]) / th
    k = np.searchsorted(XE, rr, side="right") - 1; inb = k < NB; img = np.nan_to_num(M.cut(iy - hh, iy + hh + 1, ic - hw, ic + hw + 1).astype(float)); val = (uniform_filter(img * img, 9) - uniform_filter(img, 9) ** 2 > BLANK ** 2) & inb; nt = np.bincount(k[inb], minlength=NB)[:NB]; nv = np.bincount(k[val], minlength=NB)[:NB]; good = nv / np.maximum(nt, 1)
    if others is not None:
        for a, b, r in zip(*others): da = ((ra - a + 180) % 360 - 180) * cd * 60; val &= np.hypot(xx - da, dy[:, None] - (b - de) * 60) > r             # map columns run against RA
        nv = np.bincount(k[val], minlength=NB)[:NB]
    s = np.bincount(k[val], img[val], NB)[:NB] / np.maximum(nv, 1); o = val & (k >= 11); return s, good, float(img[o].std()) if o.sum() > 50 else np.nan
def catalogue():
    d = fits.open(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"))[1].data; g = lambda c: np.asarray(d[c], float); C = FlatLambdaCDM(70, 0.3); z = g("BEST_Z")
    o = dict(name=np.array([str(x).strip().replace("1eRASS ", "") for x in d["NAME"]]), ra=g("RA"), de=g("DEC"), z=z, M5=g("M500") * 1e13, Mg=g("MGAS500") * 1e11, R5=g("R500") / 1e3, cts=g("CTS500"), pc=g("PCONT"))
    o["DA"] = C.angular_diameter_distance(np.clip(z, 1e-3, 5)).value; o["th"] = o["R5"] / o["DA"] * 180 / np.pi * 60; o["E"] = C.efunc(np.clip(z, 0, 5)); o["A"] = P500(np.clip(o["M5"], 0, None), o["E"]) * o["R5"] * KY; return o
def select(c, zlo=.04, zhi=.35, pc=.1): return np.where((c["Mg"] > 0) & (c["M5"] > 0) & (c["pc"] < pc) & (c["z"] > zlo) & (c["z"] < zhi) & (c["de"] > -61) & (c["de"] < 3) & (c["th"] > 2.5))[0]
# ---------------------------------------------------------------- shells of gas and the pressure under their weight
nfwm = lambda x, c5: (np.log1p(c5 * x) - c5 * x / (1 + c5 * x)) / (math.log1p(c5) - c5 / (1 + c5))              # M(<x) / M500
def weight(share, c5, xs=8.0):
    """P_e / P500 in balance under gas with share(x) of the cosmic baryon share: dp/dx = -2 CB share rho m / (FB x^2), rho = m'/(3 x^2)"""
    x = np.geomspace(0.02, xs, 900); e = 1e-4; rho = (nfwm(x * (1 + e), c5) - nfwm(x * (1 - e), c5)) / (2 * e * x) / (3 * x * x); d = 2 * CB * share(x) * rho * nfwm(x, c5) / (FB * x * x); I = np.r_[np.cumsum((.5 * (d[1:] + d[:-1]) * np.diff(x))[::-1])[::-1], 0]
    return lambda t: np.interp(np.log(np.clip(t, .02, xs)), np.log(x), I) * (t < xs)
def gas_from_pressure(p, a, b, c5): x = np.geomspace(a, b, 2000); q = x ** 4 / nfwm(x, c5); P = p(x); return 1.5 * FB * (-(q[-1] * P[-1] - q[0] * P[0]) + np.trapz(P * np.gradient(q, x), x))              # over M500
NELSON = lambda x: .452 * (1 + np.exp(-(np.maximum(x, 1e-3) * .41 / .841) ** 1.628))                           # thermal part of the support (Nelson et al. 2014), R500 = 0.41 R200m
XG = np.r_[0, np.geomspace(.01, 12, 260)]; LL = np.r_[0, np.geomspace(1e-3, 20, 500)]; _f = np.linspace(0, 8.2, 821); _wg = np.gradient(XG); SB = math.hypot(1.6 / 2.3548, PIX / math.sqrt(12))
def project(p): return 2 * np.trapz(p(np.sqrt(XG[:, None] ** 2 + LL[None, :] ** 2)), LL, axis=1)
def beam(s):
    K = np.exp(-(_f[:, None] - XG[None, :]) ** 2 / (2 * s * s)) * i0e(_f[:, None] * XG[None, :] / s ** 2) * XG[None, :] / s ** 2 * _wg[None, :]; K /= K.sum(1)[:, None]; o = np.zeros((NB, len(_f)))
    for i in range(NB): m = np.where((_f >= XE[i] - 1e-9) & (_f <= XE[i + 1] + 1e-9))[0]; t = np.zeros(len(_f)); t[m] = .01; t[m[0]] = t[m[-1]] = .005; t *= _f; o[i] = t / t.sum()
    return o @ K
SG = np.array([.02, .03, .045, .06, .08, .1, .12, .15, .18, .22, .27, .32]); BG = np.array([beam(s) for s in SG])
def on_grid(v, g, w): v = np.clip(v, g[0], g[-1]); k = np.clip(np.searchsorted(g, v) - 1, 0, len(g) - 2); t = (v - g[k]) / (g[k + 1] - g[k]); return np.bincount(k, w * (1 - t), len(g)) + np.bincount(k + 1, w * t, len(g))
_r = np.geomspace(.05, 150, 400); _xi = COS.correlationFunction(_r * COS.h, 0.0); XI = lambda r: np.interp(np.log(np.clip(r, .05, 150)), np.log(_r), _xi)
def neighbours(L, rx): l = np.r_[0, np.geomspace(.01, 60, 500)]; r = np.sqrt((XG[:, None] * L) ** 2 + l[None, :] ** 2); return 2 * np.trapz(XI(r) * (1 - np.exp(-(r / (rx * L)) ** 4) if rx > 0 else 1.0), l, axis=1)
LG = np.linspace(.4, 2.0, 14); TW = {rx: np.array([BG[4] @ neighbours(L, rx) for L in LG]) for rx in (2.4, 0.0)}
SHELLS = {"frozen": [0, .15, .3, 1, 2, 4], "last 2-6": [0, .15, .3, 1, 2, 6], "split 1.5, 2.25": [0, .15, .3, 1, 1.5, 2.25, 4]}; _B = {}
def basis(shells, c5, turb, m):
    """annulus means of the projected, smoothed pressure of each shell holding one full cosmic share, in catalogue units; m = true mass over catalogue mass"""
    key = (shells, round(c5, 3), turb, m)
    if key not in _B:
        E = SHELLS[shells]; k = m ** (1 / 3); S = []
        for a, b in zip(E[:-1], E[1:]): G = weight(lambda x: ((x >= a) & (x < b)).astype(float), c5); S.append(project(lambda x: m ** (2 / 3) * G(x / k) * (NELSON(x / k) if turb else 1.0)))
        _B[key] = np.array([[b @ s for s in S] for b in BG])
    return _B[key]
def c500(M5, z): return float(concentration.concentration(M5 * COS.h, "500c", z, model="diemer19"))
class Stack:
    def __init__(s, c, i, T, w): s.i, s.T, s.w = i, T, w; s.sg = SB / c["th"][i]; s.L = c["R5"][i] * (1 + c["z"][i]); s.iA = 1 / c["A"][i]; W = w / w.sum(); s.M, s.z, s.th = float(W @ c["M5"][i]), float(W @ c["z"][i]), float(W @ c["th"][i]); s.fx = c["Mg"][i] / c["M5"][i]
    def mean(s, k=slice(None)): w = s.w[k] / s.w[k].sum(); return w @ s.T[k]
    def design(s, k=slice(None), shells="frozen", c5=3.0, turb=False, m=1.0, rx=2.4):
        w = s.w[k] / s.w[k].sum(); X = np.tensordot(on_grid(s.sg[k], SG, w), basis(shells, c5, turb, m), 1); t = on_grid(s.L[k], LG, w * s.iA[k]) @ TW[rx]; return np.concatenate([X, t[None] / 1e6 , np.ones((1, NB))])
def solve(d, Ci, X): F = X @ Ci @ X.T; a = np.linalg.solve(F, X @ Ci @ d); r = d - a @ X; return a, float(r @ Ci @ r)
def fit(S, n=1000, seed=21, c5=None, shells="frozen", keep=None, **kw):
    """shares per shell with resampling errors; s_in is all gas inside R500 over CB M500"""
    c5 = c5 or c500(S.M, S.z); rng = np.random.default_rng(seed); N = len(S.w); K = [rng.integers(N, size=N) for _ in range(n)]; Bt = np.array([S.mean(k) for k in K]); Ci = np.linalg.inv(np.cov(Bt.T)); d = S.mean(); a, x2 = solve(d, Ci, S.design(shells=shells, c5=c5, **kw)); E = SHELLS[shells]; nin = E.index(1); mm = nfwm(np.array(E, float), c5); dm = np.diff(mm)
    def read(a): so = a[nin] if E[nin + 1] == 2 else (a[nin] * dm[nin] + a[nin + 1] * (nfwm(2.0, c5) - mm[nin + 1])) / (nfwm(2.0, c5) - 1); return np.array([(a[:nin] * dm[:nin]).sum(), so, a[len(E) - 2], a[len(E) - 1]])
    q = read(a); QB = np.array([read(solve(Bt[j], Ci, S.design(K[j], shells=shells, c5=c5, **kw))[0]) for j in range(n)]); w = S.w / S.w.sum(); fx = float(w @ S.fx); fxb = np.array([(S.w[k] @ S.fx[k]) / S.w[k].sum() for k in K])
    return dict(q=q, b=QB, a=a, x2=x2, dof=NB - len(a), c5=c5, N=N, M=S.M, z=S.z, th=S.th, neff=float(1 / (w ** 2).sum()), fx=fx, fxb=fxb, d=d, e=Bt.std(0), X=S.design(shells=shells, c5=c5, **kw))
