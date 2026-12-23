"""CNL1 blind second program, common parts: the law's widths by an own Jeans step, the depth of the catalogue, the softly clipped second moment.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle. Information only."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); EXT = os.path.join(REPO, "_external_data"); TMP = os.path.join(EXT, "cnl1", "blind")
os.environ.setdefault("WFI7_STORE", os.path.join(EXT, "wfi7")); os.environ.setdefault("WFI7_CAT", os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "WFI7_equal_mass_by_light"))
C = 299792.458; G = 4.30091e-6                                      # km/s; kpc (km/s)^2 / Msun
FT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; A0K = {k: a * 3.0857e19 / 1e6 for k, a in A0.items()}   # (km/s)^2 / kpc
CLASS = {1: (10.9, 11.2), 2: (11.2, 11.7)}; RUNG = ("0", "1", "2", "3-4", "5-7", "8+"); NR = 6; GROUP = np.array([0, 0, 1, 1, 2, 2])
WSTAR = {("canonical", 2): 2.12, ("alt", 2): 2.03, ("canonical", 1): 2.17, ("alt", 1): 2.08}
def rung(n): return np.searchsorted([1, 2, 3, 5, 8], n, side="right")
# ------------------------------------------------------------------ distances (matter 0.3, H0 70)
_z = np.linspace(0, .6, 12001); _e = 1 / np.sqrt(.3 * (1 + _z) ** 3 + .7); _d = np.r_[0, np.cumsum(.5 * (_e[1:] + _e[:-1]) * np.diff(_z))] * C / 70
def dc(z): return np.interp(z, _z, _d)
def da(z): return dc(z) / (1 + z)
def vec(ra, de): a, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
# ------------------------------------------------------------------ the law and its widths
def g_law(M, r, foot):
    gn = G * M / r ** 2; return gn / 2 + np.sqrt(gn ** 2 / 4 + A0K[foot] * gn)
LM = np.arange(10., 15.61, .05); LR = np.linspace(np.log(20.), np.log(600.), 24); RS = np.geomspace(40., 2560., 13)
def nu(r, rs): return 1 / (r * (r + rs) ** 2)
def sigma_r(M, r, rs, foot, top=30000.):
    """one-dimensional spread at the true distance r (isotropic): (1/nu) int_r nu g dr"""
    x = np.linspace(0, 1, 400)[None] * np.log(top / r)[:, None]; q = r[:, None] * np.exp(x); f = nu(q, rs) * g_law(np.asarray(M)[:, None] if np.ndim(M) else M, q, foot) * q
    return np.sqrt((.5 * (f[:, 1:] + f[:, :-1]) * np.diff(x, axis=1)).sum(1) / nu(r, rs))
def table(foot):
    """ln of the line-of-sight width [rs, log M, ln R]; Sigma S^2 = 2 int nu g sqrt(r^2 - R^2) dr for isotropic orbits"""
    p = os.path.join(TMP, f"jeans_{foot}.npy")
    if os.path.exists(p): return np.load(p)
    T = np.empty((len(RS), len(LM), len(LR)))
    for j, lr in enumerate(LR):
        R = np.exp(lr); t = np.linspace(0, np.arccosh(30000. / R), 1500); r = R * np.cosh(t); s = R * np.sinh(t); dt = t[1]
        w = np.full(len(t), dt); w[0] = w[-1] = dt / 2
        gg = g_law((10 ** LM)[:, None], r[None], foot)
        for i, rs in enumerate(RS): n = nu(r, rs); T[i, :, j] = .5 * np.log((gg * (n * s * s * w)[None]).sum(1) / (n * r * w).sum())
    os.makedirs(TMP, exist_ok=True); np.save(p, T); return T
def width(T, irs, lm, R):
    """ln S at rs index irs (may be a fraction), log M array, R array (broadcast)"""
    a = np.clip(irs, 0, len(RS) - 1.001); ia = int(a); fa = a - ia; X = T[ia] * (1 - fa) + T[ia + 1] * fa
    m = np.clip((lm - LM[0]) / (LM[1] - LM[0]), 0, len(LM) - 1.001); im = m.astype(int); fm = m - im; r = np.clip((np.log(R) - LR[0]) / (LR[1] - LR[0]), 0, len(LR) - 1.001); ir = r.astype(int); fr = r - ir
    return (1 - fm) * ((1 - fr) * X[im, ir] + fr * X[im, ir + 1]) + fm * ((1 - fr) * X[im + 1, ir] + fr * X[im + 1, ir + 1])
# ------------------------------------------------------------------ companions' own profile: rs from ring counts, projected NFW
RE = np.array([30., 50, 80, 120, 180, 250, 350, 500])
def _shape():
    out = np.empty((len(RS), len(RE) - 1))
    for i, rs in enumerate(RS):
        x = np.geomspace(RE[0], RE[-1], 400); t = np.linspace(0, 1, 600)[None] * np.arccosh(30000. / x)[:, None]; r = x[:, None] * np.cosh(t); y = nu(r, rs) * r; S = 2 * (.5 * (y[:, 1:] + y[:, :-1]) * np.diff(t, axis=1)).sum(1); f = S * x * x; c = np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(np.log(x)))]; n = np.diff(np.interp(np.log(RE), np.log(x), c)); out[i] = n / n.sum()
    return out
SHAPE = _shape()
def fit_rs(n, b, w):
    """n = counts inside the window per ring, b = expected background there, w = share of the background's own noise (b x w added to the variance): index of rs (fraction), least squares in rings with the variance from the model"""
    chi = np.empty(len(RS)); d = n - b
    for i, s in enumerate(SHAPE):
        A = max(d.sum(), 1.); 
        for _ in range(3): v = np.maximum(A * s + b + b * w, 1.); A = max((d * s / v).sum() / (s * s / v).sum(), 1e-3)
        chi[i] = ((d - A * s) ** 2 / v).sum() + np.log(v).sum()
    k = int(np.argmin(chi))
    if 0 < k < len(RS) - 1:
        a, b_, c = chi[k - 1:k + 2]; den = a - 2 * b_ + c; return k + (.5 * (a - c) / den if den > 0 else 0.)
    return float(k)
# ------------------------------------------------------------------ softly clipped second moment
NG = np.linspace(np.log(.15), np.log(150.), 140); WIN = 1500.; K = 2.
class Pairs:
    """h host number (0..nh-1), R kpc, v km/s; back = pairs that stand for the background with lam = background density per km/s (both signs) each one stands for; lmh = log star mass of the host; rung per pair; one class, one arm"""
    def __init__(s, nh, h, R, v, lmh, rg, bh, bR, blam, blmh, brg, k=K, win=WIN, hw=None):
        s.nh, s.h, s.R, s.v, s.lm, s.rg, s.bh, s.bR, s.bl, s.blm, s.brg, s.k, s.win = nh, h, R, np.abs(v), lmh, rg, bh, bR, blam, blmh, brg, k, win; s.hw = np.ones(nh) if hw is None else hw
def _bgint(S, k, win):
    """integrals over |v| < win of w and w u^2 for a flat density of 1 per km/s; w = exp(-u^2/2k^2), u = v/S"""
    x = win / S / k / np.sqrt(2); i0 = k * np.sqrt(2 * np.pi) * erf(x); i2 = k * k * (i0 - 2 * (win / S) * np.exp(-x * x)); return S * i0, S * i2
def moments(P, T, irs, rg, rlo=30., rhi=300.):
    """[host, need grid] of the estimating sum, for rung rg at rs index irs; also the plain version (same width for all) on a grid of widths"""
    t = P.k ** 2 / (1 + P.k ** 2); a = (P.rg == rg) & (P.R >= rlo) & (P.R < rhi) & (P.v < P.win); b = (P.brg == rg) & (P.bR >= rlo) & (P.bR < rhi); E = np.zeros((P.nh, len(NG)))
    for j, n in enumerate(NG):
        S = np.exp(width(T, irs, P.lm[a] + n / np.log(10), P.R[a])); u2 = (P.v[a] / S) ** 2; e = np.exp(-u2 / 2 / P.k ** 2) * (u2 - t); E[:, j] = np.bincount(P.h[a], e, P.nh)
        if b.any(): S = np.exp(width(T, irs, P.blm[b] + n / np.log(10), P.bR[b])); i0, i2 = _bgint(S, P.k, P.win); E[:, j] -= np.bincount(P.bh[b], P.bl[b] * (i2 - t * i0), P.nh)
    return E * P.hw[:, None]
VG = np.geomspace(40., 1200., 100)
def plain(P, rg, rlo=30., rhi=300.):
    t = P.k ** 2 / (1 + P.k ** 2); a = (P.rg == rg) & (P.R >= rlo) & (P.R < rhi) & (P.v < P.win); b = (P.brg == rg) & (P.bR >= rlo) & (P.bR < rhi); u2 = (P.v[a][:, None] / VG[None]) ** 2; e = np.exp(-u2 / 2 / P.k ** 2) * (u2 - t); E = np.array([np.bincount(P.h[a], e[:, j], P.nh) for j in range(len(VG))]).T; i0, i2 = _bgint(VG, P.k, P.win); B = np.bincount(P.bh[b], P.bl[b], P.nh); return (E - B[:, None] * (i2 - t * i0)[None]) * P.hw[:, None]
def root(E, x):
    """largest x where E goes from above zero to below; E [draw, grid]"""
    E = np.atleast_2d(E); s = (E[:, :-1] > 0) & (E[:, 1:] <= 0); j = s.shape[1] - 1 - np.argmax(s[:, ::-1], axis=1); r = np.arange(len(E)); y = x[j] + (x[j + 1] - x[j]) * E[r, j] / (E[r, j] - E[r, j + 1] + 1e-300); return np.where(s.any(1), y, np.where(E[:, 0] <= 0, x[0], x[-1]))
def counts(P, grp, W, vmax=700.):
    """ring counts within vmax km/s and expected background, for each draw of hosts (rows of W): arrays [draw, ring]"""
    a = np.isin(P.rg, grp) & (P.v < vmax) & (P.R >= RE[0]) & (P.R < RE[-1]); b = np.isin(P.brg, grp) & (P.bR >= RE[0]) & (P.bR < RE[-1]); nb = len(RE) - 1; ia, ib = np.digitize(P.R[a], RE) - 1, np.digitize(P.bR[b], RE) - 1; H = np.zeros((P.nh, nb)); B = np.zeros((P.nh, nb)); np.add.at(H, (P.h[a], ia), 1.); np.add.at(B, (P.bh[b], ib), P.bl[b] * 2 * vmax); return W @ (H * P.hw[:, None]), W @ (B * P.hw[:, None])
def draws(nh, n, seed): r = np.random.default_rng(seed); return np.array([np.bincount(r.integers(0, nh, nh), minlength=nh) for _ in range(n)], "f4")
def measure(P, tabs, ndraw=300, seed=1, rlo=30., rhi=300., rsf=1., rungs=range(NR), refit=True, minpairs=1, rsfix=None):
    """need per rung on each footing (keys of tabs) with errors; dict"""
    W = np.vstack([np.ones((1, P.nh), "f4"), draws(P.nh, ndraw, seed)]); out = {"rs": {}, "sd": [None] * NR, "n": [0] * NR, "need": {f: [None] * NR for f in tabs}, "D": {f: [None] * NR for f in tabs}}; ir = {}
    for g in range(3):
        n, b = counts(P, np.flatnonzero(GROUP == g), W); lamr = .5; ir[g] = np.array([fit_rs(n[d], b[d], lamr) for d in range(len(W))]) + np.log(rsf) / np.log(RS[1] / RS[0]); ir[g] = np.clip(ir[g], 0, len(RS) - 1.001)
        if not refit: ir[g][:] = ir[g][0]
        if rsfix: ir[g][:] = np.interp(np.log(rsfix[g]), np.log(RS), np.arange(len(RS)))
        out["rs"][g] = [float(np.exp(np.interp(x, np.arange(len(RS)), np.log(RS)))) for x in (ir[g][0], *np.percentile(ir[g][1:], [16, 84]))]
    for q in rungs:
        m = (P.rg == q) & (P.R >= rlo) & (P.R < rhi) & (P.v < P.win); out["n"][q] = int(m.sum())
        if m.sum() < minpairs: continue
        s = root(W @ plain(P, q, rlo, rhi), VG); lo, hi = np.percentile(s[1:], [16, 84]); out["sd"][q] = [float(s[0]), float((hi - lo) / 2)]
        r = ir[GROUP[q]]; idx = np.unique(np.r_[np.floor(r), np.floor(r) + 1]).astype(int); idx = idx[idx < len(RS)]
        for f, T in tabs.items():
            E = {i: W @ moments(P, T, float(i), q, rlo, rhi) for i in idx}; y = {i: root(E[i], NG) for i in idx}; lo = np.floor(r).astype(int); fr = r - lo; d = np.arange(len(r)); A = np.array([y.get(i, np.full(len(r), np.nan)) for i in range(len(RS))]); L = A[lo, d] * (1 - fr) + np.where(fr > 0, A[np.minimum(lo + 1, len(RS) - 1), d], 0) * fr
            a, b = np.percentile(L[1:], [16, 84]); out["need"][f][q] = [float(np.exp(L[0])), float(np.hypot((b - a) / 2, .05))]; out["D"][f][q] = L[1:]
    return out
# ------------------------------------------------------------------ depth: star mass at which half the galaxies are brighter than r 19.5
def depth_fit(c, lim=19.5):
    """galaxies at 0.6 to 0.7 of the redshift, dimmed to it (1.0 mag per unit redshift for the band shift): the star mass where half would be brighter than r lim. First try (median of star mass + 0.4 (r - lim) of galaxies well above the limit) sat 0.3 dex too high, because massive galaxies give less light per star mass; replaced before any speed was formed"""
    ms = (c["fl"] == 0) | (c["fl"] == -1); zz = np.arange(.03, .176, .01); L = []; DM = lambda z: 5 * np.log10(dc(z) * (1 + z)); g = np.arange(7.2, 11., .05)
    for z in zz:
        m = ms & (c["z"] > .6 * z) & (c["z"] < .7 * z); ap = c["ap"][m] + DM(z) - DM(c["z"][m]) + (z - c["z"][m]); o = np.argsort(c["lm"][m]); lm, y = c["lm"][m][o], np.r_[0, np.cumsum(ap[o] < lim)]; lo, hi = np.searchsorted(lm, g - .1), np.searchsorted(lm, g + .1); f = (y[hi] - y[lo]) / np.maximum(hi - lo, 1); f[hi - lo < 30] = 0; k = np.flatnonzero(f > .5)[0]; L.append(g[k - 1] + .05 * (.5 - f[k - 1]) / (f[k] - f[k - 1]))
    return np.polyfit(np.log10(zz), L, 3), zz, np.array(L)
def depth(p, z): return np.polyval(p, np.log10(z))
