"""CLD05 estimator, one code for data, simulation mocks, pointed clusters and mutations. Velocities in km/s, masses in M_sun, R in Mpc.
sig_E08: Evrard et al. 2008 (ApJ 672, 122): 1D dispersion inside r200c of collisionless matter = 1082.9 km/s x [h(z) M200c / 1e15 M_sun]^0.3361.
Per cluster: velocities v_j inside +-KW predicted dispersions; model: Gaussian of width s about an unknown centre (prior: catalogue redshift error and 0.35 of the predicted
dispersion) plus a flat background whose expected count comes from galaxies far outside the window (lognormal factor kap, spread 0.6 in ln). Clusters are then joined by
lg(sigma_i / predicted_i) ~ N(ALPHA (lev + b x_i) + lg A_i, tau): lev and b are in dex of MASS, tau in dex of sigma."""
import math
import numpy as np
from scipy.optimize import minimize
from scipy.special import erf, gammaln
ALPHA, SIG15, CKMS = 0.3361, 1082.9, 299792.458
SG = np.arange(-0.48, 0.4801, 0.02); NF = 12; FF = (np.arange(NF) + 0.5) / NF; FF[0] = 0.02      # grids: lg(sigma / predicted); share of unrelated galaxies
KW = 5.0; ERRV = 25.0; SPB = 0.6; KAPS = np.exp(np.arange(-1.5, 1.51, 0.25)); BGV = 6000.0
def sig_E08(M200, hz): return SIG15 * (hz * np.asarray(M200) / 1e15) ** ALPHA
def peak(v, sp, search):
    """richest velocity peak within +-search (kernel: the predicted dispersion, at least 250 km/s); used only where the catalogue redshift is photometric"""
    m = np.abs(v) <= search
    if not m.any(): return None
    k = max(sp, 250.0); u = v[m]; d = np.exp(-0.5 * ((u[:, None] - v[None, :]) / k) ** 2).sum(1); i = int(np.argmax(d)); return float(np.mean(v[np.abs(v - u[i]) < 2 * k]))
def table(v, sp, ez=0.0, kw=KW):
    """ln of the likelihood over the flat one, on (SG, FF), marginalised over the centre"""
    W = kw * sp; p0 = math.hypot(ez, 0.35 * sp); x = np.linspace(-2.5, 2.5, 25); c0 = np.clip(x * p0, -0.8 * W, 0.8 * W); pc = np.exp(-0.5 * x ** 2); pc /= pc.sum(); sg = np.sqrt((10 ** SG * sp) ** 2 + ERRV ** 2)
    nm = 0.5 * (erf((W - c0[None, :]) / (sg[:, None] * math.sqrt(2))) + erf((W + c0[None, :]) / (sg[:, None] * math.sqrt(2))))
    g = np.exp(-0.5 * ((v[None, None, :] - c0[None, :, None]) / sg[:, None, None]) ** 2) * (2 * W / math.sqrt(2 * math.pi)) / (sg[:, None, None] * nm[:, :, None])
    L = np.stack([np.log1p((1 - f) * (g - 1)).sum(-1) for f in FF], -1); m = L.max(); return np.log(np.einsum("svf,v->sf", np.exp(L - m), pc) + 1e-300) + m
def fweight(N, B):
    """prior weight of each share f for every factor in KAPS: flat in the number of members, lognormal background about kap x B; total count Poisson"""
    T = np.exp(np.linspace(math.log(0.1), math.log(4.0 * N + 12), 60)); dl = math.log(T[1] / T[0]); lp = N * np.log(T) - T - gammaln(N + 1); o = np.empty((len(KAPS), NF)); b = np.maximum(FF[None, :] * T[:, None], 1e-9)
    for i, k in enumerate(KAPS): y = (np.log(b) - math.log(k * max(B, 0.02))) / SPB; o[i] = (np.exp(lp)[:, None] * T[:, None] ** 2 * dl * np.exp(-0.5 * y ** 2) / (b * SPB * math.sqrt(2 * math.pi))).sum(0) / NF
    return o
def window(v, r, sp, ez, rin, kw=KW, photo=False, vlo=-1e9, vhi=1e9, search=None):
    """v: velocities about the catalogue redshift of galaxies out to 3 apertures, r: radius / aperture; the list is complete only for vlo < v < vhi. Members: rin < r < 1 and |v| < kw sp
    (about the peak if the redshift is photometric). Expected background in that window: galaxies at r < 3, more than one further sp outside the window and up to 6000 km/s beyond, scaled by area and velocity"""
    m = (r < 1) & (r > rin); e = ez
    if photo:
        c = peak(v[m], sp, search if search else 3 * ez)
        if c is None: return None
        v, vlo, vhi, e = (v - c) / (1 + c / CKMS), vlo - c, vhi - c, 0.5 * sp
    W = kw * sp
    if vlo > -W or vhi < W: return None                                   # the list does not cover the window
    lo = W + sp; up, dn = min(lo + BGV, vhi), min(lo + BGV, -vlo); wd = max(up - lo, 0) + max(dn - lo, 0); o = ((v > lo) & (v < up)) | ((v < -lo) & (v > -dn)); B = o.sum() / (9.0 * wd) * 2 * W * (1 - rin ** 2) if wd > 0 else 0.0
    return v[m & (np.abs(v) < W)], sp, e, float(B)
class Set:
    """curves of a set of clusters: C[kap, cluster, s] = ln evidence"""
    def __init__(s, items, kw=KW):
        # items: list of (v, sigma_pred, ez, B) with v inside the window; clusters without galaxies carry no information and are left out
        s.i = np.array([i for i, t in enumerate(items) if t is not None and len(t[0]) >= 2], int); C = []
        for i in s.i: v, sp, ez, B = items[i]; t = table(v, sp, ez, kw); m = t.max(); C.append(np.log(np.einsum('sf,kf->ks', np.exp(t - m), fweight(len(v), B)) + 1e-300) + m)
        s.C = np.array(C).transpose(1, 0, 2) if len(C) else np.zeros((len(KAPS), 0, len(SG))); s.n = np.array([len(items[i][0]) for i in s.i])
def ker(mu, tau): k = np.exp(-0.5 * ((SG[None, :] - np.asarray(mu)[:, None]) / tau) ** 2); return k / k.sum(1, keepdims=True)
def fit(S, x, off=0.0, slope=True, wt=None, kap=None, start=(0.0, 0.0, 0.055), tau=None):
    """maximum likelihood (lev, b, tau) and background factor (profiled on KAPS); weak prior on tau: 0.055 dex within a factor e^0.4"""
    w = np.ones(len(x)) if wt is None else wt; off = np.broadcast_to(off, len(x)); m = S.C.max((0, 2)); best = None; ks = range(len(KAPS)) if kap is None else [kap]
    def run(k, st):
        E = np.exp(S.C[k] - m[:, None])
        def f(p):
            t = max(math.exp(p[-1]), 0.012) if tau is None else tau; b = p[1] if slope else 0.0; return -(w * np.log((E * ker(ALPHA * (p[0] + b * x) + off, t)).sum(1) + 1e-300)).sum() + (0.5 * ((p[-1] - math.log(0.055)) / 0.4) ** 2 if tau is None else 0)
        p0 = np.array([st[0]] + ([st[1]] if slope else []) + ([math.log(st[2])] if tau is None else [])); sx = np.vstack([p0] + [p0 + np.eye(len(p0))[j] * 0.15 for j in range(len(p0))]); return minimize(f, p0, method="Nelder-Mead", options=dict(xatol=3e-4, fatol=3e-3, maxiter=400, initial_simplex=sx))
    if kap is None:                                              # coarse pass at the starting values, then the best factor and its neighbours
        c = [-(w * np.log((np.exp(S.C[k] - m[:, None]) * ker(ALPHA * (start[0] + start[1] * x) + off, start[2])).sum(1) + 1e-300)).sum() for k in ks]; k0 = int(np.argmin(c)); r0 = run(k0, start); st = (r0.x[0], r0.x[1] if slope else 0.0, math.exp(r0.x[-1]) if tau is None else tau); ks = [k for k in (k0 - 1, k0 + 1) if 0 <= k < len(KAPS)]; best = (r0.fun, k0, r0.x)
        while ks:
            k = ks.pop(); r = run(k, st)
            if r.fun < best[0] - 1e-6: best = (r.fun, k, r.x); ks = [q for q in (2 * k - k0,) if 0 <= q < len(KAPS) and q != k]; k0 = k
    else: r = run(kap, start); best = (r.fun, kap, r.x)
    p = best[2]; return dict(lev=float(p[0]), b=float(p[1]) if slope else 0.0, tau=float(math.exp(p[-1])) if tau is None else tau, kap=int(best[1]), f=float(best[0]))
def boot(S, x, n=100, seed=5, grp=None, **k):
    """point fit and bootstrap over clusters (or over groups grp), background factor held at its best value"""
    g = np.random.default_rng(seed); c = fit(S, x, **k); u, gi = (np.arange(len(x)), np.arange(len(x))) if grp is None else np.unique(grp, return_inverse=True); o = []
    for _ in range(n): w = np.bincount(g.integers(0, len(u), len(u)), minlength=len(u)).astype(float)[gi]; q = fit(S, x, wt=w, kap=c["kap"], start=(c["lev"], c["b"], c["tau"]), **k); o.append((q["lev"], q["b"], q["tau"]))
    return c, np.array(o)
def clip(v, sp, nmin=8):
    """second route: gapper dispersion after iterative 3 sigma clipping from +-3 sp; returns lg(sigma / sp), its error, n"""
    u = v[np.abs(v) < 3.0 * sp]
    for _ in range(30):
        if len(u) < nmin: return None
        x = np.sort(u); n = len(x); i = np.arange(1, n); s = math.sqrt(math.pi) / (n * (n - 1)) * float((i * (n - i) * np.diff(x)).sum()); m = float(np.median(x)); w = u[np.abs(u - m) < 3 * s]
        if len(w) == len(u): break
        u = w
    s = math.sqrt(max(s ** 2 - ERRV ** 2, 1.0)); return math.log10(s / sp), 0.4343 / math.sqrt(2 * (len(u) - 1)), len(u)
def route2(items, x, idx=None):
    """clipped gapper dispersions (8 or more galaxies) regressed on x with weights 1 / (err^2 + 0.06^2): (level, slope) in dex of mass, n"""
    a = [(clip(t[0], t[1]), x[i]) for i, t in enumerate(items) if t is not None and len(t[0]) >= 8]; a = [(q[0], q[1], u) for q, u in a if q is not None]; y, e, u = map(np.array, zip(*a)); w = 1 / (e ** 2 + 0.06 ** 2); A = np.c_[np.ones(len(u)), u]
    c = np.linalg.solve(np.einsum("ni,n,nj->ij", A, w, A), np.einsum("ni,n,n->i", A, w, y / ALPHA)); return float(c[0]), float(c[1]), len(u)
