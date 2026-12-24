"""CIG1 blind second program, part 3: the stored sums turned into light, the group catalogue, the CIGALE match, the lone rule, and the fit. Own code; the earlier lanes' programs were read only to learn what the stored numbers mean.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
from b_model import *
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "_external_data")); ST = os.path.join(EXT, "wfi21", "store")
NRND, NP, NB = 60, 20, 400                 # random points per lens, patches of sky, bootstraps
C_ = 299792.458


# ---------------------------------------------------------------- distances
def _table(h0, om, zmax=8., n=40001):
    z = np.linspace(0, zmax, n); h = z[1]; x, w = np.polynomial.legendre.leggauss(4)
    return z, np.r_[0, np.cumsum(sum(b / 2 * h / np.sqrt(om * (1 + z[:-1] + h * (a + 1) / 2) ** 3 + 1 - om) for a, b in zip(x, w)))] * C_ / h0


_T70, _T7 = _table(70., .3), _table(70.4, .272)
def chi(z): return np.interp(z, *_T70)
def wmap7_shift(z): return 2 * np.log10(np.interp(z, *_T70) / np.interp(z, *_T7))      # added to a log star mass made with WMAP7 distances


# ---------------------------------------------------------------- the light
ZM = np.array([.3304, .5079, .7177, .9106])
def _bend(z, cap, b):
    """mean over the bin's own source redshifts of 1 - chi_l/chi_s (0 in front), over its value at the published mean"""
    d = fits.open(os.path.join(EXT, "decade_nz", {"n": "2pt_decade_ngc_20241128.fits", "s": "2pt_decade_sgc_20250218.fits"}[cap]))["nz_source"].data
    lo, hi, p = (np.array(d[k], float) for k in ("Z_LOW", "Z_HIGH", f"BIN{b + 1}")); f = (np.arange(8) + .5) / 8; zs = (lo[:, None] + (hi - lo)[:, None] * f).ravel(); q = np.repeat(p * (hi - lo), 8); q /= q.sum()
    g = np.linspace(.04, .32, 141); y = (np.maximum(1 - chi(g)[:, None] / np.maximum(chi(zs), 1e-3), 0) * q).sum(1) / (1 - chi(g) / chi(ZM[b])); return np.interp(z, g, y)


class Sky:
    """one survey: lenses and, per lens and ring, tangential sum, cross sum and weight (calibration put in), and the same round random points"""
    def __init__(s, nm, bins="all"):
        Z = np.load(os.path.join(ST, f"lens_{nm}.npz")); s.nm = nm; s.k, s.ra, s.de, s.z, s.lm, s.red, s.kl = (Z[q] for q in ("k", "ra", "de", "z", "lm", "red", "kl")); s.n = len(s.k)
        if nm == "kids":
            F = np.load(os.path.join(ST, "sums_kids.npz")); O, R = F["O2"][:, :3, :NR], F["R2"][:, :, :3, :NR].sum(0); V = np.load(os.path.join(EXT, "lvm1", "light.npz")); c = np.interp(s.z, V["GR"], V["cal"]); s.pt = F["pt"]
        else:
            B = np.load(os.path.join(ST, "bins_new.npz")); o, r = B["O"][:, :, :3, :NR].copy(), B["R"][:, :, :, :3, :NR].sum(0); behind = ZM[:, None] > s.z + .2; c = np.ones(s.n); s.pt = np.load(os.path.join(ST, "sums_new.npz"))["pt"]
            # sources that belong to the lens (WFI7 addendum A2): each bin's shear times (sources over random) / H, per class and colour
            lt = [behind[b] & (s.kl == 0) for b in range(4)]; H = sum(o[b, lt[b], 2].sum(0) for b in (2, 3)) * NRND / sum(r[b, lt[b], 2].sum(0) for b in (2, 3)); s.H = H
            for b in range(4):
                for i in range(3):
                    for q in (False, True):
                        g = np.flatnonzero(behind[b] & (s.kl == i) & (s.red == q))
                        if len(g): f = o[b, g, 2].sum(0) * NRND / r[b, g, 2].sum(0) / H; o[b, g, :2] *= f
            O = np.zeros((s.n, 3, NR)); R = O.copy()
            for b in (range(4) if bins == "all" else (2, 3)):
                k = np.where(s.ra < 285, _bend(s.z, "n", b), _bend(s.z, "s", b)) * behind[b]; p = np.stack([k, k, k * k], 1)[:, :, None]; O += o[b] * p; R += r[b] * p
        s.raw = O, R; s.W, s.Wr = O[:, 2], R[:, 2]; s.X, s.Xr = O[:, 1] * c[:, None], R[:, 1] * c[:, None]; s.E, s.Er = O[:, 0] * c[:, None], R[:, 0] * c[:, None]; s.S, s.Sr = None, None

    def light(s, kind):
        """'real': tangential; 'cross'; 'standin': the planted sums set by plant()"""
        return dict(real=(s.E, s.Er), cross=(s.X, s.Xr), standin=(s.S, s.Sr))[kind]

    def plant(s, y, noise=True):
        """made-up light: y per lens and ring, on top of the real cross shear as noise"""
        s.S = s.W * y + (s.X if noise else 0); s.Sr = s.Xr if noise else 0 * s.Xr


# ---------------------------------------------------------------- the fit
_red = {}
def redraws(s, k, seed, other=0, first=True):
    """multiplicities [1 + 20 + 20 + 400, lens]: all; without each patch of sky one, of sky two; bootstrap over lenses. first: this is sky one"""
    key = (s.nm, seed, len(k), int(k.sum()))
    if key not in _red:
        if len(_red) > 8: _red.clear()
        g = np.random.default_rng([seed, int(s.nm == "kids"), len(k)]); n = len(k); J = np.array([(s.pt[k] != p) for p in range(NP)], "f4"); one = np.ones((NP, n), "f4"); B = np.array([np.bincount(g.integers(0, n, n), minlength=n) for _ in range(NB)], "f4")
        _red[key] = np.concatenate([np.ones((1, n), "f4"), J if s.nm == "kids" else one, one if s.nm == "kids" else J, B])
    return _red[key]
def err(a):
    """larger of jackknife (20 patches of each sky) and bootstrap"""
    j = sum((NP - 1) / NP * ((x - x.mean()) ** 2).sum() for x in (a[1:NP + 1], a[NP + 1:2 * NP + 1])); return max(np.sqrt(j), float(np.std(a[2 * NP + 1:])))


FINE = .005
class Fit:
    """parts: list of (sky, lens rows, log mass of each); tab(lm, i) gives the light at the i-th value of `grid`; one number for all parts by least squares over the rings"""
    def __init__(s, parts, tab, grid, light, rings=slice(0, NR), seed=0):
        Y, V, M = [], [], []; rg = np.zeros(NR, bool); rg[rings] = True
        for sky, k, lm in parts:
            n = redraws(sky, k, seed); W = sky.W[k]; E, Er = sky.light(light); wn = n @ W; Y.append(((n @ E[k]) / wn - (n @ Er[k]) / (n @ sky.Wr[k]))[:, rg]); V.append(((sky.X[k] ** 2).sum(0) / W.sum(0) ** 2)[rg]); M.append(np.stack([(n @ (W * tab(lm, i))) / wn for i in range(len(grid))])[:, :, rg])
        s.Y, s.v, M = np.concatenate(Y, 1), np.concatenate(V), np.concatenate(M, 2); s.M, s.grid = M, grid; f = np.arange(grid[0], grid[-1] + 1e-9, FINE); L = CubicSpline(grid, np.log(M), axis=0); s.L = L
        c2 = np.stack([((s.Y - np.exp(L(x))) ** 2 / s.v).sum(1) for x in f]); i = np.clip(c2.argmin(0), 1, len(f) - 2); r = np.arange(len(i)); a, b, c = c2[i - 1, r], c2[i, r], c2[i + 1, r]; s.p = f[i] + np.clip(.5 * (a - c) / np.maximum(a - 2 * b + c, 1e-12), -1, 1) * FINE
        s.edge = float(np.mean((c2.argmin(0) == 0) | (c2.argmin(0) == len(f) - 1))); s.val, s.e = float(s.p[0]), err(s.p); T = np.exp(L(s.val))[0]; s.T = T; s.chi2 = float(((s.Y[0] - T) ** 2 / s.v).sum()); s.dof = len(s.v) - 1
        d = T * L(s.val, 1)[0]; s.fisher = float((d * d / s.v).sum() ** -.5)
def amplitude(parts, tab, light, seed=0):
    """light over a fixed model, per redraw"""
    A = B = 0
    for sky, k, lm in parts:
        n = redraws(sky, k, seed); W = sky.W[k]; E, Er = sky.light(light); wn = n @ W; Y = (n @ E[k]) / wn - (n @ Er[k]) / (n @ sky.Wr[k]); v = (sky.X[k] ** 2).sum(0) / W.sum(0) ** 2; T = ((n[:1] @ (W * tab(lm))) / wn[:1])[0]; A = A + (Y * T / v).sum(1); B = B + (T * T / v).sum()
    return A / B


_rec = {}
def recipe(colour, rcut=1000., curve="simple", gas="point"):
    if gas == "spread" and colour == "blue": gas = "point"
    key = colour, rcut, curve, gas
    if key not in _rec: _rec[key] = Recipe(*key)
    return _rec[key]


# ---------------------------------------------------------------- the catalogue, CIGALE, the lone rule
class Cat:
    def __init__(s):
        D = fits.open(os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; g = lambda n, t=float: np.array(D[n]).astype(t)
        s.tid, s.ra, s.de, s.z, s.lm, s.red, s.fl, s.ap = g("TARGETID", "i8"), g("RA"), g("DEC"), g("Z"), g("LOGMSTAR"), g("QUIESCENT", bool), g("Z_ASSIGNED_FLAG", int), g("APP_MAG_R"); s.meas = (s.fl == 0) | (s.fl == -1)
def match(cat, path):
    """CIGALE star masses on H0 70, matter 0.3, for every row of the group catalogue (nan without one), after section 4 of the frozen page"""
    F = np.load(path); standin = "STANDIN" in F.files; t, z, lm, x2, fm = F["TARGETID"].astype("i8"), F["Z"].astype(float), F["LOGM"].astype(float), F["CHI2"].astype(float), F["FLAG_MASSPDF"].astype(float); o = np.argsort(cat.tid, kind="stable"); i = np.clip(np.searchsorted(cat.tid[o], t), 0, len(o) - 1); row = o[i]; hit = cat.tid[row] == t
    with np.errstate(all="ignore"): okz, okm, okf = np.abs(z - cat.z[row]) < .001, np.isfinite(lm) & (lm > 8), (fm >= .2) & (fm <= 5)
    good = hit & okz & okm & okf; x = np.where(np.isfinite(x2), x2, np.inf); q = np.flatnonzero(good); q = q[np.lexsort((x[q], row[q]))]; q = q[np.r_[True, row[q][1:] != row[q][:-1]]] if len(q) else q; r = row[q]
    new = np.full(len(cat.z), np.nan); new[r] = lm[q] + wmap7_shift(cat.z[r]); c2 = np.full(len(new), np.nan); c2[r] = x2[q]; sf = np.full(len(new), np.nan); fs = F["FLAG_SFRPDF"].astype(float)[q]; v = F["LOGSFR"].astype(float)[q] - lm[q]; sf[r] = np.where(np.isfinite(v) & (fs >= .2) & (fs <= 5), v, np.nan)
    # the other reading of "occurs twice": first the smaller CHI2, then the cuts
    h = np.flatnonzero(hit); h = h[np.lexsort((x[h], row[h]))]; h = h[np.r_[True, row[h][1:] != row[h][:-1]]] if len(h) else h; alt = np.zeros(len(new), bool); alt[row[h[good[h]]]] = True
    rep = dict(rows=len(t), hit=int(hit.sum()), z=int((hit & okz).sum()), mass=int((hit & okz & okm).sum()), flag=int(good.sum()), one=len(r), twice=int(good.sum()) - len(r), lost_other_order=int((np.isfinite(new) & ~alt).sum()))
    return new, c2, sf, rep, standin


def xyz(ra, de): r, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)
def lone(cat, h, lm):
    """WFI2's rule as WFI7 and WFI21 used it: no measured galaxy above the host's log star mass less 0.15 within 1 Mpc on the sky and 1500 km/s; no target of unknown redshift as bright as the host or brighter within 300 kpc"""
    band = (cat.de > cat.de[h].min() - 3) & (cat.de < cat.de[h].max() + 3); a, b = np.flatnonzero(cat.meas & band & (cat.z > .03) & (cat.z < .37)), np.flatnonzero(~cat.meas & band); u = xyz(cat.ra[h], cat.de[h]); da = chi(cat.z[h]) / (1 + cat.z[h]); ok = np.ones(len(h), bool); Ta, Tb = cKDTree(xyz(cat.ra[a], cat.de[a])), cKDTree(xyz(cat.ra[b], cat.de[b]))
    for i0 in range(0, len(h), 10000):
        i = np.arange(i0, min(i0 + 10000, len(h)))
        for T, idx, rad, near in ((Ta, a, 1., True), (Tb, b, .3, False)):
            L = T.query_ball_point(u[i], rad / da[i]); m = np.array([len(q) for q in L]); j = np.repeat(i, m); g = idx[np.concatenate([np.asarray(q, int) for q in L])] if m.sum() else np.zeros(0, int); H = h[j]
            hit = (g != H) & (np.abs(cat.z[g] - cat.z[H]) * C_ / (1 + cat.z[H]) < 1500) & (lm[g] - lm[H] > -.15) if near else cat.ap[g] <= cat.ap[H]
            ok[j[hit]] = False
    return ok
