"""CIG2 blind second program, part 1: MaNGA galaxies weighed by their motions under the law, the go-between fits, and the lenses' light against the law's light on weighed stars.
Written from FROZEN_CRITERIA.md and AMENDMENT_A1.md of this lane; lenses, sums, redraws and the light of a point mass under the law come from CIG1's blind modules (b_light, b_model), imported unchanged.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..")); EXT = os.path.join(ROOT, "_external_data")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "CIG1_light_a0_by_colour", "blind_second_program"))
import b_light as L
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
G, A0U, NR, NP = L.G, L.A0U, L.NR, L.NP
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
COL = {"blue": False, "red": True}
NDRAW, CLIP, NOISE = 500, 4., .15
JAM = os.path.join(EXT, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")


# ---------------------------------------------------------------- the law inside a galaxy
def ordinary(Mt, r, a0):
    """ordinary mass inside r (kpc) from the whole mass Mt the motions show there: Mt g / (g + a0)"""
    g = G * Mt / r ** 2; return Mt * g / (g + a0 * A0U)
def motions(Mb, r, a0):
    """the reverse: g^2 / (a0 + g) = G Mb / r^2 solved for g, given back as a mass"""
    n = G * Mb / r ** 2; return (n / 2 + np.sqrt(n * n / 4 + n * a0 * A0U)) * r ** 2 / G


# ---------------------------------------------------------------- catalogue and MaNGA
class Stars:
    """the matched MaNGA galaxies of section 3: old, new (CIGALE on H0 70, matter 0.3), wis (Wisconsin, nan without), red, z, psat, and r (kpc) and lmt (log mass inside r) for the table's HDU 2, 4, 5. own_z False (check (c) only): any redshift flag, new mass not asked for"""
    def __init__(s, cat, new, psat, wis, own_z=True):
        F = fits.open(JAM, memmap=True); d = F[1].data; mid = np.array([str(x).strip() for x in d["mangaid"]]); first = np.zeros(len(mid), bool); first[np.unique(mid, return_index=True)[1]] = True
        ok = first & (np.array(d["Qual"]) >= 1); ra, de, z, da = (np.array(d[c], float) for c in ("obj_ra", "obj_dec", "z", "DA"))
        own = np.flatnonzero((cat.fl == 0) | (not own_z)); u = L.xyz(ra, de); T = cKDTree(L.xyz(cat.ra[own], cat.de[own])); near = T.query_ball_point(u, 2 * np.sin(np.radians(1.5 / 3600) / 2)); row = np.full(len(mid), -1)
        for i in np.flatnonzero(ok):
            j = [own[q] for q in near[i] if abs(cat.z[own[q]] - z[i]) <= .002]
            if j: row[i] = j[int(np.argmin(((L.xyz(cat.ra[j], cat.de[j]) - u[i]) ** 2).sum(1)))]
        m = np.flatnonzero(row >= 0); s.n_match = len(m); m = m[np.isfinite(new[row[m]]) | (not own_z)]; s.n_both = len(m); m = m[(cat.lm[row[m]] >= 10.4) & (cat.lm[row[m]] <= 11.8)]
        r = {h: np.array(F[h].data["rhalf_arcsec"], float)[m] * da[m] * 1e3 * np.pi / 648000 for h in (2, 4, 5)}; t = {h: np.array(F[h].data["log_Mt_rhalf"], float)[m] for h in (2, 4, 5)}
        f70 = L.chi(z[m]) / (1 + z[m]) / da[m]; s.da = float(np.median(f70)); r = {h: v * f70 for h, v in r.items()}; t = {h: v + np.log10(f70) for h, v in t.items()}          # the table's DA is on another scale (H0 67.7); radius and mass both go as the distance
        good = np.all([np.isfinite(r[h]) & (r[h] > 0) & np.isfinite(t[h]) & (t[h] > 5) for h in r], 0); s.n_bad = int((~good).sum()); m = m[good]; s.r, s.lmt = {h: v[good] for h, v in r.items()}, {h: v[good] for h, v in t.items()}
        q = row[m]; s.row, s.old, s.new, s.wis, s.red, s.z, s.psat = q, cat.lm[q], new[q], wis[q], cat.red[q], cat.z[q], psat[q]; s.n = len(q); s.twice = s.n - len(np.unique(q))


def load():
    """group catalogue, new masses by row, P_SAT, Wisconsin's mass by row, the matched galaxies, the two skies"""
    cat = L.Cat(); new, _, _, rep, standin = L.match(cat, os.path.join(EXT, "cig1", "cigale_rows.npz")); assert not standin
    psat = np.array(fits.open(os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data["P_SAT"], float); W = np.load(os.path.join(EXT, "wfi14", "masses.npz")); wis = np.full(len(cat.z), np.nan); wis[W["row"]] = W["B"]; assert np.abs(cat.lm[W["row"]] - W["A"]).max() < 1e-6
    sk = [L.Sky("kids"), L.Sky("new")]
    for s in sk: assert np.abs(cat.z[s.k] - s.z).max() < 1e-9 and (cat.red[s.k] == s.red).all(); s.new, s.wis, s.psat = new[s.k], wis[s.k], psat[s.k]; s.ok = np.isfinite(s.new)
    S = Stars(cat, new, psat, wis); S.anyz = lambda: Stars(cat, new, psat, wis, False); S.flag = cat.fl; return cat, new, S, sk


# ---------------------------------------------------------------- weighing and the go-between
def weigh(S, k, a0, hdu=4, share=.25, lmt=None, inner="new"):
    """log M_w of galaxies k; lmt [.., galaxy] in place of the table's; nan where gas eats all. inner 'weighed': gas inside r from the weighed mass itself (solved by turns)"""
    blue = ~S.red[k]; B = ordinary(10 ** (S.lmt[hdu][k] if lmt is None else lmt), S.r[hdu][k], a0); left = B - share * blue * L.cold_gas(10 ** S.new[k]) if share else B
    if inner == "weighed":
        for _ in range(60): left = B - share * blue * L.cold_gas(2 * np.maximum(left, 1e7))
    with np.errstate(all="ignore"): return np.log10(np.where(left > 0, 2 * left, np.nan))
def draws(n, seed, nd=NDRAW):
    """rows of galaxy numbers: the sample itself, then nd bootstrap draws"""
    return np.concatenate([np.arange(n)[None], np.random.default_rng([2024, seed, n]).integers(0, n, (nd, n))])
def line(X, y, idx):
    """least squares of y on 1, X[:, 0], .. for every row of idx, galaxies equal; those beyond 4 robust errors (1.48 x median deviation from the median) dropped once, those without a mass (nan) left out. y: [galaxy], or [row, galaxy] with idx the plain order. Returns coefficients [row, 1 + columns], number dropped and scatter of the first row"""
    idx = np.broadcast_to(idx, (len(y), len(X))) if y.ndim == 2 else idx; X1 = np.column_stack([np.ones(len(X)), X])[idx]; Y = y[idx] if y.ndim == 1 else y; fin = np.isfinite(Y); Y = np.where(fin, Y, 0.); w = fin.astype(float); med = np.median if fin.all() else np.nanmedian
    for turn in (0, 1):
        c = np.linalg.solve(np.einsum("dgi,dgj,dg->dij", X1, X1, w), np.einsum("dgi,dg,dg->di", X1, Y, w)[..., None])[..., 0]; res = Y - np.einsum("dgi,di->dg", X1, c)
        if turn == 0: q = np.where(fin, res, np.nan); dev = np.abs(q - med(q, 1)[:, None]); w = (dev <= CLIP * 1.48 * med(dev, 1)[:, None]).astype(float)
    return c, int((fin[0] & (w[0] == 0)).sum()), float(np.sqrt((w[0] * res[0] ** 2).sum() / (w[0].sum() - X1.shape[2])))
def go(S, k, y, between="both", idx=None):
    """[row, 3] coefficients on 1, old - 11, new - 11 (zero for a mass not used); between 'wis': on 1, Wisconsin - 11 (third column zero)"""
    idx = np.arange(len(k))[None] if idx is None else idx; cols = dict(both=(S.old, S.new), old=(S.old,), new=(S.new,), wis=(S.wis,))[between]; c, nd, sc = line(np.column_stack([v[k] - 11 for v in cols]), y, idx); z = np.zeros(len(c)); return (np.column_stack([c[:, 0], z, c[:, 1]]) if between == "new" else c if between == "both" else np.column_stack([c, z])), nd, sc


# ---------------------------------------------------------------- the law's light
class Law:
    """light per ring of a point mass, one a0 and one cut, tabled in log mass"""
    LM = np.arange(6., 14.601, .1); kept = {}
    def __init__(s, a0, rcut): M = 10 ** s.LM; s.c = CubicSpline(s.LM, np.log(L.ring_excess(M, 0 * M, np.full(len(M), a0 * A0U), rcut)), axis=0)
    def __call__(s, lm): return np.exp(s.c(np.clip(lm, 6., 14.6)))
def law(a0, rcut=1000.):
    k = round(np.log10(a0), 9), rcut
    if k not in Law.kept: Law.kept[k] = Law(a0, rcut)
    return Law.kept[k]
def total(lw, new, red, gas="new", half=False):
    """log of all ordinary matter of a lens: weighed stars (or half of them and half the new mass) and its gas, blue cold, red hot"""
    m = 10 ** lw; m = .5 * m + .5 * 10 ** new if half else m
    return np.log10(m if gas == "none" else m + (L.hot_gas if red else L.cold_gas)(10 ** new if gas == "new" else m))


# ---------------------------------------------------------------- the lenses of one colour
class Part:
    """lenses of one colour in one sky, with the light and weights of every redraw (CIG1's: all, 20 + 20 patches, 400 bootstraps)"""
    CELL = .025
    def __init__(s, sky, red, light, cut=None):
        k = np.flatnonzero(sky.ok & (sky.red == red) & (True if cut is None else cut(sky))); s.nm, s.red, s.k, s.old, s.new, s.wis = sky.nm, red, k, sky.lm[k], sky.new[k], sky.wis[k]; s.W = sky.W[k]; E, Er = sky.light(light); n = L.redraws(sky, k, 1 + red); s.N = n; s.wn = n @ s.W; s.Y = (n @ E[k]) / s.wn - (n @ Er[k]) / (n @ sky.Wr[k]); s.Y[0] = E[k].sum(0) / s.W.sum(0) - Er[k].sum(0) / sky.Wr[k].sum(0); s.v = (sky.X[k] ** 2).sum(0) / s.W.sum(0) ** 2
        c = np.unique(np.stack([np.floor(s.old / s.CELL), np.floor(s.new / s.CELL)], 1), axis=0, return_inverse=True)[1].ravel(); w = s.W.sum(1); b = lambda q: np.bincount(c, q); s.cW = np.stack([b(s.W[:, i]) for i in range(NR)], 1); g = b(w) > 0; s.cW = s.cW[g]; s.co, s.cn = (b(w * s.old) / np.maximum(b(w), 1e-30))[g], (b(w * s.new) / np.maximum(b(w), 1e-30))[g]          # lenses without any source behind them carry no weight
    def lw(s, c, cell=False): o, n = (s.co, s.cn) if cell else (s.old, s.new); return c[..., :1] + c[..., 1:2] * (o - 11) + c[..., 2:3] * (n - 11)
    def one(s, c, F, move=0., **kw):
        """the law's light on the lenses as they are"""
        return (s.W * F(total(s.lw(c) + move, s.new, s.red, **kw))).sum(0) / s.W.sum(0)
    def redrawn(s, c, F, **kw):
        t = s.W * F(total(s.lw(c), s.new, s.red, **kw)); T = (s.N @ t.astype("f4")) / s.wn; T[0] = t.sum(0) / s.W.sum(0); return T
    def drawn(s, c, F, T0, **kw):
        """light for many sets of coefficients [row, 3]: lenses put in cells of 0.025 dex of old and new mass, scaled so that the first row gives T0"""
        o = np.concatenate([np.einsum("dcr,cr->dr", F(total(s.lw(c[i:i + 64], True), s.cn, s.red, **kw)), s.cW) for i in range(0, len(c), 64)]); return T0 * o / o[:1]


def amp(P, T, rg, first=False):
    """light over law, least squares over the rings rg of all parts; T: list of [row, ring] or [ring]; first: the undisturbed light against every row of T"""
    a = b = 0.
    for p, t in zip(P, T): y = p.Y[:1] if first else p.Y; t = np.atleast_2d(t); a = a + (y * t / p.v)[:, rg].sum(1); b = b + (t * t / p.v)[:, rg].sum(1)
    return a / b
def lg(a):
    with np.errstate(all="ignore"): return np.log10(np.where(a > 0, a, np.nan))
def shape(P, T, A, rg): return float(sum((((p.Y[0] - A * t[0]) ** 2 / p.v)[rg]).sum() for p, t in zip(P, T))), len(P) * int(rg.sum()) - 1
