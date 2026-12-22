"""ENV2 second program (blind), shared parts: cosmology, catalogues with real redshifts, company, patches, pair sums. Own code. No theory is loaded. Information only."""
import os, sys, ctypes, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")   # false alarms of the macOS linear algebra library
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..", "..")); C = os.path.join(H, "cache")
D = os.path.join(REPO, "real_research", "data", "lensing_rar"); N30 = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT30_two_stacks")
CL, OM = 299792.458, 0.3
ED = np.logspace(np.log10(0.03), np.log10(3.0), 16); RC = np.sqrt(ED[1:] * ED[:-1]); BE = np.array([8.5, 10.3, 10.6, 10.8, 11.0])
RNG = {"0.05-0.4": (0.05, 0.4), "0.4-1.1": (0.4, 1.1), "1.1-2.6": (1.1, 2.6)}
RI = {k: np.where((RC > a) & (RC < b))[0] for k, (a, b) in RNG.items()}   # rings by their (geometric) centre
_z = np.linspace(0, 8, 80001); _i = 1 / np.sqrt(OM * (1 + _z) ** 3 + 1 - OM); _c = np.concatenate([[0], np.cumsum(0.5 * (_i[1:] + _i[:-1]) * np.diff(_z))]) * CL / 70
def chi(z): return np.interp(z, _z, _c)
def DAz(z): return chi(z) / (1 + z)
def DLz(z): return chi(z) * (1 + z)
def Ez(z): return np.sqrt(OM * (1 + z) ** 3 + 1 - OM)
def uv(r, d):
    r, d = np.radians(r), np.radians(d); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
AS = np.pi / 180 / 3600
def bins(l):
    l = np.nan_to_num(l, nan=-9.0); return np.where((l >= BE[0]) & (l < BE[-1]), np.digitize(l, BE) - 1, -1)

def catalogue():
    """KiDS-bright rows: star masses on the lens list's scale, photometric and real redshifts, masses moved to the real redshift by the luminosity distance"""
    f = os.path.join(C, "cat.npz")
    if os.path.exists(f): return dict(np.load(f))
    L = np.load(os.path.join(N30, "cache", "lens.npz")); B = fits.open(os.path.join(D, "KiDS_DR4_brightsample.fits"))[1].data
    assert np.allclose(B["RAJ2000"], L["ra"]) and np.allclose(B["zphot_ANNz2"], L["z"])
    ra, dec, zp, r = (np.array(L[k], "f8") for k in ("ra", "dec", "z", "rmag")); lm = np.array(L["mbest"] + L["fs8"] + 0.056, "f8"); lm[~np.isfinite(lm)] = -9; n = len(lm)
    tr = cKDTree(uv(ra, dec)); zs = np.full(n, np.nan); src = np.zeros(n, "i1"); zb = np.full(n, np.nan)
    files = sorted(glob.glob(os.path.join(REPO, "_external_data", "sls4_desi_dr1_kidsn_2026_11_20", "*.csv")))
    a = np.concatenate([np.loadtxt(x, delimiter=",", skiprows=1, usecols=(1, 2, 3)) for x in files])
    g = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))[1].data
    fl = np.array(g["Z_ASSIGNED_FLAG"]); k = np.isin(fl, (0, -1)) & (np.array(g["DEC"]) < 5) & (np.array(g["DEC"]) > -6)   # 0 measured by DESI, -1 by SDSS
    for cod, (x, y, z) in ((2, (np.array(g["RA"])[k], np.array(g["DEC"])[k], np.array(g["Z"])[k])), (1, a.T)):      # DESI's own list last: it wins
        s, j = tr.query(uv(x, y), distance_upper_bound=1.0 * AS); ok = np.where(np.isfinite(s))[0]; o = ok[np.argsort(-s[ok])]
        zs[j[o]] = z[o]; src[j[o]] = cod                                                                          # the nearest object is written last
        if cod == 2: zb[j[o]] = z[o]
    both = np.isfinite(zb) & (src == 1)
    print(f"objects: DESI list {len(a):,}, group catalogue flag 0/-1 in the strip {k.sum():,}; rows with a real redshift {np.isfinite(zs).sum():,} (group catalogue only {(src == 2).sum():,}); where both exist, more than 150 km/s apart in {np.mean(abs(zb - zs)[both] * CL > 150):.4f}")
    has = np.isfinite(zs); ls = lm + 2 * np.log10(DLz(np.where(has, np.clip(zs, 0.005, 1), 0.1)) / DLz(np.clip(zp, 0.005, 1))); ls[~has | (lm < 0)] = np.nan
    G = np.zeros(n, "i1"); G[L["row_V8"]] = 1; W = np.zeros(n, "i1"); W[L["row_W"]] = 1; lw = np.full(n, np.nan); lw[L["row_W"]] = L["lm_W"]
    LP = fits.open(os.path.join(D, "KiDS_DR4_brightsample_LePhare.fits"))[1].data
    o = dict(ra=ra, dec=dec, zp=zp, r=r, lm=lm, zs=zs, src=src, ls=ls, V8=G, W=W, lw=lw, masked=np.array(B["masked"], "i4"), Mr=np.array(LP["MAG_ABS_r"], "f8"))
    np.savez(f, **o); return o

def survey_limit(c):
    """star mass above which nine of ten galaxies at a real redshift are brighter than r = 20: 0.9 quantile of mass + 0.4 (r - 20) in slices"""
    z = c["zs"]; e = np.arange(0.03, 0.56, 0.02); m = 0.5 * (e[1:] + e[:-1]); k = np.isfinite(c["ls"]) & (c["r"] > 17.5)
    return m, np.array([np.quantile((c["ls"] + 0.4 * (c["r"] - 20))[k & (z >= a) & (z < b)], 0.9) for a, b in zip(e[:-1], e[1:])])

def company(c, row, dv=500., frac=0.1, rp=3.0):
    """forbidden neighbours SEEN per lens row: real redshift, star mass above frac of the lens, within rp Mpc across and dv km/s"""
    p = np.where(np.isfinite(c["ls"]))[0]; tr = cKDTree(uv(c["ra"][p], c["dec"][p])); X = uv(c["ra"][row], c["dec"][row]); z = c["zs"][row]; th = rp / DAz(z); n = np.zeros(len(row), int)
    for i in range(0, len(row), 4000):
        s = slice(i, i + 4000); l = tr.query_ball_point(X[s], 2 * np.sin(th[s] / 2)); k = np.repeat(np.arange(len(l)), [len(x) for x in l]); j = p[np.concatenate([np.array(x, int) for x in l])]
        ok = (j != row[s][k]) & (abs(c["zs"][j] - z[s][k]) * CL / (1 + z[s][k]) < dv) & (c["ls"][j] > c["ls"][row[s]][k] + np.log10(frac)); n[s] = np.bincount(k[ok], minlength=len(l))
    return n

def patches(ra, dec, k=50, seed=5):
    from scipy.cluster.vq import kmeans2
    X = uv(ra, dec); rng = np.random.default_rng(seed); return kmeans2(X[rng.permutation(len(X))[:20000]], k, iter=60, seed=seed, minit="++")[0]

# ---------- lensing
KS = 4 * np.pi * 6.674e-11 / (2.99792458e8) ** 2 * 3.0857e22 * 1.989e30 / (3.0857e16) ** 2    # 4 pi G/c^2 x 1 Mpc, per (Msun/pc^2)
def sources(which="K1000"): return dict(np.load(os.path.join(N30, "cache", "src.npz") if which == "K1000" else os.path.join(C, "src_leg.npz")))
def kernel(S):
    """lens redshift grid -> inverse critical density per Mpc of lens distance: calibrated n(z) of the tomographic bins, mixed with the weights of the sources behind the cut Z_B > z + 0.2"""
    nz = fits.open(os.path.join(REPO, "reviews", "claude_closure_review_2026_11_29", "rule6", "kids1000_inputs", "xipm_KIDS1000.fits"))["NZ_SOURCE"].data
    zm = np.array(nz["Z_MID"], "f8"); P = np.array([np.array(nz[f"BIN{i}"], "f8") for i in range(1, 6)]); P /= P.sum(1, keepdims=True); zv = S["zv"]; wh = np.bincount(S["zi"], weights=S["w"], minlength=len(zv))
    tb = np.clip(np.searchsorted([0.1, 0.3, 0.5, 0.7, 0.9, 1.2], zv, side="left") - 1, 0, 4); g = np.arange(0.01, 0.7, 0.001); cg = chi(g); b = np.clip(1 - cg[:, None] / chi(zm)[None], 0, None) @ P.T
    W = (zv[None] > g[:, None] + 0.2) * wh[None]; return g, KS * (W * b[:, tb]).sum(1) / np.maximum(W.sum(1), 1e-30)
def perpos(S, ra, dec, z, inj=0.0):
    """[position, ring, 4]: tangential and cross numerator, denominator, noise of the excess surface density (Msun/pc^2), weights w k^2"""
    lib = ctypes.CDLL(os.path.join(C, "pairs.so")); da = DAz(z); g, k = kernel(S); k = np.interp(z, g, k) * da; o = np.zeros((len(z), 15, 4)); p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    zm = np.ascontiguousarray(np.searchsorted(S["zv"], z + 0.2, side="right"), "i4"); A = [np.ascontiguousarray(x, "f8") for x in (ra % 360, dec, da, inj * k)]
    Q = [np.ascontiguousarray(S[q], t) for q, t in (("start", "i8"), ("ra", "f8"), ("dec", "f8"), ("e1", "f4"), ("e2", "f4"), ("w", "f4"), ("zi", "i4"))]
    lib.pairs(ctypes.c_int64(len(z)), p(A[0]), p(A[1]), p(A[2]), p(zm), p(A[3]), p(Q[0]), ctypes.c_double(float(S["SW"])), *map(p, Q[1:]), p(ED), p(o))
    o[:, :, :2] *= k[:, None, None]; o[:, :, 2:] *= (k ** 2)[:, None, None]; return o.astype("f4")
