"""KWH2B common parts: own lens rule, sources, loop, random points. Constants copied from WFI7 (wfi7_new.py) and CLF5. Prints nothing.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; cold dark energy."""
import os, sys, math, json, time, ctypes as ct, subprocess
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); EXT = os.path.join(os.path.dirname(UP), "_external_data"); BIG = os.path.join(EXT, "kwh2b")
END = "KWH2B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
FT = ("canonical", "alt"); BE = (10.3, 10.7, 11.0, 11.2, 11.5); NB = 4; C = 299792.458; NRD, NPT = 40, 200
ED = np.r_[60., np.geomspace(60, 100, 4)[1:], np.geomspace(100, 160, 4)[1:], np.geomspace(160, 250, 4)[1:], 400., 630., 1000.]; NR = 12; NV = 11
# WFI7: response per bin and cap, shear bias, mean redshifts, published shapes of n(z)
RESP = dict(n=(.836, .771, .741, .621), s=(.844, .778, .748, .626)); MBIAS = (-.00923, -.01895, -.04004, -.03733); ZM = np.array([.3304, .5079, .7177, .9106])
NZF = os.path.join(os.path.dirname(os.path.dirname(UP)), "_external_data", "desi_dr1_lensing", "extracted", "covariances", "pzwei_sources_desy3_tom{}_zmax3.dat")
PREF = 4 * np.pi * 6.674e-11 / 2.998e8 ** 2 * 3.0857e22 * 1.989e30 / (3.0857e16) ** 2      # times D_A [Mpc] x (1 - D_l/D_s): one over the critical density, pc^2/Msun
R0 = 95.
def con(r): return R0 + (np.asarray(r) - R0) % 360
def uv(r, d): r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def P_(a): return None if a is None else a.ctypes.data_as(ct.c_void_p)
D_, I_ = ct.c_double, ct.c_long
def _lib():
    so = os.path.join(BIG, "kwh2b_loop.so"); t = so + f".{os.getpid()}"; subprocess.run(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, os.path.join(HERE, "kwh2b_loop.c"), "-lm"], check=True); os.replace(t, so); return ct.CDLL(so)
LB_ = _lib(); LB_.dcom.restype = D_; LB_.dcom.argtypes = [D_]
_zt = np.linspace(0, 3.5, 3501); _dt = np.array([LB_.dcom(float(v)) for v in _zt])
def DC(z): return np.interp(z, _zt, _dt)
def catalogue():
    from astropy.io import fits
    d = fits.open(os.path.join(EXT, "mss1", "shadow", "repo", "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; c = {k: np.array(d[n]).astype(float) for k, n in dict(ra="RA", de="DEC", z="Z", lm="LOGMSTAR", fl="Z_ASSIGNED_FLAG", ap="APP_MAG_R").items()}
    e = fits.open(os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; assert np.array_equal(np.array(e["RA"]), np.array(d["RA"])); c["q"] = np.array(e["QUIESCENT"]).astype(float)      # star masses: the copy CLF5 read; colour: the repaired label (used in the repair for extra sources only)
    c["ms"] = (c["fl"] == 0) | (c["fl"] == -1); return c
def kidssky(ra, de):
    S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; i, j = np.floor((ra - 120) / .1).astype(int), np.floor((de + 7) / .1).astype(int); g = (i >= 0) & (i < H.shape[0]) & (j >= 0) & (j < H.shape[1]); g[g] = H[i[g], j[g]]; return g
def candidates(c, sky): return np.flatnonzero(sky & c["ms"] & (c["z"] > .05) & (c["z"] < .25) & (c["ap"] < 18.5) & (c["lm"] >= BE[0]) & (c["lm"] < BE[4]))
def lonely(c, h):
    """star mass (dex over the host's) of the largest measured galaxy within 1 Mpc and 1,500 km/s; magnitudes by which the brightest unread target within 300 kpc is fainter than the host"""
    lo, hi = c["de"][h].min() - 1.5, c["de"][h].max() + 1.5; near = (c["de"] > lo) & (c["de"] < hi); a, b = np.flatnonzero(near & c["ms"] & (c["z"] > .03) & (c["z"] < .27)), np.flatnonzero(near & ~c["ms"])
    u = uv(c["ra"][h], c["de"][h]); da = DC(c["z"][h]) * (C / 299800.) / (1 + c["z"][h]); big, dim = np.full(len(h), -9.), np.full(len(h), 99.); TA, TB = cKDTree(uv(c["ra"][a], c["de"][a])), cKDTree(uv(c["ra"][b], c["de"][b]))
    for i, k in enumerate(h):
        n = a[np.array(TA.query_ball_point(u[i], 1 / da[i]), int)]; n = n[n != k]; n = n[np.abs(c["z"][n] - c["z"][k]) * C / (1 + c["z"][k]) < 1500]
        if len(n): big[i] = c["lm"][n].max() - c["lm"][k]
        n = b[np.array(TB.query_ball_point(u[i], .3 / da[i]), int)]
        if len(n): dim[i] = c["ap"][n].min() - c["ap"][k]
    return big, dim
def allround(c, h):
    """DESI targets in each of eight directions within 0.25 degrees"""
    T = cKDTree(uv(c["ra"], c["de"])); u = uv(c["ra"][h], c["de"][h]); ok = np.zeros(len(h), bool); r = 2 * np.sin(np.radians(.25) / 2)
    for i, k in enumerate(h):
        n = np.array(T.query_ball_point(u[i], r), int); n = n[n != k]; x = ((c["ra"][n] - c["ra"][k] + 180) % 360 - 180) * np.cos(np.radians(c["de"][k])); y = c["de"][n] - c["de"][k]; ok[i] = len(np.unique(np.floor(np.arctan2(y, x) / (np.pi / 4)).astype(int) % 8)) == 8
    return ok
def ints(x):
    x = np.array(x)
    if x.dtype.kind != "i": x = np.rint(x * np.array([1e5, 1e5, 1e4, 1e4, 100, 1]))
    return np.ascontiguousarray(x, np.int32)
class Decade:
    """sources of the blocks that touch SUP1's cells: per distance bin sorted into cells; mask of the usable sky"""
    def __init__(s):
        need = np.zeros(49152, bool); need[np.load(os.path.join(EXT, "sup1", "need.npy"))] = True; use = []
        for q in open(os.path.join(EXT, "kwh2", "all_blocks_at_freeze.txt")).read().split():
            a, b = (int(v) for v in q[:-4].split("_"))
            if need[a:b + 1].any(): use.append((a, b, q))
        use.sort(); assert all(x[1] < y[0] for x, y in zip(use[:-1], use[1:])), "blocks overlap"
        s.nblock = len(use); F = [np.load(os.path.join(EXT, "sup2", "raw", q[2]), mmap_mode="r") for q in use]; s.kinds = sorted({str(x.dtype) for x in F}); sg = float(open(os.path.join(EXT, "wfi7", "sign.txt")).read()); lo, hi = 9e9, -9e9
        for x in F: y = ints(x); lo, hi = min(lo, y[:, 1].min() / 1e5), max(hi, y[:, 1].max() / 1e5)
        s.d0 = math.floor(lo) - .2; s.ny = int(math.ceil((hi - s.d0) / .1)) + 2; s.nx = 3601; cnt = np.zeros((4, s.nx * s.ny), np.int64)
        for x in F:
            y = ints(x)
            for b in range(4): LB_.count(I_(len(y)), P_(y), b + 1, D_(R0), D_(s.d0), I_(s.nx), I_(s.ny), P_(cnt[b]))
        s.st = [np.r_[0, np.cumsum(cnt[b])].astype(np.int64) for b in range(4)]; s.S = []
        for b in range(4): n = int(s.st[b][-1]); s.S.append((np.empty(n), np.empty(n), np.empty(n, "f4"), np.empty(n, "f4"), np.empty(n, "f4")))
        pos = [t[:-1].copy() for t in s.st]; rs = [np.array([RESP["n"][b], RESP["s"][b]]) * (1 + MBIAS[b]) for b in range(4)]
        for x in F:
            y = ints(x)
            for b in range(4): LB_.place(I_(len(y)), P_(y), b + 1, D_(R0), D_(s.d0), I_(s.nx), I_(s.ny), P_(pos[b]), *[P_(v) for v in s.S[b]], P_(rs[b]), D_(sg))
        s.n = sum(int(t[-1]) for t in s.st); assert s.n == sum(len(x) for x in F)
        H = cnt.sum(0).reshape(s.ny, s.nx).T; dec = s.d0 + (np.arange(s.ny) + .5) * .1; cd = np.cos(np.radians(dec)); dn = H / cd; s.M = dn > np.median(dn[H > 20]) / 4; r, e = np.meshgrid((R0 + (np.arange(s.nx) + .5) * .1) % 360, dec, indexing="ij"); s.M &= ~kidssky(r, e); s.area = float((s.M * cd).sum() * .01); s.F = np.zeros((s.nx * 5, s.ny * 5), bool)
        for b in range(4): s.F[((s.S[b][0] - R0) / .02).astype(int), ((s.S[b][1] - s.d0) / .02).astype(int)] = True
    def on(s, ra, de):
        i, j = np.floor((con(ra) - R0) / .1).astype(int), np.floor((np.asarray(de) - s.d0) / .1).astype(int); g = (j >= 0) & (j < s.ny); g[g] = s.M[i[g], j[g]]; return g
    def sums(s, ra, de, z, plant=None): return np.array([pairs(s.st[b], s.nx, s.ny, R0, s.d0, *s.S[b], None, con(ra), de, z, 0., plant) for b in range(4)])
def pairs(st, nx, ny, r0, d0, ra, de, e1, e2, w, zs, lr, ld, lz, dz=.2, plant=None):
    """[lens, 5 sums, ring]; plant: (ln of first radius in kpc, step, table [lens, radius])"""
    lr, ld, lz = (np.ascontiguousarray(v, "f8") for v in (lr, ld, lz)); o = np.zeros((len(lz), 5, NR)); T = None if plant is None else np.ascontiguousarray(plant[2], "f8"); ed = np.ascontiguousarray(ED)
    LB_.pairs(I_(0), I_(len(lz)), P_(lr), P_(ld), P_(lz), P_(st), I_(nx), I_(ny), D_(r0), D_(d0), P_(ra), P_(de), P_(e1), P_(e2), P_(w), P_(zs), D_(dz), D_(PREF), P_(ed), NR, P_(T), 1 if T is None else T.shape[1], D_(0. if plant is None else plant[0]), D_(1. if plant is None else plant[1]), P_(o)); return o
def bend(z):
    """one over the critical density per distance bin and lens, averaged over the redshifts inside the bin (WFI7: DES Y3's published distributions stretched to DECADE's means)"""
    g = np.linspace(.0025, 2.9975, 600); o = []; s = DC(g); l = DC(z)
    for b in range(4): a = np.loadtxt(NZF.format(b + 1), skiprows=1); m = (a[:, 0] * a[:, 1]).sum() / a[:, 1].sum(); p = np.interp(g * m / ZM[b], a[:, 0], a[:, 1], 0, 0); p /= p.sum(); o.append(PREF * l / (1 + z) * (np.maximum(1 - l[:, None] / s, 0) @ p))
    return np.array(o)
