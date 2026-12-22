"""NWT32 shared parts: distances, k(z_l), sources in cells, patches, the call of pairs.c. Own code; nothing imported from NWT30 or RAW11.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, ctypes, subprocess, glob
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np; np.seterr(all="ignore")          # the matmul of this machine raises false flags; results are checked for finiteness
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); DD = os.path.join(REPO, "real_research", "data", "lensing_rar"); C = os.path.join(HERE, "cache")
EDGE = 0.03 * 100 ** (np.arange(16) / 15.0); RC = np.sqrt(EDGE[1:] * EDGE[:-1]); NR, NB, NQ = 15, 5, 13; CK = 299792.458; D2R = np.pi / 180
Q = dict(w=0, w2=1, n=2, T1=3, T2=4, t=5, x=6, ct=7, cx=8, rt=9, rx=10, pt=11, px=12)
LB = np.array([8.5, 10.3, 10.6, 10.8, 11.0]); MB = np.array([-0.009, -0.011, -0.015, 0.002, 0.007])
FOURPIG_C2 = 4 * np.pi * 6.67430e-11 / 299792458.0 ** 2 * 1.98841e30 / 3.0856775814913673e16      # (Msun/pc^2)^-1 per pc
class Out:
    def __init__(s, name): s.name = name; s.L = []
    def __call__(s, *a): t = " ".join(map(str, a)); print(t, flush=True); s.L.append(t)
    def save(s): open(os.path.join(HERE, s.name + ".out"), "w").write("\n".join(s.L) + "\n")
def chi_of(om):
    z = np.linspace(0, 6, 60001); f = 1 / np.sqrt(om * (1 + z) ** 3 + 1 - om); c = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))]) * CK / 70.0
    return lambda q: np.interp(q, z, c)
def nz():
    from astropy.io import fits
    d = fits.open(os.path.join(REPO, "reviews", "claude_closure_review_2026_11_29", "rule6", "kids1000_inputs", "xipm_KIDS1000.fits"))["NZ_SOURCE"].data
    lo, hi = np.array(d["Z_LOW"], float), np.array(d["Z_HIGH"], float); return lo, hi, np.array([np.array(d[f"BIN{i+1}"], float) / np.sum(d[f"BIN{i+1}"]) for i in range(5)])
def k_table(zb, w, om=0.2793, point=False, dz=0.2, sub=10):
    """k(z_l) in pc^2/Msun on a grid of z_l; mix of the SOM n(z) of the sources behind the cut, or the point Z_B."""
    zl = np.linspace(0.05, 0.55, 251); chi = chi_of(om); h = np.bincount(np.round(zb * 1e3).astype(int), weights=w, minlength=2100).astype(float); zz = np.arange(len(h)) / 1e3; tb = tomo(zz)
    lo, hi, n = nz(); zs = (lo[:, None] + (hi - lo)[:, None] * (np.arange(sub) + 0.5) / sub).ravel(); n = np.repeat(n / sub, sub, 1); K = np.zeros(len(zl))
    for i, z in enumerate(zl):
        cl = chi(z); good = (zz > z + dz) & (h > 0)
        if point: v = np.sum(h[good] * (1 - cl / chi(zz[good]))) / h[good].sum()
        else: W = np.bincount(tb[good], h[good], 5); beta = np.where(zs > z, 1 - cl / np.maximum(chi(zs), 1e-9), 0); v = float(W @ (n @ beta)) / W.sum()
        K[i] = FOURPIG_C2 * cl / (1 + z) * 1e6 * v
    return lambda q: np.interp(q, zl, K)
def tomo(z): return np.clip(np.searchsorted(np.array([0.3, 0.5, 0.7, 0.9]) + 1e-6, z, side="left"), 0, 4)      # Z_B bins (0.1,0.3], (0.3,0.5], ...
def shift(ra): return (np.asarray(ra, float) + 60.0) % 360.0
def unit(ra, dec): r, d = np.radians(ra), np.radians(dec); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
class Src:
    """catalogue cat = D or L in cells of 0.1 deg; e columns: raw, mean off per pointing and bin, rotated, PSF"""
    def __init__(s, cat, scale=1.0, s2=1.0, seed=32, light=False):
        f = os.path.join(C, f"src_{cat}.npz"); z = np.load(f); zb = z["zb"]; keep = (zb <= 1200) & (z["w"] > 0); H = 0.1 * D2R
        ra = shift(z["ra"][keep] / 1e7) * D2R; dec = z["dec"][keep] / 1e7 * D2R; s.dec0 = dec.min() - 1e-6; s.ra0 = 0.0; s.h = H; row = ((dec - s.dec0) / H).astype(int); s.nrow = int(row.max()) + 1
        mid = s.dec0 + (np.arange(s.nrow) + 0.5) * H; s.wrow = H / np.cos(mid); s.ncol = np.ceil(2 * np.pi / s.wrow).astype("i4"); s.rowoff = np.concatenate([[0], np.cumsum(s.ncol)[:-1]]).astype("i8")
        cid = s.rowoff[row] + (ra / s.wrow[row]).astype(int); del row; o = np.argsort(cid, kind="stable"); tot = int(s.ncol.sum()); s.cell = np.concatenate([[0], np.cumsum(np.bincount(cid, minlength=tot))]).astype("i8"); del cid
        s.ra = ra[o]; s.dec = dec[o]; del ra, dec; s.cd = np.cos(s.dec).astype("f4"); s.w = z["w"][keep][o]; s.zb = (zb[keep][o] / 1e3).astype("f4"); s.tb = tomo(s.zb).astype("u1"); s.n = len(o); s.tname = z["tname"]
        if light: return
        s.tile = z["tile"][keep][o]; e = z["e"][keep][o] * np.float32(scale); e[:, 1] *= np.float32(s2); s.e = np.zeros((s.n, 8), "f4"); s.e[:, :2] = e
        g = s.tile.astype(int) * 5 + s.tb; W = np.bincount(g, s.w); 
        for a in (0, 1): m = np.bincount(g, s.w * e[:, a]) / np.maximum(W, 1e-30); s.e[:, 2 + a] = e[:, a] - m[g]
        f = np.random.default_rng(seed).uniform(0, 2 * np.pi, s.n); s.e[:, 4] = e[:, 0] * np.cos(f) - e[:, 1] * np.sin(f); s.e[:, 5] = e[:, 0] * np.sin(f) + e[:, 1] * np.cos(f); del f
        p = z["psf"][keep][o]; s.e[:, 6] = p[:, 0] / 1e5; s.e[:, 7] = p[:, 1] / 1e5 * s2
class SrcMap:
    """Legacy, mapped from disk (nwt32_compact.py)"""
    def __init__(s):
        D_ = os.path.join(C, "L"); m = np.load(os.path.join(D_, "meta.npz")); s.ra0 = 0.0; s.dec0, s.h, s.nrow, s.n = float(m["dec0"]), float(m["h"]), int(m["nrow"]), int(m["n"]); s.wrow, s.ncol, s.rowoff, s.cell = m["wrow"], m["ncol"], m["rowoff"], m["cell"]
        for k in ("ra", "dec", "cd", "w", "zb", "tb", "e"): setattr(s, k, np.load(os.path.join(D_, k + ".npy"), mmap_mode="r"))
def lib():
    so = os.path.join(C, "pairs.so"); src = os.path.join(HERE, "pairs.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-fPIC", "-o", so + str(os.getpid()), src, "-lm"], check=True); os.replace(so + str(os.getpid()), so)
    return ctypes.CDLL(so)
def _a(x, t): x = np.ascontiguousarray(x, t); return x, x.ctypes.data_as(ctypes.c_void_p)
def grid(s): return [ctypes.c_double(s.ra0), ctypes.c_double(s.dec0), ctypes.c_double(s.h), ctypes.c_int(s.nrow)]
def stack(s, ra, dec, z, kf, schemes, om=0.2793, dz=0.2, per_point=False):
    """schemes: list of integer group arrays (negative = not used). Returns a list of arrays [group, ring, Z_B bin, NQ] and the per-point outer sums"""
    n = len(ra); th = (1 + z) / chi_of(om)(z); ng = [int(g.max()) + 1 if n else 0 for g in schemes]; off = np.concatenate([[0], np.cumsum(ng)]).astype("i8"); acc = np.zeros((off[-1], NR, NB, NQ)); pp = np.zeros((n, 6), "f4") if per_point else None
    H = [_a(shift(ra) * D2R, "f8"), _a(np.asarray(dec) * D2R, "f8"), _a(z + dz + 1e-6, "f4"), _a(th, "f8"), _a(kf(z), "f8")]; g = _a(np.array(schemes), "i4"); o = _a(off, "i8"); ac = acc.ctypes.data_as(ctypes.c_void_p)
    S = [_a(getattr(s, q), t) for q, t in (("ra", "f8"), ("dec", "f8"), ("cd", "f4"), ("e", "f4"), ("w", "f4"), ("zb", "f4"), ("tb", "u1"))]; G = [_a(getattr(s, q), t) for q, t in (("wrow", "f8"), ("ncol", "i4"), ("rowoff", "i8"), ("cell", "i8"))]; ed = _a(EDGE, "f8")
    lib().run(ctypes.c_long(n), *[q[1] for q in H], ctypes.c_int(len(schemes)), g[1], o[1], ac, *[q[1] for q in S], *grid(s), *[q[1] for q in G], ed[1], pp.ctypes.data_as(ctypes.c_void_p) if per_point else None, ctypes.c_int(s.e.shape[1] // 2))
    return [acc[off[i]:off[i + 1]] for i in range(len(ng))], pp
def count(s, ra, dec, z, rin, rout, om=0.2793):
    n = len(ra); th = (1 + z) / chi_of(om)(z); H = [_a(shift(ra) * D2R, "f8"), _a(np.asarray(dec) * D2R, "f8"), _a(th, "f8")]; S = [_a(getattr(s, q), t) for q, t in (("ra", "f8"), ("dec", "f8"), ("cd", "f4"))]; G = [_a(getattr(s, q), t) for q, t in (("wrow", "f8"), ("ncol", "i4"), ("rowoff", "i8"), ("cell", "i8"))]; out = np.zeros(n, "i4")
    lib().count(ctypes.c_long(n), *[q[1] for q in H], ctypes.c_double(rin), ctypes.c_double(rout), *[q[1] for q in S], *grid(s), *[q[1] for q in G], out.ctypes.data_as(ctypes.c_void_p)); return out
def paint(s, ra, dec, z, kf, amp, rmax, om=0.2793, dz=0.2):
    n = len(ra); th = (1 + z) / chi_of(om)(z); H = [_a(shift(ra) * D2R, "f8"), _a(np.asarray(dec) * D2R, "f8"), _a(z + dz + 1e-6, "f4"), _a(th, "f8"), _a(kf(z), "f8")]; S = [_a(getattr(s, q), t) for q, t in (("ra", "f8"), ("dec", "f8"), ("cd", "f4"))]; G = [_a(getattr(s, q), t) for q, t in (("wrow", "f8"), ("ncol", "i4"), ("rowoff", "i8"), ("cell", "i8"))]; zb = _a(s.zb, "f4")
    lib().paint(ctypes.c_long(n), *[q[1] for q in H], ctypes.c_double(amp), ctypes.c_double(rmax), *[q[1] for q in S], s.e.ctypes.data_as(ctypes.c_void_p), zb[1], *grid(s), *[q[1] for q in G])
def jack(num, den):
    """num, den: [patch, ...]; ratio of sums, delete-one errors, replicates"""
    N, Dn = num.sum(0), den.sum(0)
    with np.errstate(divide="ignore", invalid="ignore"): r = N / Dn; L = (N - num) / (Dn - den)
    n = len(num); d = L - L.mean(0); return r, np.sqrt((n - 1) / n * (d ** 2).sum(0)), L
def jcov(L): n = len(L); d = (L - L.mean(0)).reshape(n, -1); return (n - 1) / n * d.T @ d
def published():
    B = os.path.join(DD, "brouwer2021_rar"); T = [np.loadtxt(os.path.join(B, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt")) for i in (1, 2, 3, 4)]
    c = np.loadtxt(os.path.join(B, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")); raw = c[:, 4].reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60); bb = c[:, 6].reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60)
    T = np.array(T); return dict(R=T[:, :, 0], d=T[:, :, 1] / T[:, :, 4], x=T[:, :, 2] / T[:, :, 4], err=T[:, :, 3] / T[:, :, 4], wk2=T[:, :, 6], cov=raw / bb)
