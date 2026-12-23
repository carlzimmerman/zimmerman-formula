"""LGX1 tools: eRASS1 tiles (0.6 to 2.3 keV) read pixel by pixel, sources found and masked, rings of fixed size in kpc, and the photons that hot gas would send. Camera response, beam and projection are CGL2's (imported, not changed); its emission table is redone for z 0.015 to 0.17. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, math, os, sys; sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(_k, "1")
import numpy as np; np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); Z22 = os.path.dirname(HERE); REPO = os.path.dirname(Z22); XL = os.path.join(REPO, "_external_data", "lgx1")
sys.path.insert(0, os.path.join(Z22, "CGL2_xray_crowded_lonely")); import cgl2_lib as C2
HERE = os.path.dirname(os.path.abspath(__file__)); DA, RG, CM, A0 = C2.DA, C2.RG, C2.CM, C2.A0
RK = np.array([0, 30., 60, 100, 150, 200, 250, 300, 450, 700, 1500]); NR = len(RK) - 1; IN = 7      # kpc; the first seven rings end at 300 kpc, the last one is a galaxy's own surroundings
PIX = 4.0 / 3600; EB4 = np.array([10.6, 10.9, 11.1, 11.3, 11.8]); PV = 11.1
RAW = os.path.join(REPO, "closure_2026_12_09", "RAW13_g13a_raw_cluster_shear", "raw", "erass1_dr1"); T2 = os.path.join(REPO, "_external_data", "cgl2", "tiles")
def folder(q): return [p for p in (os.path.join(RAW, q), os.path.join(T2, q)) if len(glob.glob(p + "/*_022_*.fits.gz")) == 2][0]
class Tile:
    """photons per pixel in two colours (0.6 to 1.0, 1.0 to 2.3 keV), exposure per pixel, sources found in it"""
    def __init__(s, q, mask=True):
        from astropy.io import fits; from astropy.wcs import WCS; p = folder(q); s.q = q
        with fits.open(glob.glob(p + "/*ExposureMap*.gz")[0], memmap=False) as h: s.X = np.array(h[0].data, "f4"); s.w = WCS(h[0].header)
        with fits.open(glob.glob(p + "/*Image*.gz")[0], memmap=False) as h: e = h["EVENTS"].data; x, y = s.w.all_world2pix(np.array(e["RA"], float), np.array(e["DEC"], float), 0); pi = np.array(e["PI"], float); s.listed = int(h[0].data.sum())
        i, j = np.round(y).astype(int), np.round(x).astype(int); ok = (i >= 0) & (j >= 0) & (i < s.X.shape[0]) & (j < s.X.shape[1]); ok[ok] = s.X[i[ok], j[ok]] > 0
        s.C = np.stack([np.histogram2d(i[ok & u], j[ok & u], bins=(s.X.shape[0], s.X.shape[1]), range=((-.5, s.X.shape[0] - .5), (-.5, s.X.shape[1] - .5)))[0] for u in (pi < 1000, pi >= 1000)]).astype("u2"); s.src = s.find() if mask else np.zeros((0, 4))
    def find(s, p0=1e-6):
        """sources: circles of 30 arcsec whose counts have a chance below p0 under the rate 2 to 5 arcmin away. Rows: pixel y, x, counts above background, mask radius in pixels"""
        from scipy.signal import oaconvolve; from scipy.stats import poisson; from scipy.ndimage import maximum_filter
        yy, xx = np.mgrid[-76:77, -76:77]; r = np.hypot(yy, xx) * 4; K = (r <= 30).astype("f4"); A = ((r > 120) & (r < 300)).astype("f4"); N = s.C.sum(0).astype("f4"); cv = lambda a, k: oaconvolve(a, k, mode="same"); M = np.ones_like(N); out = np.zeros((0, 4)); core = K[68:85, 68:85]
        n = np.round(cv(N, core)); ex = cv(s.X, core)
        for it in range(2):
            b = np.maximum(cv(N * M, A), 0) / np.maximum(cv(s.X * M, A), 1.) * ex; b = np.maximum(b, .02); sig = np.where((ex > 5) & (n >= 4), poisson.logsf(n - 1, b), 0.); pk = (sig < np.log(p0)) & (sig == -maximum_filter(-sig, size=23)); y, x = np.nonzero(pk); o = np.argsort(sig[y, x]); keep = []
            for k in o:
                if all((y[k] - y[m]) ** 2 + (x[k] - x[m]) ** 2 > 20 ** 2 for m in keep): keep.append(k)      # one source within 80 arcsec
            y, x = y[keep], x[keep]; S = (n - b)[y, x] / .72; rad = np.where(S < 30, 60., np.where(S < 100, 90., np.where(S < 500, 150., 300.))) / 4; out = np.c_[y, x, S, rad]; M = s.mask(out)
        return out
    def mask(s, src):
        M = np.ones(s.X.shape, "f4")
        for y, x, _, r in src: i0, i1, j0, j1 = max(int(y - r), 0), int(y + r) + 2, max(int(x - r), 0), int(x + r) + 2; yy, xx = np.mgrid[i0:min(i1, M.shape[0]), j0:min(j1, M.shape[1])]; M[i0:i1, j0:j1][np.hypot(yy - y, xx - x) <= r] = 0
        return M
    def rings(s, ra, de, z, own=45., keep=True):
        """per place and ring: counts in two colours, exposure summed over the seen pixels (s pixel), pixels of the whole ring; and the counts of a source found within `own` arcsec of the place (0 if none). Such a source is not masked when keep is set; all others are"""
        x, y = s.w.all_world2pix(ra, de, 0); n = len(x); C, T, NP, S0 = np.zeros((n, NR, 2), "f4"), np.zeros((n, NR), "f4"), np.zeros((n, NR), "f4"), np.zeros(n, "f4"); th = RK[None] / DA(z)[:, None] * 206264.8 / 4      # ring edges in pixels
        far = [np.hypot(s.src[:, 0] - y[k], s.src[:, 1] - x[k]) for k in range(n)] if len(s.src) else [np.zeros(0)] * n
        full = s.mask(s.src); G = dict(f=(s.C, s.X * full)); B = 6; ny = s.X.shape[0] // B; reb = lambda a: a[..., :ny * B, :ny * B].reshape(a.shape[:-2] + (ny, B, ny, B)).sum((-3, -1)); G["c"] = (reb(s.C * (full > 0)).astype("f4"), reb(s.X * full)); Cf = s.C * (full > 0)
        for k in range(n):
            u = np.flatnonzero(far[k] * 4 <= own)
            if len(u): S0[k] = s.src[u, 2].max()
            for lab, lo, hi, sc in (("f", 0, NR - 1, 1), ("c", NR - 1, NR, B)):
                t = th[k] / sc; cy, cx = ((y[k] + .5) / sc - .5, (x[k] + .5) / sc - .5); R = t[hi]; i0, i1, j0, j1 = int(cy - R), int(cy + R) + 2, int(cx - R), int(cx + R) + 2; yy, xx = np.mgrid[i0:i1, j0:j1]; d = np.hypot(yy - cy, xx - cx).ravel(); r = np.searchsorted(t, d, side="right") - 1; g = (r >= lo) & (r < hi); NP[k] += np.bincount(r[g], minlength=NR)[:NR] * sc * sc
                a0, a1, b0, b1 = max(i0, 0), min(i1, G[lab][1].shape[0]), max(j0, 0), min(j1, G[lab][1].shape[1])
                if a1 <= a0 or b1 <= b0: continue
                r = r.reshape(yy.shape)[a0 - i0:a1 - i0, b0 - j0:b1 - j0]; g = (r >= lo) & (r < hi); X = G[lab][1][a0:a1, b0:b1]; Q = (Cf if lab == "f" else G["c"][0])[:, a0:a1, b0:b1]
                if lab == "f" and len(u) and keep:                                      # give back the pixels hidden only by the place's own source
                    oth = np.delete(s.src, u, 0); near = oth[np.hypot(oth[:, 0] - y[k], oth[:, 1] - x[k]) < R + 80]; m = np.ones(X.shape, "f4"); yy2, xx2 = np.mgrid[a0:a1, b0:b1]
                    for sy, sx, _, sr in near: m[np.hypot(yy2 - sy, xx2 - sx) <= sr] = 0
                    X = s.X[a0:a1, b0:b1] * m; Q = s.C[:, a0:a1, b0:b1] * m
                T[k] += np.bincount(r[g], X[g], NR)[:NR]
                for c in (0, 1): C[k, :, c] += np.bincount(r[g], Q[c][g], NR)[:NR]
        return C, T, NP, S0
# ---- photons from gas
_T = os.path.join(XL, "fold_rmf.npz"); ZG = np.geomspace(.015, .17, 16); NHS = (0., 3e20, 6e20); EPL = np.geomspace(.2, 6, 20000); GAMS = (1.4, 1.8, 2.2)
def _fold():
    """counts/s per unit of n_e n_H dV / (4 pi D_M^2 (1 + z)) for continuum and metals, in the whole band and below 1.0 keV as recorded (the camera's own redistribution, as CGL2's addendum A2); the same for power laws, per photon at 1 keV"""
    import io, tarfile; from astropy.io import fits
    with tarfile.open(glob.glob(os.path.join(os.path.dirname(RAW), "erass1_dr1_sourceproducts", "*.tar.xz"))[0]) as t: r = fits.open(io.BytesIO(t.extractfile([m for m in t.getmembers() if m.isfile() and "_020_RMF_" in m.name][0]).read()))
    e = r["EBOUNDS"].data; ch = np.array(e["CHANNEL"]); mid = (np.array(e["E_MIN"]) + np.array(e["E_MAX"])) / 2; m = r["MATRIX"].data; Em = (np.array(m["ENERG_LO"]) + np.array(m["ENERG_HI"])) / 2; PB = np.zeros((2, len(m)))
    for b, (lo, hi) in enumerate(((.6, 2.3), (.6, 1.0))):
        on = np.zeros(ch.max() + 2); on[ch[(mid >= lo) & (mid < hi)]] = 1
        for i, x in enumerate(m):
            k = 0
            for f, n in zip(np.atleast_1d(x["F_CHAN"])[:x["N_GRP"]], np.atleast_1d(x["N_CHAN"])[:x["N_GRP"]]): PB[b, i] += np.dot(np.atleast_1d(x["MATRIX"])[k:k + n], on[f:f + n]); k += n
    A = np.interp(Em, C2.ER, C2.AR); d = np.load(os.path.join(REPO, "_external_data", "exr1r_erass1", "apec_fine_table.npz")); E = np.geomspace(1e-3, 60, 40001); em = np.sqrt(E[1:] * E[:-1]); H, M = d["hhe"], d["met"]; F = np.zeros((2, 2, len(NHS), len(ZG), len(d["kT"]))); PL = np.zeros((len(NHS), len(GAMS), 2))
    for a, nh in enumerate(NHS):
        ab = lambda o: np.exp(-nh * 2e-22 * np.maximum(o, .1) ** (-8 / 3))
        for c in (0, 1):
            for b, z in enumerate(ZG): o = em / (1 + z); s = np.interp(o, Em, A * PB[c], 0, 0) * ab(o); F[c, 0, a, b], F[c, 1, a, b] = H @ s, M @ s
            for g, G_ in enumerate(GAMS): PL[a, g, c] = np.trapz(EPL ** -G_ * ab(EPL) * np.interp(EPL, Em, A * PB[c], 0, 0), EPL)
    np.savez(_T, F=F, kT=d["kT"], PL=PL)
if not os.path.exists(_T): _fold()
_F = np.load(_T); FOLD, LKT, PLF = _F["F"], np.log(_F["kT"]), _F["PL"]
def eps(kT, Z, z, nh=3e20, band=0):
    a = NHS.index(nh); lz = np.log(ZG); j = int(np.clip(np.searchsorted(lz, np.log(z)) - 1, 0, len(ZG) - 2)); t = (np.log(z) - lz[j]) / (lz[j + 1] - lz[j]); T = (1 - t) * FOLD[band, :, a, j] + t * FOLD[band, :, a, j + 1]; x = np.log(np.maximum(kT, 1e-3)); return np.where(np.asarray(kT) > 1e-3, np.interp(x, LKT, T[0]) + Z * np.interp(x, LKT, T[1]), 0)
ZN = np.geomspace(.02, .165, 14); _P = {}
BK = 1.12                                                                     # width of the beam over CGL2's, from bright sources in these tiles (KA5)
def beamscale(k): C2._pw[:] = np.diff(np.r_[0, 1 - 1 / np.sqrt(1 + (np.sqrt(C2._pr[1:] * C2._pr[:-1]) / (8.66 * k)) ** 2), 1.]); C2._KA.clear(); _P.clear()
def setbeam(k): global BK; BK = k; beamscale(k)
setbeam(BK)
def ringseen(z):
    """[ring, radius]: counts in each ring to 700 kpc per unit emission at each radius"""
    k = round(float(z), 6); f = os.path.join(XL, f"seen_{BK:g}.npz")
    if not _P and os.path.exists(f): q = np.load(f); _P.update({round(float(a), 6): b for a, b in zip(q["z"], q["R"])})
    if k not in _P and k in {round(float(a), 6) for a in ZN}:
        for a in ZN: _P[round(float(a), 6)] = np.diff(np.r_[np.zeros((1, len(RG))), np.array([C2.seen(a, b) for b in RK[1:-1]])], axis=0)
        np.savez(f, z=ZN, R=np.array([_P[round(float(a), 6)] for a in ZN]))
    if k not in _P: c = np.array([C2.seen(z, a) for a in RK[1:-1]]); _P[k] = np.diff(np.r_[np.zeros((1, len(RG))), c], axis=0)
    return _P[k]
def point(z):
    """share of a central point's light in each ring to 700 kpc"""
    t = RK[1:-1] / DA(z) * 206264.8; return np.diff(np.r_[0, 1 - 1 / np.sqrt(1 + (t / (8.66 * BK)) ** 2)])
def shapeg(beta=.37, rc=10., edge=300., inside=250.):
    """n_e n_H of gas of one solar mass inside 250 kpc, density as a beta model cut at the edge"""
    s = (1 + (RG / rc) ** 2) ** (-1.5 * beta) * (RG <= edge); dm = 4 * np.pi * RG ** 2 * s; m = np.r_[0, np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(RG))]; rho = s / np.interp(inside, RG, m) * 1.98847e33 / CM ** 3; ne = rho / (1.17 * C2.MPG); return ne * ne / 1.2
def gastab(kT0=.25, Tm=.5, Z=.3, nh=3e20, beta=.37, rc=10., edge=300., band=0, mlist=None):
    """counts per second and ring for gas of ONE star mass inside 250 kpc: [log star mass, z, ring to 700 kpc]. One temperature, kT0 at log star mass 11.1, growing as mass^Tm. Light goes as gas squared"""
    e2 = shapeg(beta, rc, edge); ml = MN if mlist is None else mlist; return np.array([[ringseen(z) @ e2 * 10 ** (2 * m) * float(eps(np.array([kT0 * 10 ** (Tm * (m - PV))]), Z, z, nh, band)[0]) for z in ZN] for m in ml])
MN = np.array([10.6, 10.8, 11.0, 11.2, 11.4, 11.6, 11.8])
def lawtab(foot, f=1., stars=2.15, Z=.3, nh=3e20, beta=.37, rc=10., edge=300., band=0):
    """the same with the temperature gas has when it is held up by its own pressure in the law's field of `stars` star masses at the centre and f of gas; divided by f squared"""
    out = np.zeros((len(MN), len(ZN), NR - 1)); fc = 0.
    for i, m in enumerate(MN):
        Pe, mg, g, rho = C2.C1.gas(f / stars, stars * 10 ** m, 0., A0[foot], edge, beta, rc); rh = rho * 1e-3; ne = rh / (1.17 * C2.MPG); kT = np.where(rh > 0, Pe * 10 / np.maximum(ne, 1e-30) / 1.602177e-9, 0)
        for j, z in enumerate(ZN): out[i, j] = ringseen(z) @ (ne * ne / 1.2 * eps(kT, Z, z, nh, band)) / f ** 2
    return out
def look(T, lm, z):
    """[host, ring] from a table on (MN, ZN): linear in log mass and log z, log in counts"""
    m = np.clip(lm, MN[0], MN[-1]); j = np.clip(np.searchsorted(MN, m) - 1, 0, len(MN) - 2); a = ((m - MN[j]) / (MN[j + 1] - MN[j]))[:, None]; LZ = np.log(ZN); lz = np.log(np.clip(z, ZN[0], ZN[-1])); k = np.clip(np.searchsorted(LZ, lz) - 1, 0, len(ZN) - 2); b = ((lz - LZ[k]) / (LZ[k + 1] - LZ[k]))[:, None]; L = np.log(np.maximum(T, 1e-300)); return np.exp((1 - a) * (1 - b) * L[j, k] + a * (1 - b) * L[j + 1, k] + (1 - a) * b * L[j, k + 1] + a * b * L[j + 1, k + 1])
PTAB = np.array([point(z) for z in ZN])
def lightpoint(z, gam=1.8, nh=3e20, band=0):
    """counts per second of a central point of 1 erg/s in 0.5 to 2 keV (rest frame), power law of photon index gam"""
    u = (EPL > .5) & (EPL < 2.); dl = DA(z) * (1 + z) ** 2 * CM; return PLF[NHS.index(nh), GAMS.index(gam), band] / (np.trapz((EPL ** (1 - gam))[u], EPL[u]) * 1.602177e-9) * (1 + z) ** (2 - gam) / (4 * np.pi * dl ** 2)
