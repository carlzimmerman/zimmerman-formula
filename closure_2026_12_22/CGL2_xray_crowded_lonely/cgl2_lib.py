"""CGL2: X-ray photons (0.6 to 2.3 keV, eRASS1) that hot gas held up in the law's own field would send, and reading tiles. Gas model from CGL1 (cgl1_lib.gas). Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import glob, io, json, math, os, sys, tarfile; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
import numpy as np; np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "CGL1_gas_crowded_lonely")); import cgl1_lib as C1
A0, DA, RG = C1.A0, C1.DA, C1.RG; W2 = os.path.join(REPO, "_external_data", "cgl2"); RAW = os.path.join(REPO, "closure_2026_12_09", "RAW13_g13a_raw_cluster_shear", "raw"); CM = 3.0857e21; MSG = 1.98847e33; MPG = 1.67262e-24
def _resp():
    """effective area of all cameras (cm2) and the chance that a photon of energy E is recorded between 0.6 and 2.3 keV"""
    from astropy.io import fits
    with tarfile.open(glob.glob(os.path.join(RAW, "erass1_dr1_sourceproducts", "*.tar.xz"))[0]) as t:
        g = lambda s: fits.open(io.BytesIO(t.extractfile([m for m in t.getmembers() if m.isfile() and s in m.name][0]).read()))
        a = g("_020_ARF_"); d = a["SPECRESP"].data; lo, hi, ar = (np.array(d[k], float) for k in ("ENERG_LO", "ENERG_HI", "SPECRESP")); p = np.ones(len(lo)); src = "none"
        try:
            r = g("_020_RMF_"); e = r["EBOUNDS"].data; ch = np.array(e["CHANNEL"]); ok = (np.array(e["E_MIN"]) >= .6 - 1e-3) & (np.array(e["E_MAX"]) <= 2.3 + 1e-3); m = r["MATRIX"].data; q = np.zeros(len(m)); on = np.zeros(ch.max() + 2); on[ch[ok]] = 1
            for i, x in enumerate(m):
                k = 0
                for f, n in zip(np.atleast_1d(x["F_CHAN"])[:x["N_GRP"]], np.atleast_1d(x["N_CHAN"])[:x["N_GRP"]]): q[i] += np.dot(np.atleast_1d(x["MATRIX"])[k:k + n], on[f:f + n]); k += n
            p = np.interp((lo + hi) / 2, (np.array(m["ENERG_LO"]) + np.array(m["ENERG_HI"])) / 2, q); src = "RMF"
        except IndexError: mid = (lo + hi) / 2; p = ((mid > .6) & (mid < 2.3)).astype(float); src = "sharp band"
    return (lo + hi) / 2, ar, p, src
_c = os.path.join(W2, "resp.npz")
if not os.path.exists(_c): _r = _resp(); np.savez(_c, E=_r[0], A=_r[1], P=_r[2], src=_r[3])
_R = np.load(_c); ER, AR, PR = _R["E"], _R["A"], _R["P"]; _w = ER ** -1.7 * np.gradient(ER) * ((ER > .6) & (ER < 2.3)); AR = AR * 1237. / (np.sum(AR * _w) / np.sum(_w))      # the shape; its size is set next (DEPARTURES D1: 1237 is the average over the field, not the on-axis area, and the exposure map already carries the loss off axis)
_e = np.geomspace(.1, 6, 40000); _s = _e ** -2. * np.exp(-3e20 * 2e-22 * _e ** (-8 / 3)); _f = (_e >= .2) & (_e <= 5); AREA = 5.253e11 / (np.trapz(_s * np.interp(_e, ER, AR) * np.interp(_e, ER, PR, 0, 0), _e) / np.trapz((_s * _e * 1.602177e-9)[_f], _e[_f])); AR = AR * AREA      # the survey's own conversion for this band (Merloni et al. 2024, Table 3)
_T = os.path.join(W2, "fold_d1.npz"); ZG = np.linspace(.08, .52, 23); NHS = (0., 3e20, 6e20)
if not os.path.exists(_T):
    _d = np.load(os.path.join(REPO, "_external_data", "exr1r_erass1", "apec_fine_table.npz")); _E = np.geomspace(1e-3, 60, 40001); _m = np.sqrt(_E[1:] * _E[:-1]); H, M = _d["hhe"], _d["met"]; F = np.zeros((2, len(NHS), len(ZG), len(_d["kT"])))
    for a, nh in enumerate(NHS):
        for b, zz in enumerate(ZG): o = _m / (1 + zz); s = np.interp(o, ER, AR * PR, 0, 0) * np.exp(-nh * 2e-22 * np.maximum(o, .1) ** (-8 / 3)); F[0, a, b], F[1, a, b] = H @ s, M @ s
    np.savez(_T, F=F, kT=_d["kT"])
_F = np.load(_T); FOLD, LKT = _F["F"], np.log(_F["kT"])
def eps(kT, Z, z, nh=3e20):
    """counts/s for one unit of n_e n_H dV / (4 pi D_M^2 (1 + z)), cm3 cm2 / s"""
    a = NHS.index(nh); j = np.clip(np.searchsorted(ZG, z) - 1, 0, len(ZG) - 2); t = (z - ZG[j]) / (ZG[j + 1] - ZG[j]); T = (1 - t) * FOLD[:, a, j] + t * FOLD[:, a, j + 1]; x = np.log(np.maximum(kT, 1e-3)); return np.where(kT > 1e-3, np.interp(x, LKT, T[0]) + Z * np.interp(x, LKT, T[1]), 0)
EEF = lambda r: 1 - 1 / np.sqrt(1 + (r / 8.66) ** 2)                                                                                # survey-average beam, arcsec: half of the light inside 15"
_ph = (np.arange(72) + .5) * np.pi / 72; _pr = np.geomspace(.5, 600, 260); _pw = np.diff(np.r_[0, EEF(np.sqrt(_pr[1:] * _pr[:-1])), 1.])
def inap(th, ta):
    """share of the light sent from angle th (arcsec) that lands inside ta"""
    d = np.sqrt(th[:, None, None] ** 2 + _pr[None, :, None] ** 2 + 2 * th[:, None, None] * _pr[None, :, None] * np.cos(_ph)); return ((d < ta).mean(2) * _pw[None]).sum(1)
_x = np.r_[0., np.geomspace(2, 1500, 90)]; _l = np.r_[0, np.geomspace(1, 1600, 400)]; _wl = np.gradient(_l); _wl[0] = .5; _P2 = np.zeros((len(_x), len(RG)))
for _i, _v in enumerate(_x): _d3 = np.hypot(_v, _l); _y = np.interp(_d3, RG, np.arange(len(RG))); _k = np.minimum(_y.astype(int), len(RG) - 2); _t = _y - _k; _in = _d3 < RG[-1]; np.add.at(_P2[_i], _k, 2 * _wl * (1 - _t) * _in * CM); np.add.at(_P2[_i], _k + 1, 2 * _wl * _t * _in * CM)
_KA = {}
def seen(z, ap, psf=True):
    """[radius]: counts inside the circle per unit emission at each radius, before the emissivity"""
    k = (round(float(z), 5), ap, psf)
    if k not in _KA: da = DA(z); th = _x / da * 206264.8; w = inap(th, ap / da * 206264.8) if psf else (_x < ap).astype(float); q = np.r_[_x[1] - _x[0], _x[2:] - _x[:-2], _x[-1] - _x[-2]] / 2 * w * 2 * np.pi * _x; _KA[k] = (q @ _P2) * CM ** 2 / (4 * np.pi * (da * (1 + z) * CM) ** 2 * (1 + z))
    return _KA[k]
def gas_em(f, Mst, fc, foot, edge, beta, rc=10., Tfix=None):
    Pe, mg, g, rho = C1.gas(f, Mst, fc, A0[foot], edge, beta, rc); rh = rho * 1e-3; ne = rh / (1.17 * MPG); kT = np.where(rh > 0, Pe * 10 / np.maximum(ne, 1e-30) / 1.602177e-9, 0) if Tfix is None else np.where(rh > 0, Tfix, 0.); return ne * ne / 1.2, kT
def rate(f, Mst, z, fc, foot, edge=250., beta=.37, Z=.3, nh=3e20, ap=250., psf=True, Tfix=None): e2, kT = gas_em(f, Mst, fc, foot, edge, beta, Tfix=Tfix); return float((e2 * eps(kT, Z, z, nh)) @ seen(z, ap, psf))
FN = np.r_[0, .1, .2, .35, .5, .75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8.5, 10, 13, 17, 22, 30, 40]; ZN = np.array([.1, .12, .14, .165, .19, .22, .25, .28, .32, .36, .4, .45, .5]); MN = np.array([10.9, 11., 11.1, 11.2, 11.3]); _TB = {}
def table(foot, fc, edge=250., beta=.37, Z=.3, nh=3e20, ap=250., psf=True, Tfix=None):
    """log counts per second on [f, log star mass, z]"""
    k = (foot, fc, edge, beta, Z, nh, ap, psf, Tfix)
    if k not in _TB:
        T = np.zeros((len(FN), len(MN), len(ZN)))
        for i, f in enumerate(FN[1:], 1):
            for j, m in enumerate(MN): e2, kT = gas_em(f, 10 ** m, fc, foot, edge, beta, Tfix=Tfix); T[i, j] = [(e2 * eps(kT, Z, zz, nh)) @ seen(zz, ap, psf) for zz in ZN]
        _TB[k] = T
    return _TB[k]
def want(T, m, z, w):
    """weighted sum over galaxies of the counts per unit exposure-weight w, for every f in FN (bilinear in mass and log z, log in counts)"""
    m = np.clip(m, MN[0], MN[-1]); j = np.clip(np.searchsorted(MN, m) - 1, 0, len(MN) - 2); a = (m - MN[j]) / (MN[j + 1] - MN[j]); lz = np.log(np.clip(z, ZN[0], ZN[-1])); LZ = np.log(ZN); k = np.clip(np.searchsorted(LZ, lz) - 1, 0, len(ZN) - 2); b = (lz - LZ[k]) / (LZ[k + 1] - LZ[k]); L = np.log(np.maximum(T[1:], 1e-300)); y = (1 - a) * (1 - b) * L[:, j, k] + a * (1 - b) * L[:, j + 1, k] + (1 - a) * b * L[:, j, k + 1] + a * b * L[:, j + 1, k + 1]; return np.exp(y), np.r_[0, np.exp(y) @ w]
def solve(X, W): return float(np.sign(X) * np.interp(np.sqrt(abs(X)), np.sqrt(W), FN)) if abs(X) < W[-1] else float(np.sign(X) * FN[-1])          # counts to f; minus the pattern for a deficit
