"""CGL1 (FROZEN_CRITERIA.md, 6b871b065d): the ACT Compton-y map in rings of fixed proper size, and the least pressure that holds gas up in the law's field. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, math, sys; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
import numpy as np; np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); ACT = os.path.join(os.path.dirname(REPO), "_external_data", "act_dr6_nilc"); W_ = os.path.join(REPO, "_external_data", "cgl1"); os.makedirs(W_, exist_ok=True)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, MS, KPC, KY, MP, KEV = 6.674e-11, 1.989e30, 3.0857e19, 6.6524587e-29 / 8.1871058e-14, 1.67262e-27, 1.602177e-16; MAPS = {"clean": "ComptonY_deproj_cib_1.0_10.7", "standard": "ComptonY"}
NX, NY, R0 = 43200, 4802, 3239; XE = np.array([0, 250., 500, 1000, 2000]); NB = 4; BLANK = 1.5e-6
_z = np.linspace(0, 1.5, 4096); _E = np.sqrt(.3 * (1 + _z) ** 3 + .7); _c = np.r_[0, np.cumsum(.5 * (1 / _E[1:] + 1 / _E[:-1]) * np.diff(_z))] * 299792.458 / 70
DA = lambda z: np.interp(z, _z, _c) / (1 + z) * 1e3                                                                                # kpc, GAP1's ruler
def openmap(k): return np.memmap(os.path.join(ACT, f"strip_{MAPS[k]}.f32be"), ">f4", "r", shape=(NY, NX))
def rings(m, ra, de, da, add=None):
    """mean y in the four rings, and the pixel scatter of the patch; add(r in arcmin) = image added by a test"""
    th = XE / da * 180 / np.pi * 60; hw = int(th[-1] / .5) + 2; cd = math.cos(math.radians(de)); hx = int(hw / cd) + 2; cx, cy = 21600 - 120 * (ra - 360 if ra >= 180 else ra), 7559.5 + 120 * de - R0; ix, iy = int(round(cx)), int(round(cy))
    if iy - hw < 0 or iy + hw + 1 > NY: return np.full(NB, np.nan), 0.
    b = np.asarray(m[iy - hw:iy + hw + 1, ix - hx:ix + hx + 1] if ix - hx >= 0 and ix + hx < NX else m[iy - hw:iy + hw + 1][:, np.arange(ix - hx, ix + hx + 1) % NX], "f8"); r = np.hypot((np.arange(-hx, hx + 1) - (cx - ix))[None] * .5 * cd, (np.arange(-hw, hw + 1) - (cy - iy))[:, None] * .5); s = b.std()
    if add is not None: b = b + add(r)
    k = np.searchsorted(th, r, side="right") - 1; g = k < NB; return np.bincount(k[g], b[g], NB) / np.maximum(np.bincount(k[g], minlength=NB), 1), s
# ---- gas held up in the law's field
RG = np.geomspace(.5, 1600, 900)
def glaw(M, a0): gN = G * M * MS / (RG * KPC) ** 2; return (gN + np.sqrt(gN ** 2 + 4 * a0 * gN)) / 2                              # g^2 / (a0 + g) = g_N
def gas(f, Mst, fc, a0, edge, beta=.37, rc=10.):
    """electron pressure (Pa), gas mass inside r, field, density: f star masses inside 250 kpc, cut at edge, zero pressure there"""
    s = (1 + (RG / rc) ** 2) ** (-1.5 * beta); dm = 4 * np.pi * RG ** 2 * s; m = np.r_[0, np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(RG))]; n = f * Mst / np.interp(250., RG, m); inn = RG <= edge; mg = n * np.interp(np.minimum(RG, edge), RG, m); rho = np.where(inn, n * s, 0) * MS / KPC ** 3
    g = glaw(Mst * (1 + fc * np.minimum(RG / 250, 1)) + mg, a0); w = rho * g * RG * KPC; lr = np.log(RG); P = np.r_[np.cumsum((.5 * (w[1:] + w[:-1]) * np.diff(lr))[::-1])[::-1], 0]; return .52 * P, mg, g, rho
RP = np.r_[0., np.geomspace(4, 1590, 160)]; _l = np.r_[0, np.geomspace(1, 1600, 500)]; _wl = np.gradient(_l); _wl[0] = .5; ABEL = np.zeros((len(RP), len(RG)))
for _i, _x in enumerate(RP):
    _y = np.interp(np.hypot(_x, _l), RG, np.arange(len(RG)), right=len(RG) - 1.); _k = np.minimum(_y.astype(int), len(RG) - 2); _t = _y - _k; _in = np.hypot(_x, _l) < RG[-1]; np.add.at(ABEL[_i], _k, 2 * KPC * KY * _wl * (1 - _t) * _in); np.add.at(ABEL[_i], _k + 1, 2 * KPC * KY * _wl * _t * _in)
_g = np.arange(-300, 301) * .1; _rr = np.hypot(*np.meshgrid(_g, _g)); _KZ = {}
def ringmat(z, fw=1.6):
    """[ring, projected radius]: ring means of a beam-smoothed profile given on RP"""
    key = (round(float(z), 4), fw)
    if key not in _KZ:
        da = DA(z); th = XE / da * 180 / np.pi * 60; s = math.hypot(fw / 2.35482, .5 / math.sqrt(12)); fk = np.exp(-2 * (np.pi * s) ** 2 * (np.fft.fftfreq(len(_g), .1)[:, None] ** 2 + np.fft.fftfreq(len(_g), .1)[None] ** 2)); K = np.zeros((NB, len(RP))); y = np.interp(_rr * np.pi / 180 / 60 * da, RP, np.arange(len(RP)), right=-1); ok = y >= 0; k = np.minimum(y[ok].astype(int), len(RP) - 2); t = y[ok] - k
        for i in range(NB): m = ((_rr >= th[i]) & (_rr < th[i + 1])).astype(float); c = np.real(np.fft.ifft2(np.fft.fft2(m / m.sum()) * fk))[ok]; K[i] = np.bincount(k, c * (1 - t), len(RP)) + np.bincount(k + 1, c * t, len(RP))
        _KZ[key] = K
    return _KZ[key]
FN = np.r_[0, .1, .25, .5, .75, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 13, 17, 22, 30, 40.]; FF = np.arange(-15, 40.001, .05); ZB = np.arange(.125, .5, .05); MB = np.arange(10.95, 11.3, .1)
def template(z, m, w, foot, fc, edge, beta=.37, fw=1.6):
    """ring means for f on FF, averaged over the lenses' redshifts, masses and weights; negative f = minus the pattern"""
    H = np.histogram2d(np.clip(z, .1001, .4999), np.clip(m, 10.9001, 11.2999), bins=[np.arange(.1, .501, .05), np.arange(10.9, 11.301, .1)], weights=w)[0]; H = H / H.sum(); T = np.zeros((len(FN), NB))
    for j, lm in enumerate(MB): Y = np.array([ABEL @ gas(f, 10 ** lm, fc, A0[foot], edge, beta)[0] for f in FN]); T += sum(H[i, j] * Y @ ringmat(zz, fw).T for i, zz in enumerate(ZB))
    return np.sign(FF)[:, None] * np.array([np.interp(np.abs(FF), FN, T[:, k]) for k in range(NB)]).T
def fit(d, C, T, const, NP=40):
    Ci = np.linalg.inv(C) * (NP - NB - 2) / (NP - 1); r = d - T
    if const: o = np.ones(NB); r = r - ((r @ Ci @ o) / (o @ Ci @ o))[:, None]
    x = np.einsum("fi,ij,fj->f", r, Ci, r); b = x.argmin(); k = np.flatnonzero(x <= x[b] + 4); return dict(f=float(FF[b]), lo=float(FF[k[0]]), hi=float(FF[k[-1]]), chi2=float(x[b]), edge=bool(k[0] == 0 or k[-1] == len(FF) - 1))
