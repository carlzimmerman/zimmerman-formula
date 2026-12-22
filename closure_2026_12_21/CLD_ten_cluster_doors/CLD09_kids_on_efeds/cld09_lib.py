"""CLD09 shared code: the record's cluster-shear estimator (X7's x7_measure.py: esd3, finish; KLC1 used the same text) on the small field cut-outs, and the cluster list.
Nothing here grades anything. Eight radial bins 0.15 to 3 Mpc; sources with Z_B > z_l + 0.2 and Z_B <= 1.2; m0 = -0.01. Sums are kept in six source slices (Z_B up to 0.7, 0.9, 1.2; Z_B - z_l below or above 0.3).
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, tempfile
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import PchipInterpolator
from colossus.cosmology import cosmology
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); RB = os.path.join(REPO, "rebuild_2026_10_22"); D21 = os.path.join(REPO, "closure_2026_12_21"); UP = os.path.join(REPO, "closure_2026_11_19")
KLC = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a"); LSC = os.path.join(D21, "LSC1_one_lensing_scale"); GPC = os.path.join(REPO, "_external_data", "gpc1")
SC = os.environ.get("CLD09_SCRATCH", os.path.join(tempfile.gettempdir(), "cld09"))      # folder of the two catalogue cut-outs (cld09_extract.py) and the working files; cld09.py itself does not need it
_s = open(os.path.join(RB, "X7_cluster_core_significance", "x7_measure.py")).read(); _a = _s.index("G = 6.674e-11"); _n = dict(np=np, PchipInterpolator=PchipInterpolator); exec(_s[_a:_s.index('COLS = ("ra"', _a)], _n)      # constants, distance table, radial bins: the record's own text
G, C, MPC, KG_PC2, DM, EDGES, RC, M_BIAS, ZBMAX = (_n[k] for k in ("G", "C", "MPC", "KG_PC2", "DM", "EDGES", "RC", "M_BIAS", "ZBMAX"))
C7 = cosmology.setCosmology("cld09", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); _z = np.linspace(0, 2.5, 2501); _c = np.r_[0, C7.comovingDistance(0., _z[1:], transverse=True)] / .7
FLAT = lambda z: np.interp(z, _z, _c)                                              # comoving distance, Mpc, flat, Omega_m 0.3, h 0.7
FR = {"flat": FLAT, "rec672": lambda z: DM(z, .672), "rec686": lambda z: DM(z, .686), "rec070": lambda z: DM(z, .70)}; SLZ = np.array([.7, .9]); NSL = 6
def tsv(p): L = [l.rstrip("\n") for l in open(p) if not l.startswith("#") and l.strip()]; h = L[0].split("\t"); return [dict(zip(h, [x.strip() for x in l.split("\t")])) for l in L[3:]]
def clusters():
    """every cluster of Chiu et al. 2022 table C1 with its X-ray row; masses in M_sun (h 0.7), gas in M_sun, R500 in arcmin"""
    nb = {r["ID"]: r for r in tsv(os.path.join(GPC, "bahar22_table2.tsv"))}; o = []; f = lambda s: float(s) if s else float("nan")
    for r in tsv(os.path.join(GPC, "chiu22_tablec1.tsv")):
        b = nb[r["Name"][1:]]; l = -math.log10(.7); o.append(dict(name=r["Name"], ra=f(r["_RA"]), dec=f(r["_DE"]), star=r["n_Name"] == "*", z=f(b["z"]), lM=f(r["logM500R0.5B"]) + l, elM=f(r["e_logM500R0.5B"]), lM_ens=f(r["logM500R0.5A"]) + l, lM02=f(r["logM500R0.2B"]) + l, lM02_ens=f(r["logM500R0.2A"]) + l, lMsp=f(r["logM500Rzsp"]) + l,
            R500am=f(b["R500"]), ext=f(b["ExtLike"]), det=f(b["DetLike"]), lim=b["l_Mgas500"] == "<", Mg=f(b["Mgas500"]) * 1e12, eMg=.5 * (f(b["e_Mgas500"]) + f(b["E_Mgas500"])) * 1e12))
    return o
def leak_coef(cat): return np.load(os.path.join(KLC, {"LEGACY": "set_LEGACY", "K1000": "set_K1000"}[cat], "x7_measure_percluster.npz"), allow_pickle=True)["LKPcoef"][:5]      # northern patch, five Z_B bins: c1, a1, c2, a2
class Sources:
    """one catalogue cut-out, sorted in declination strips and by RA inside a strip, with its covered area"""
    ST = 0.1; CELL = 1.5 / 60
    def __init__(s, cat):
        d = np.load(os.path.join(SC, cat + ".npz")); s.cat = cat; s.gx, s.gy = np.arange(128.3, 142.0, s.CELL), np.arange(-2.3, 3.3, s.CELL); H = np.histogram2d(d["ra"], d["dec"], [s.gx, s.gy])[0]; s.cov = H >= .2 * np.median(H[H > 0])
        k = d["zb"].astype(float) <= ZBMAX; c = {n: d[n][k] for n in ("ra", "dec", "e1", "e2", "w", "zb", "psf1", "psf2")}; i = np.floor((c["dec"] + 90) / s.ST).astype(int); o = np.lexsort((c["ra"], i)); s.c = {n: v[o] for n, v in c.items()}; i = i[o]; s.i0 = int(i.min()); s.b = np.searchsorted(i, np.arange(s.i0, i.max() + 2)); s.n = len(o)
        L = leak_coef(cat); g = np.clip(np.searchsorted([.1, .3, .5, .7, .9, 1.2], s.c["zb"].astype(float), side="left") - 1, 0, 4); p1, p2 = (np.nan_to_num(s.c[q].astype(float)) for q in ("psf1", "psf2")); s.l1, s.l2 = L[g, 0] + L[g, 1] * p1, L[g, 2] + L[g, 3] * p2
    def near(s, ra, de, th):
        d0, d1 = (int(math.floor((x + 90) / s.ST)) - s.i0 for x in (de - th, de + th)); dr = th / max(math.cos(math.radians(min(abs(de) + th, 89.))), 1e-3); o = []
        for j in range(max(d0, 0), min(d1, len(s.b) - 2) + 1): a, b = s.b[j], s.b[j + 1]; r = s.c["ra"][a:b]; o.append(np.arange(a + np.searchsorted(r, ra - dr), a + np.searchsorted(r, ra + dr, "right")))
        return np.concatenate(o) if o else np.zeros(0, int)
    def covered(s, ra, de):
        i, j = np.floor((np.asarray(ra) - s.gx[0]) / s.CELL).astype(int), np.floor((np.asarray(de) - s.gy[0]) / s.CELL).astype(int); k = (i >= 0) & (j >= 0) & (i < s.cov.shape[0]) & (j < s.cov.shape[1]); return np.where(k, s.cov[np.clip(i, 0, s.cov.shape[0] - 1), np.clip(j, 0, s.cov.shape[1] - 1)], False)
_q = (np.arange(600) + .5) / 600; _ph = np.arange(600) * math.pi * (3 - 5 ** .5)
def area(S, ra, de, z, dm=FLAT):
    """covered share of each radial bin's area, and of the whole 3 Mpc circle (600 spiral points each)"""
    k = math.degrees((1 + z) / float(dm(z))); o = []
    for a, b in list(zip(EDGES[:-1], EDGES[1:])) + [(0., 3.)]: r = np.sqrt(a * a + _q * (b * b - a * a)) * k; o.append(S.covered(ra + r * np.cos(_ph) / math.cos(math.radians(de)), de + r * np.sin(_ph)).mean())
    return np.array(o)
def esd(S, ra, de, zl, frames=("flat",), dz=0.2, e=None, cal=None):
    """X7's esd3 per frame. Returns {frame: dict(t, x, lk: numerators; den, var, cnt, dcal)}, each (6 slices, 8 bins). e = (e1, e2) replaces the catalogue shapes"""
    th = max(3.0 * (1 + zl) / float(FR[f](zl)) for f in frames) * 1.02; ii = S.near(ra, de, math.degrees(th)); zs = S.c["zb"][ii].astype(float); k = zs > zl + dz; ii, zs = ii[k], zs[k]
    if ii.size < 10: return None
    e1, e2 = (S.c["e1"][ii].astype(float), S.c["e2"][ii].astype(float)) if e is None else (e[0][ii], e[1][ii]); ws = S.c["w"][ii].astype(float); l1, l2 = S.l1[ii], S.l2[ii]
    dra = (np.radians(S.c["ra"][ii]) - np.radians(ra)) * np.cos(np.radians(de)); dde = np.radians(S.c["dec"][ii]) - np.radians(de); t = np.hypot(dra, dde); ph = np.arctan2(dde, dra); c2, s2 = np.cos(2 * ph), np.sin(2 * ph)
    V = dict(t=-(e1 * c2 - e2 * s2), x=-(e1 * s2 + e2 * c2), lk=-(l1 * c2 - l2 * s2)); sl = np.searchsorted(SLZ, zs, side="left") + 3 * (zs > zl + .3); out = {}
    for f in frames:
        dm = FR[f]; DlM = float(dm(zl)); Dl = DlM / (1 + zl); DMs = dm(zs); isc = np.clip(4 * np.pi * G / C ** 2 * (Dl * MPC) * ((DMs - DlM) / (1 + zs)) / (DMs / (1 + zs)), 0, None)
        b = np.digitize(t * Dl, EDGES) - 1; g = (b >= 0) & (b < 8) & (isc > 0); q = (sl * 8 + b)[g]; wi = (ws * isc)[g]; bc = lambda v: np.bincount(q, v, 48).reshape(6, 8)
        o = {n: bc(wi * v[g]) for n, v in V.items()}; o.update(den=bc(wi * isc[g]), var=bc((wi * V["t"][g]) ** 2), varx=bc((wi * V["x"][g]) ** 2), cnt=np.bincount(q, minlength=48).reshape(6, 8).astype(float))
        if cal is not None: o["dcal"] = bc((ws * cal(zl, S.c["zb"][ii].astype(float), Dl))[g] * isc[g])
        out[f] = o
    return out
def ds(num, den):
    with np.errstate(invalid="ignore", divide="ignore"): return np.nan_to_num(num / den / KG_PC2 / (1 + M_BIAS))
def err(var, den):
    with np.errstate(invalid="ignore", divide="ignore"): v = np.sqrt(var) / den / KG_PC2; return np.where(np.isfinite(v) & (v > 0), v, 1e9)
def kids_cal():
    """KiDS-Legacy: calibrated n(z) and shear bias of each tomographic bin (LSC1's lsc1_calib.py text, read only). Returns cal(zl, zb, Dl) = <1 / Sigma_crit>_bin (1 + m_bin)"""
    from astropy.io import fits
    h = fits.open(os.path.join(REPO, "..", "_external_data", "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release", "data", "KiDS_Legacy_xipm.fits"))["NZ_SOURCE"].data
    NZ = [np.array(h[f"BIN{b}"], float) for b in range(1, 7)]; ZM = np.array(h["Z_MID"], float); TB = np.array([0.1, 0.42, 0.58, 0.71, 0.90, 1.14, 2.0]); m = np.array([-.023, -.016, -.011, .020, .030, .045]); st = {}; tr = getattr(np, "trapezoid", None) or np.trapz
    def cal(zl, zb, Dl):
        k = round(zl, 5)
        if k not in st: st[k] = np.array([tr(n * np.clip(1 - float(FLAT(zl)) / np.maximum(FLAT(ZM), 1e-9), 0, None), ZM) / tr(n, ZM) for n in NZ]) * (1 + m)
        return 4 * np.pi * G / C ** 2 * Dl * MPC * st[k][np.clip(np.digitize(zb, TB, right=True) - 1, 0, 5)]
    return cal
