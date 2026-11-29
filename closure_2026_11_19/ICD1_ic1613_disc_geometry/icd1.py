#!/usr/bin/env python3
"""ICD1 (criteria FROZEN_CRITERIA.md, written before this script): IC 1613's stars as an axisymmetric oblate body (JAM-type
Jeans, Model A) and as a vertical-equilibrium disc (Model B), under form B (canonical / alt), Newton and constant-a0 MOND,
with NGC 185, Fornax and NGC 6822 as controls under the same treatment.

    OMP_NUM_THREADS=1 python3 -I -B icd1.py            -> icd1.out, icd1.json
    OMP_NUM_THREADS=1 python3 -I -B icd1.py --mutate   -> icd1_MUTATE.out, icd1_MUTATE.json

The block below (constants, law, SFH Upsilon, spherical Jeans, data loaders, statistics) is COPIED verbatim (not imported)
from LGJ1 (closure_2026_11_19/LGJ1_local_group_jeans_ngc147_ic1613/lgj1.py lines 11-446); edits: output tag, the Geha input
path, NGC 6822 added to the Upsilon table. TEST lane; relabels nothing. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle."""
# ------------------------------------------------------------------------------------------- copied from LGJ1 (begin)
import os, sys, json, math, csv, gzip, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "icd1_MUTATE" if MUT else "icd1"
LGJ1DIR = os.path.join(CL, "LGJ1_local_group_jeans_ngc147_ic1613")
EXT = os.path.join(REPO, "_external_data", "lgj1")
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# =============================================================================== constants and laws (RB36, copied)
G, MSUN, PC = 6.67430e-11, 1.989e30, 3.0856775814913673e16
KPC = 1e3 * PC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0_MOND = 1.2e-10
UPS_PRIOR = 0.15
ARCMIN = math.pi / 180 / 60
def gl(gN):
    gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)

# =============================================================================== CFG827 / RB36 (copied): SFH Upsilon_V
DATA = os.path.join(REPO, "real_research", "data")
DSD = os.path.join(DATA, "dsph"); WZ = os.path.join(DSD, "weisz2014_dl")
def fnum(x):
    try: return float(x)
    except: return None
SSP = {}
for l in open(os.path.join(DSD, "emiles_ml_dl", "UBBVRIJHK_ku_iPp0.00.MAG")).readlines()[1:]:
    v = l.split(); Z, age, Mn, mlV = float(v[2]), float(v[3]), float(v[4]), float(v[17])
    SSP.setdefault(Z, []).append((age, Mn, mlV))
for Z in SSP: SSP[Z] = np.array(sorted(SSP[Z]))
def ssp(Z, t):
    a = SSP[Z]; t = min(max(t, a[0, 0]), a[-1, 0]); lt = math.log10(t); la = np.log10(a[:, 0])
    Mn = float(np.interp(lt, la, a[:, 1])); ml = float(np.interp(lt, la, a[:, 2])); return Mn, Mn / ml
def read_tsv(fn):
    L = [l.rstrip("\n") for l in open(fn) if not l.startswith("#") and l.strip()]
    hdr = L[0].split("\t"); return [dict(zip(hdr, [x.strip() for x in l.split("\t")])) for l in L[3:] if len(l.split("\t")) == len(hdr)]
def fgrid(r):
    fk = {float(k[1:]): fnum(v) for k, v in r.items() if k.startswith("f") and k[1:].replace(".", "").isdigit() and fnum(v) is not None}
    g = sorted(fk, reverse=True); return np.array(g), np.array([fk[x] for x in g])
def bins(r):
    g, f = fgrid(r); out = [(13.3, f[0])]
    for i in range(1, len(g)):
        dm = f[i] - f[i - 1]
        if dm > 0: out.append((10 ** (0.5 * (g[i - 1] + g[i])) / 1e9, dm))
    return out
def ups_sfh(B, Z):
    m = sum(dm * ssp(Z, t)[0] for t, dm in B); l = sum(dm * ssp(Z, t)[1] for t, dm in B); return m / l
NAMEMAP = {"Canes Venetici I": "Canes Venatici I", "Canes Venetici II": "Canes Venatici II", "DDO 210": "Aquarius",
           "Pegasus": "Pegasus dIrr", "Sag DIG": "Sagittarius dIrr", "M32": "M 32"}
T6 = {r["ID"]: r for r in read_tsv(os.path.join(WZ, "table6.tsv"))}
SFH = {}
for r in read_tsv(os.path.join(WZ, "table5.tsv")):
    if NAMEMAP.get(r["ID"], r["ID"]) in SFH: continue
    SFH[NAMEMAP.get(r["ID"], r["ID"])] = bins(T6.get(r["ID"], r))
UPS = {n: {Z: ups_sfh(SFH[n], Z) for Z in (-1.31, -1.71, -0.71)} for n in ("NGC 147", "NGC 185", "IC 1613", "Fornax", "NGC 6822")}

# =============================================================================== profiles
def b_n(n):
    return 2 * n - 1 / 3 + 4 / (405 * n) + 46 / (25515 * n * n)
def nu_PS(r, Re, n):
    """Prugniel-Simien deprojected Sersic (unnormalised): the frozen form; KA3 failed with it (A1), kept for the record."""
    p = 1 - 0.6097 / n + 0.05463 / n ** 2; x = r / Re
    return x ** (-p) * np.exp(-b_n(n) * x ** (1 / n))
def nu_abel(r, Re, n):
    """A1: exact Abel deprojection of the Sersic, nu(r) = (1/pi) int_0^inf Sigma(R) (b/n) (R/Re)^(1/n) / R^2 du, R^2 = r^2 + u^2."""
    b = b_n(n); out = np.empty(len(r))
    for i0_ in range(0, len(r), 200):
        rr = r[i0_:i0_ + 200][:, None]
        u = np.concatenate([[0.0], np.logspace(-6, 2.5, 1500)])[None, :] * Re
        R = np.sqrt(rr * rr + u * u); x = R / Re
        f = np.exp(-b * x ** (1 / n)) * (b / n) * x ** (1 / n) / R ** 2
        out[i0_:i0_ + 200] = np.trapz(f, u, axis=1) / math.pi
    return out
def nu_geha(r, b, al, de):
    x = r / b; return x ** al * (1 + x * x) ** de
def nu_plummer(r, a):
    return (1 + (r / a) ** 2) ** -2.5
def cumtrapz0(y, x):
    out = np.zeros_like(y); out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x)); return out

class Model:
    """spherical tracer = luminosity density nu (normalised to L_tot) on a log r grid (metres)."""
    def __init__(self, nufun, rscale_m, Ltot):
        self.r = np.logspace(math.log10(rscale_m) - 4, math.log10(rscale_m) + 3.3, 2400)
        nu = nufun(self.r)
        L = cumtrapz0(4 * math.pi * self.r ** 2 * nu, self.r) + 4 * math.pi / 3 * self.r[0] ** 3 * nu[0]
        # inner piece (power law below the grid) is negligible for these profiles; normalise
        self.nu = nu * Ltot / L[-1]; self.Lr = L * Ltot / L[-1]; self.Ltot = Ltot; self.rs = rscale_m

def projected(r, f, R, beta=None, extra=None):
    """2 int_R^inf f(r) (1 - beta R^2/r^2) r dr / sqrt(r^2 - R^2), via r = sqrt(R^2 + u^2) on a log u grid."""
    lr, lf = np.log(r), np.log(np.maximum(f, 1e-300))
    out = np.empty(len(R))
    for i, Ri in enumerate(R):
        u = np.concatenate([[0.0], np.logspace(math.log10(Ri) - 5, math.log10(r[-1]), 3000)])
        rr = np.sqrt(Ri * Ri + u * u); ok = rr < r[-1]
        fv = np.where(ok, np.exp(np.interp(np.log(rr), lr, lf)), 0.0)
        if beta is not None: fv = fv * (1 - beta * Ri * Ri / (rr * rr))
        out[i] = 2 * np.trapz(fv, u)
    return out

# =============================================================================== gravity
def g_law(gN, a0):
    """sign-preserving: an outward Newtonian pull (inside IC 1613's central HI hole) is boosted by nu(|g_N|/a0)."""
    gN = np.asarray(gN, float); return np.sign(gN) * a0 * gl(np.abs(gN) / a0)
def g_profile(r, Mr, law, foot, cut=None):
    """law in {'B','N','M'}; cut = 3 Vc^2/d^2 (s^-2) for satellites under B (RB2 / RB36 cut, generalised to a profile)."""
    gN = G * Mr / r ** 2
    if law == "N": return gN, None
    if law == "M": return g_law(gN, A0_MOND), None
    a0 = A0[foot]; gi = g_law(gN, a0)
    if cut is None: return gi, None
    h = gi / r                                    # decreasing outward for these profiles
    above = np.where(h >= cut)[0]
    if len(above) == 0: return gi, r[0]
    j = above[-1] + 1
    if j >= len(r): return gi, None
    lr = np.interp(math.log(cut), [math.log(h[j]), math.log(h[j - 1])], [math.log(r[j]), math.log(r[j - 1])]); rJ = math.exp(lr)
    gNJ = np.interp(rJ, r, gN); giJ = np.interp(rJ, r, gi)
    gt = gN + (giJ - gNJ) * rJ ** 2 / r ** 2
    return np.where(r > rJ, gt, gi), rJ

def jeans_vrms(mod, Mr, g, beta, R):
    """projected LOS second moment (km/s) at projected radii R (m)."""
    r, nu = mod.r, mod.nu
    integrand = nu * g * r ** (2 * beta)
    I = np.zeros_like(r); I[:-1] = np.cumsum((0.5 * (integrand[1:] + integrand[:-1]) * np.diff(r))[::-1])[::-1]
    # tail beyond grid: nu falls steeply; neglect (grid extends to 2000 r_scale)
    nusr2 = I / r ** (2 * beta)
    num = projected(r, nusr2, R, beta=beta)
    den = projected(r, nu, R)
    return np.sqrt(np.maximum(num / den, 0)) / 1e3

# =============================================================================== known answers 1-3
def ka_checks():
    res = {}
    # KA1 Plummer isotropic Newton
    a = 300 * PC; M = 1e7 * MSUN
    mod = Model(lambda r: nu_plummer(r, a), a, 1.0)
    Mr = M * mod.Lr
    g, _ = g_profile(mod.r, Mr, "N", "canonical")
    R = np.array([0.1, 0.5, 1, 2, 5]) * a
    v = jeans_vrms(mod, Mr, g, 0.0, R) * 1e3
    an = np.sqrt(3 * math.pi * G * M / (64 * np.sqrt(R ** 2 + a ** 2)))
    res["KA1"] = float(np.max(np.abs(v / an - 1)))
    # KA2 deep MOND isotropic Plummer: mass-weighted projected sigma^4 = 4/81 G M a0
    M2 = 1e3 * MSUN; a2 = 1000 * PC
    mod2 = Model(lambda r: nu_plummer(r, a2), a2, 1.0)
    g2, _ = g_profile(mod2.r, M2 * mod2.Lr, "B", "canonical")
    Rg = np.logspace(math.log10(a2) - 2, math.log10(a2) + 2.5, 120)
    v2 = (jeans_vrms(mod2, None, g2, 0.0, Rg) * 1e3) ** 2
    Sig = projected(mod2.r, mod2.nu, Rg)
    mw = np.trapz(v2 * Sig * 2 * math.pi * Rg, Rg) / np.trapz(Sig * 2 * math.pi * Rg, Rg)
    res["KA2"] = float(abs(mw ** 2 / (4 / 81 * G * M2 * A0["canonical"]) - 1))
    # KA3 PS deprojection vs Sersic
    worst = 0
    for n in (1.0, 1.69):
        Re = 1000 * PC
        mod3 = Model(lambda r: nu_abel(r, Re, n), Re, 1.0)
        R3 = np.array([0.1, 0.3, 1, 2, 5]) * Re
        S = projected(mod3.r, mod3.nu, R3)
        ser = np.exp(-b_n(n) * (R3 / Re) ** (1 / n))
        rat = S / ser; rat = rat / rat[2]
        worst = max(worst, float(np.max(np.abs(rat - 1))))
    res["KA3"] = worst
    return res

# =============================================================================== thin discs (IC 1613 rotation curve)
def vdisc_grid(Rring, Sig, Reval, soft):
    """FROZEN version: softened polar-grid sum (a thick disc); KA4 failed with it (A2). Kept as a reported bracket."""
    dR = np.gradient(Rring); nphi = 360
    ph = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
    m = (Sig * 2 * math.pi * Rring * dR)[:, None] / nphi * np.ones((1, nphi))
    X = (Rring[:, None] * np.cos(ph)[None, :]).ravel(); Y = (Rring[:, None] * np.sin(ph)[None, :]).ravel(); m = m.ravel()
    g = np.empty(len(Reval))
    for i, R in enumerate(Reval):
        dx = R - X; d2 = dx * dx + Y * Y + soft * soft
        g[i] = G * np.sum(m * dx / d2 ** 1.5)
    return g
def vdisc_ring(Rring, Sig, Reval, h=0.005 * KPC):
    """A2: razor-thin disc, exact ring potentials (elliptic integrals), rings at (j + 1/2) h, field on ring edges, interpolated."""
    from scipy.special import ellipk, ellipe
    Rmax = Rring[-1]; N = int(Rmax / h); a = (np.arange(N) + 0.5) * h
    S = np.interp(a, Rring, Sig, left=Sig[0], right=0.0); m = S * 2 * math.pi * a * h
    Re = np.arange(1, N) * h; g = np.zeros(len(Re))
    for i0_ in range(0, len(Re), 400):
        R = Re[i0_:i0_ + 400][:, None]; A = a[None, :]
        k2 = 4 * A * R / (R + A) ** 2; k = np.sqrt(k2); K = ellipk(k2); E = ellipe(k2)
        dKdk = E / (k * (1 - k2)) - K / k
        dkdR = np.sqrt(A) * (A - R) / (np.sqrt(R) * (R + A) ** 2)
        g[i0_:i0_ + 400] = (-(2 * G / math.pi) * (dKdk * dkdR / (R + A) - K / (R + A) ** 2) * m[None, :]).sum(1)
    return np.interp(Reval, Re, g)
def g_freeman(R, Md, Rd):
    y = R / (2 * Rd); S0 = Md / (2 * math.pi * Rd ** 2)
    v2 = 4 * math.pi * G * S0 * Rd * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return v2 / R

# =============================================================================== data
GEHA = {}
for r in csv.DictReader(l for l in open(os.path.join(LGJ1DIR, "inputs", "geha2010_major_axis.csv")) if not l.startswith("#")):
    GEHA.setdefault(r["galaxy"], []).append({k: float(v) for k, v in r.items() if k != "galaxy"})
def geha_vrms(name):
    x = np.array([abs(b["x_arcmin"]) for b in GEHA[name]])
    V = np.array([b["V"] for b in GEHA[name]]); eV = np.array([b["eV"] for b in GEHA[name]])
    s = np.array([b["sigma"] for b in GEHA[name]]); es = np.array([b["esigma"] for b in GEHA[name]])
    vr = np.sqrt(V ** 2 + s ** 2); e = np.sqrt((V * eV) ** 2 + (s * es) ** 2) / vr
    return x, vr, e

# IC 1613 MUSE (Taibi et al. 2024; main sample)
MUSE_X = np.array([0.363, 2.911, 5.759])
MUSE_V = np.array([-231.3, -236.2, -234.5]) - (-230.9); MUSE_EV = np.array([0.7, 0.7, 1.3])
MUSE_S = np.array([12.1, 9.0, 8.2]); MUSE_ES = np.array([0.55, 0.6, 1.1])
def muse_vrms():
    vr = np.sqrt(MUSE_V ** 2 + MUSE_S ** 2)
    e = np.sqrt((MUSE_V * np.sqrt(MUSE_EV ** 2 + 0.7 ** 2)) ** 2 + (MUSE_S * MUSE_ES) ** 2) / vr
    return MUSE_X.copy(), vr, e

# Fornax: Walker et al. 2023 M2FS HiRes catalogue (frozen cuts)
FNX_C = (39.9971, -34.4492); FNX_PA = 42.7; FNX_E = 0.29
def fornax_members():
    rows = {}
    for line in gzip.open(os.path.join(DATA, "walker2023", "m2fshi.dat.gz"), "rt"):
        if line[12:28].strip() != "Fornax_1": continue
        def F(a, b):
            try: return float(line[a - 1:b])
            except: return None
        gaia = line[71:90].strip(); key = gaia if gaia else line[29:64].strip()
        gn = F(689, 690); vm = F(700, 706); ev = F(708, 711); lg = F(754, 758)
        if key in rows or vm is None or ev is None or gn is None or gn < 1: continue
        rows[key] = dict(ra=F(234, 248), de=F(250, 264), v=vm, ev=ev, logg=lg, pmra=F(188, 195), pmde=F(197, 204),
                         epa=F(206, 210), epd=F(212, 216), plx=F(218, 224), eplx=F(226, 232),
                         fchi=line[845:846], fc=line[847:848], fvar=line[849:850])
    S = []
    for k, r in rows.items():
        if r["ev"] >= 5 or r["logg"] is None or r["logg"] >= 4.0: continue
        if r["fchi"] == "1" or r["fc"] == "1" or r["fvar"] == "1": continue
        if r["pmra"] is not None and r["epa"] is not None and r["pmde"] is not None:
            if abs(r["pmra"] - 0.381) > 3 * math.hypot(r["epa"], 0.05) or abs(r["pmde"] + 0.358) > 3 * math.hypot(r["epd"], 0.05): continue
        if r["plx"] is not None and r["eplx"] and r["plx"] > 3 * r["eplx"]: continue
        S.append(r)
    v = np.array([r["v"] for r in S]); ev = np.array([r["ev"] for r in S])
    keep = np.abs(v - 55) < 40
    for _ in range(10):
        mu = np.mean(v[keep]); sd = np.std(v[keep]); k2 = np.abs(v - mu) < 3 * sd
        if np.all(k2 == keep): break
        keep = k2
    S = [s for s, k in zip(S, keep) if k]
    ra = np.array([s["ra"] for s in S]); de = np.array([s["de"] for s in S])
    dx = (ra - FNX_C[0]) * math.cos(math.radians(FNX_C[1])) * 60; dy = (de - FNX_C[1]) * 60
    pa = math.radians(FNX_PA); xm = dx * math.sin(pa) + dy * math.cos(pa); ym = -dx * math.cos(pa) + dy * math.sin(pa)
    rell = np.sqrt(xm ** 2 + (ym / (1 - FNX_E)) ** 2)        # elliptical (major-axis) radius, arcmin
    return np.array([s["v"] for s in S]), np.array([s["ev"] for s in S]), rell
def ml_disp(v, e):
    """ML mean and dispersion with errors; error on sigma from the curvature (profile likelihood)."""
    def nll(s):
        w = 1 / (s * s + e * e); mu = np.sum(w * v) / np.sum(w)
        return 0.5 * np.sum(np.log(s * s + e * e) + (v - mu) ** 2 * w)
    ss = np.linspace(0.5, 30, 3000); L = np.array([nll(s) for s in ss]); i = int(np.argmin(L))
    ok = L - L[i] <= 0.5; lo, hi = ss[ok].min(), ss[ok].max()
    return ss[i], 0.5 * (hi - lo)
def fornax_profile():
    v, ev, rell = fornax_members()
    order = np.argsort(rell); nb = 8; edges = np.array_split(order, nb)
    x, s, es = [], [], []
    for ix in edges:
        sg, e = ml_disp(v[ix], ev[ix]); x.append(float(np.median(rell[ix]))); s.append(sg); es.append(e)
    sg_all, e_all = ml_disp(v, ev)
    return np.array(x), np.array(s), np.array(es), len(v), sg_all, e_all

# IC 1613 HI maps and Oh 2015 curve
def ic1613_hi():
    from astropy.io import fits
    d0 = fits.getdata(os.path.join(EXT, "lt_ic1613", "IC1613_NA_X0_P_R.FITS"))[0, 0].astype(float)
    d2 = fits.getdata(os.path.join(EXT, "lt_ic1613", "IC1613_NA_XMOM2.FITS"))[0, 0].astype(float)
    h = fits.getheader(os.path.join(EXT, "lt_ic1613", "IC1613_NA_X0_P_R.FITS"))
    ny, nx = d0.shape; pix = abs(h["CDELT1"]) * 3600
    ra0, de0 = 16.2066667, 2.1372500                      # Oh 2015: 01 04 49.6 +02 08 14.1
    yy, xx = np.mgrid[0:ny, 0:nx]
    # small-field offsets from the reference pixel (arcsec east / north of Oh's centre)
    ex = -( (xx + 1 - h["CRPIX1"]) * pix ) - (ra0 - h["CRVAL1"]) * math.cos(math.radians(h["CRVAL2"])) * 3600
    ny_ = (yy + 1 - h["CRPIX2"]) * pix - (de0 - h["CRVAL2"]) * 3600
    pa = math.radians(73.7); inc = math.radians(48.0)
    xm = ex * math.sin(pa) + ny_ * math.cos(pa); ym = -ex * math.cos(pa) + ny_ * math.sin(pa)
    rr = np.sqrt(xm ** 2 + (ym / math.cos(inc)) ** 2)     # deprojected radius, arcsec
    good = np.isfinite(d0)
    d0f = np.where(good, d0, 0.0)
    bmaj, bmin = 3.6642e-3 * 3600, 3.0514e-3 * 3600      # AIPS CLEAN beam (FN4a's record of the cube header)
    beam_pix = math.pi * bmaj * bmin / (4 * math.log(2)) / pix ** 2
    S_tot = float(np.sum(d0f)) / beam_pix / 1e3           # Jy km/s
    edges = np.arange(0, 1000, 12.0)
    Rm, prof, sprof = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (rr >= a) & (rr < b)
        if not np.any(m): break
        Rm.append(0.5 * (a + b)); prof.append(float(np.sum(d0f[m]) / np.sum(m)))   # mean (Jy/beam m/s) incl. blanks as 0
        w = d0f[m] * good[m]; s2 = np.where(np.isfinite(d2[m]), d2[m], 0) / 1e3
        sprof.append(float(np.sum(w * s2) / np.sum(w)) if np.sum(w) > 0 else float("nan"))
    Rm = np.array(Rm); prof = np.maximum(np.array(prof), 0); sprof = np.array(sprof)
    return dict(R_arcsec=Rm, prof=prof, sig=sprof, S_tot=S_tot, beam=math.sqrt(bmaj * bmin))
def oh_curve():
    R, V, E = [], [], []
    for l in open(os.path.join(EXT, "..", "lth1", "oh2015", "rotdmbar.tsv")):
        f = l.split("\t")
        if len(f) > 7 and f[1].strip() == "IC_1613" and f[2].strip() == "Data":
            R0, V0 = float(f[3]), float(f[4])
            R.append(float(f[5]) * R0); V.append(float(f[6]) * V0); E.append(float(f[7]) * V0)
    return np.array(R), np.array(V), np.array(E)              # kpc at 0.7 Mpc, km/s at i 48

# =============================================================================== object configurations
def dist_m(Dkpc): return Dkpc * KPC
def L_from(mV_app, Dkpc):
    MV = mV_app - 5 * math.log10(Dkpc * 1e3 / 10); return 10 ** (0.4 * (4.83 - MV))
GEOM = "circ"
CUT = {"M31": 3 * (230e3) ** 2, "MW": 3 * (200e3) ** 2}

def base_cfg(name):
    if name == "NGC 147":
        return dict(name=name, D=676.0, eD=28.0, phot="crno", reff=6.70, n=1.69, mV=-16.5 + 5 * math.log10(712e3 / 10),
                    eps=0.46, Z=-1.31, beta=0.0, geom=GEOM, xmax=99, host="M31", dhost=106.45, data="geha")
    if name == "NGC 185":
        return dict(name=name, D=616.0, eD=26.0, phot="crno", reff=2.94, n=1.78, mV=-15.5 + 5 * math.log10(620e3 / 10),
                    eps=0.22, Z=-1.31, beta=0.0, geom=GEOM, xmax=99, host="M31", dhost=154.95, data="geha")
    if name == "IC 1613":
        return dict(name=name, D=731.14, eD=14.0, phot="exp", reff=7.57, n=1.0, mV=-15.12 + 5 * math.log10(731.14e3 / 10),
                    eps=0.20, Z=-1.31, beta=0.0, geom=GEOM, xmax=99, host=None, dhost=None, data="muse",
                    gas="lvd", drop=None)
    if name == "Fornax":
        return dict(name=name, D=142.56, eD=3.2, phot="plummer", reff=19.9, n=None, mV=-13.39 + 5 * math.log10(142.56e3 / 10),
                    eps=0.29, Z=-1.31, beta=0.0, geom=GEOM, xmax=99, host="MW", dhost=144.59, data="fornax", nbins=8)
GEHA_PHOT = {"NGC 147": dict(b=10.72, al=-0.940, de=-3.982, qa=0.56, mV=-15.5 + 5 * math.log10(675e3 / 10)),
             "NGC 185": dict(b=5.48, al=-1.439, de=-2.038, qa=0.77, mV=-15.7 + 5 * math.log10(616e3 / 10))}

HI = None; OH = None; FNX = None
GASM = {}
def gas_profile_m(cfg):
    """IC 1613: cylindrical enclosed gas mass on radius r (m), and the surface density on rings, at the cfg distance."""
    D = cfg["D"]
    Ra = HI["R_arcsec"] * D * KPC * math.pi / 180 / 3600
    prof = HI["prof"]
    Mshape = np.sum(prof * 2 * math.pi * HI["R_arcsec"] * np.gradient(HI["R_arcsec"]))
    if cfg["gas"] == "lvd": Mg = 8.107e7 * (D / 731.14) ** 2
    elif cfg["gas"] == "oh": Mg = 5.93e7 * (D / 700.0) ** 2
    else: Mg = 1.33 * 2.356e5 * (D / 1e3) ** 2 * HI["S_tot"]
    Sig = prof / Mshape * Mg * MSUN / (D * KPC * math.pi / 180 / 3600) ** 2     # kg/m^2
    return Ra, Sig, Mg

def build(cfg, ups_scale=1.0):
    name = cfg["name"]; D = cfg["D"]; am = D * KPC * ARCMIN
    q = 1 - cfg["eps"]; cfac = math.sqrt(q) if cfg["geom"] == "circ" else 1.0
    ups = UPS[name][cfg["Z"]] * ups_scale * cfg.get("ups_mult", 1.0)
    if cfg["phot"] == "geha":
        gp = GEHA_PHOT[name]; cg = math.sqrt(gp["qa"]) if cfg["geom"] == "circ" else 1.0
        Lt = L_from(gp["mV"], D); bm = gp["b"] * am * cg
        mod = Model(lambda r: nu_geha(r, bm, gp["al"], gp["de"]), bm, Lt)
    elif cfg["phot"] == "plummer":
        Lt = L_from(cfg["mV"], D); a = cfg["reff"] * am * cfac
        mod = Model(lambda r: nu_plummer(r, a), a, Lt)
    else:
        Lt = L_from(cfg["mV"], D); Re = cfg["reff"] * am * cfac
        mod = Model(lambda r: nu_abel(r, Re, cfg["n"]), Re, Lt)
    Mr = ups * mod.Lr * MSUN
    gas = None
    if name == "IC 1613":
        Ra, Sig, Mg = gas_profile_m(cfg)
        Mcyl = cumtrapz0(Sig * 2 * math.pi * Ra, Ra); Mcyl = Mcyl * (Mg * MSUN / Mcyl[-1])
        Mr = Mr + np.interp(mod.r, Ra, Mcyl, left=0.0, right=Mcyl[-1])
        gas = (Ra, Sig, Mg)
    return mod, Mr, ups, Lt, am, cfac, gas

def data_for(cfg):
    if cfg["data"] == "geha":
        x, vr, e = geha_vrms(cfg["name"])
    elif cfg["data"] == "muse":
        x, vr, e = muse_vrms()
    else:
        x, s, es, *_ = FNX; vr, e = s.copy(), es.copy()
    keep = x <= cfg["xmax"] + 1e-9
    if cfg.get("drop") == "F1": keep &= x > 1
    if cfg.get("drop") == "F3": keep &= x < 5
    if cfg.get("nbins_keep"): keep &= np.arange(len(x)) < cfg["nbins_keep"]
    return x[keep], vr[keep], e[keep]

def predict(cfg, law, foot, ups_scale=1.0):
    mod, Mr, ups, Lt, am, cfac, gas = build(cfg, ups_scale)
    cut = CUT[cfg["host"]] / (cfg["dhost"] * KPC) ** 2 if (cfg["host"] and law == "B") else None
    g, rJ = g_profile(mod.r, Mr, law, foot, cut)
    x, O, e = data_for(cfg)
    R = np.maximum(x, 0.02) * am * cfac
    return O, e, jeans_vrms(mod, Mr, g, cfg["beta"], R), x, rJ, ups

def fit_level(O, e, Pm):
    w = (2 * O * e) ** 2
    s = np.sum(O ** 2 * Pm ** 2 / w) / np.sum(Pm ** 4 / w); vs = 1 / np.sum(Pm ** 4 / w)
    chi_s = float(np.sum((O - math.sqrt(s) * Pm) ** 2 / e ** 2)); N = len(O)
    st = math.sqrt(vs) / (s * math.log(10))
    if N > 1 and chi_s / (N - 1) > 1: st *= math.sqrt(chi_s / (N - 1))
    return math.log10(s), st, chi_s, N

def evaluate(cfg, law, foot, mut=None):
    O, e, Pm, x, rJ, ups = predict(cfg, law, foot)
    if mut == "shuffle":
        O = O[np.random.default_rng(7).permutation(len(O))]
    if mut == "x1.5": O = O * 1.5
    d, st, chi_s, N = fit_level(O, e, Pm)
    chi_fix = float(np.sum((O - Pm) ** 2 / e ** 2))
    # derivatives for the systematic terms
    h = 0.05
    def dlev(c2, us=1.0):
        O2, e2, P2, *_ = predict(c2, law, foot, us)
        if mut == "shuffle": O2 = O2[np.random.default_rng(7).permutation(len(O2))]
        if mut == "x1.5": O2 = O2 * 1.5
        return fit_level(O2, e2, P2)[0]
    kU = (dlev(cfg, 10 ** h) - dlev(cfg, 10 ** -h)) / (2 * h)
    cp = dict(cfg); cp["D"] = cfg["D"] * 10 ** h; cm = dict(cfg); cm["D"] = cfg["D"] * 10 ** -h
    kD = (dlev(cp) - dlev(cm)) / (2 * h)
    sD = cfg["eD"] / (cfg["D"] * math.log(10))
    s = math.sqrt(st ** 2 + (kU * UPS_PRIOR) ** 2 + (kD * sD) ** 2)
    p_shape = float(CHI2.sf(chi_s, N - 1)) if N > 1 else 1.0
    return dict(Delta=d, s=s, stat=st, kU=kU, kD=kD, chi_fix=chi_fix, chi_shape=chi_s, N=N, p_shape=p_shape,
                pred=[float(v) for v in Pm], obs=[float(v) for v in O], err=[float(v) for v in e], x=[float(v) for v in x],
                rJ_kpc=(rJ / KPC if rJ else None), ups=ups)

def word(ev, ka_ok=True):
    lo = ev["Delta"] + 2 * ev["s"] < 0; hi = ev["Delta"] - 2 * ev["s"] > 0
    if not ka_ok: return "NO VERDICT"
    if lo: return "STILL FAILS LOW"
    if hi: return "FAILS HIGH"
    if 2 * ev["s"] > 0.5: return "NO VERDICT"
    if ev["p_shape"] < 1e-3: return "NO VERDICT"
    return "PASSES"
# ------------------------------------------------------------------------------------------- copied from LGJ1 (end)

# =============================================================================== ICD1 (new code)
from scipy.optimize import nnls
from scipy.special import ellipk, ellipe
from scipy.interpolate import RegularGridInterpolator
KIRBY = os.path.join(REPO, "_external_data", "icd1", "kirby2014", "table2.tsv")
AMEND = {"gas": "rings"}            # A1 switch (see AMENDMENTS.md); "mge" = the frozen Gaussian gas expansion

def sexa(ra, de):
    h, m, s = [float(v) for v in ra.split()]; d = de.strip(); sg = -1 if d.startswith("-") else 1
    dd, dm, ds = [abs(float(v)) for v in d.replace("+", "").replace("-", "").split()]
    return 15 * (h + m / 60 + s / 3600), sg * (dd + dm / 60 + ds / 3600)
def sky_xy(ra, de, ra0, de0, pa):
    """tangent-plane offsets (arcmin) rotated to the major axis (x') and minor axis (y'); PA north through east."""
    xi = (np.asarray(ra) - ra0) * math.cos(math.radians(de0)) * 60; eta = (np.asarray(de) - de0) * 60
    p = math.radians(pa)
    return xi * math.sin(p) + eta * math.cos(p), -xi * math.cos(p) + eta * math.sin(p)

# ------------------------------------------------------------------ MGE
def mge_fit(prof, rs, n=36, lo=0.003, hi=6.0, absw=False):
    R = np.logspace(math.log10(lo * rs * 2), math.log10(hi * rs * 0.7), 500)
    s = np.logspace(math.log10(lo * rs), math.log10(hi * rs), n)
    y = prof(R)
    w = np.full(len(R), 1 / np.max(y)) if absw else 1 / y
    A = np.exp(-0.5 * (R[:, None] / s[None, :]) ** 2) * w[:, None]
    a, _ = nnls(A, y * w)
    k = a > 0
    return s[k], a[k]
def mge_sigma(R, s, a):
    return np.sum(a[None, :] * np.exp(-0.5 * (np.asarray(R)[:, None] / s[None, :]) ** 2), axis=1)
def _unodes():
    edges = [0, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97, 0.99, 0.997, 0.999, 0.9997, 0.9999, 0.99997, 1.0]
    x, w = np.polynomial.legendre.leggauss(12); U, W = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        U.append(0.5 * (b - a) * x + 0.5 * (a + b)); W.append(0.5 * (b - a) * w)
    return np.concatenate(U), np.concatenate(W)
UQ, WQ = _unodes()
def mge_field(R, z, s, M, q):
    """Newtonian dPhi/dR, dPhi/dz (positive = pull toward the centre / plane) of oblate Gaussians (Cappellari 2008 form)."""
    R = np.asarray(R, float).ravel(); z = np.abs(np.asarray(z, float).ravel())
    gR = np.zeros(len(R)); gz = np.zeros(len(R)); C = math.sqrt(2 / math.pi) * G
    for sj, Mj, qj in zip(s, M, q):
        den = 1 - (1 - qj * qj) * UQ ** 2
        for c0 in range(0, len(R), 4000):
            Rc = R[c0:c0 + 4000, None]; zc = z[c0:c0 + 4000, None]
            H = np.exp(-UQ[None, :] ** 2 / (2 * sj * sj) * (Rc * Rc + zc * zc / den[None, :])) / np.sqrt(den)[None, :]
            gR[c0:c0 + 4000] += C * Mj / sj ** 3 * Rc[:, 0] * np.sum(H * (UQ ** 2 * WQ)[None, :], axis=1)
            gz[c0:c0 + 4000] += C * Mj / sj ** 3 * zc[:, 0] * np.sum(H * (UQ ** 2 * WQ / den)[None, :], axis=1)
    return gR, gz
def ring_field(R, z, a, m, h, soft):
    """A1: gas as rings (radius a, mass m) with a Gaussian vertical spread h (Gauss-Hermite, 7 nodes); elliptic integrals."""
    R = np.asarray(R, float).ravel(); z = np.asarray(z, float).ravel(); Rr = np.maximum(R, 1e-6 * soft)
    xh, wh = np.polynomial.hermite_e.hermegauss(7); wh = wh / math.sqrt(2 * math.pi)
    gR = np.zeros(len(R)); gz = np.zeros(len(R))
    for xk, wk in zip(xh, wh):
        zz = z - h * xk
        for c0 in range(0, len(R), 2000):
            Rc = Rr[c0:c0 + 2000, None]; zc = zz[c0:c0 + 2000, None]; A = a[None, :]
            S2 = (Rc + A) ** 2 + zc * zc + soft * soft; D2 = (A - Rc) ** 2 + zc * zc + soft * soft
            k2 = np.clip(4 * A * Rc / S2, 0, 1 - 1e-12); K = ellipk(k2); E = ellipe(k2); sq = np.sqrt(S2)
            gR[c0:c0 + 2000] += wk * np.sum(G * m[None, :] / (math.pi * Rc * sq) * (K - (A * A - Rc * Rc + zc * zc + soft * soft) / D2 * E), axis=1)
            gz[c0:c0 + 2000] += wk * np.sum(2 * G * m[None, :] * zc * E / (math.pi * D2 * sq), axis=1)
    return gR, gz

# ------------------------------------------------------------------ objects
IC_C = (16.1991667, 2.1177778); IC_HI_C = sexa("01 04 50.2", "+02 08 26")
MUSE_POS = [sexa("01 04 49.00", "+02 07 15.9"), sexa("01 04 40.70", "+02 04 45.6"), sexa("01 04 29.42", "+02 03 35.6")]
N6822_C = (296.2358333, -14.78916667)

def icfg(name):
    if name == "IC 1613":
        return dict(name=name, D=731.14, eD=14.0, phot="exp", rh=7.57, n=1.0, mV=-15.12 + 5 * math.log10(731.14e3 / 10),
                    eps=0.20, pa=90.49, cen=IC_C, Z=-1.31, bz=0.0, q=0.45, model="A", host=None, dhost=None,
                    data="muse", gas="lvd", qgas=0.15, drop=None, rot=0.0, place="sky")
    if name == "IC 1613 Kirby":
        c = icfg("IC 1613"); c.update(name=name, data="kirby_ic"); return c
    if name == "NGC 185":
        return dict(name=name, D=616.0, eD=26.0, phot="sersic", rh=2.94, n=1.78, mV=-15.5 + 5 * math.log10(620e3 / 10),
                    eps=0.22, pa=45.9, cen=None, Z=-1.31, bz=0.0, q=0.45, model="A", host="M31", dhost=154.95,
                    data="geha", gas=None, qgas=0.15, xmax=99, place="sky")
    if name == "Fornax":
        return dict(name=name, D=142.56, eD=3.2, phot="plummer", rh=19.9, n=None, mV=-13.39 + 5 * math.log10(142.56e3 / 10),
                    eps=0.29, pa=42.7, cen=FNX_C, Z=-1.31, bz=0.0, q=0.45, model="A", host="MW", dhost=144.59,
                    data="fornax", gas=None, qgas=0.15, nbins_keep=None, place="sky")
    if name == "NGC 6822":
        return dict(name=name, D=570.16, eD=13.0, phot="sersic", rh=11.95, n=0.73, mV=-15.68 + 5 * math.log10(570.16e3 / 10),
                    eps=0.28, pa=66.88, cen=N6822_C, Z=-1.31, bz=0.0, q=0.45, model="A", host=None, dhost=None,
                    data="kirby_6822", gas="exp", gscale=2.0, qgas=0.15, nbins_keep=None, place="sky")

def incl_from(qp, q):
    """oblate: q'^2 = cos^2 i + q^2 sin^2 i."""
    if q >= qp: return None
    return math.degrees(math.acos(math.sqrt((qp * qp - q * q) / (1 - q * q))))

def sky_profile(cfg):
    if cfg["phot"] == "plummer": return (lambda R: (1 + (R / 1.0) ** 2) ** -2), 1.0     # in units of r_h (Plummer a = r_h)
    n = cfg["n"]; b = b_n(n); return (lambda R: np.exp(-b * R ** (1 / n))), 1.0         # Sersic in units of r_h

MGE_CACHE = {}
def stellar_mge(cfg):
    key = (cfg["phot"], cfg["n"])
    if key not in MGE_CACHE:
        prof, rs = sky_profile(cfg); MGE_CACHE[key] = mge_fit(prof, rs)
    return MGE_CACHE[key]

class Body:
    """axisymmetric stars (+ gas) at distance D for given intrinsic q (or spherical if q >= q')."""
    def __init__(self, cfg, sph=False):
        self.cfg = cfg; D = cfg["D"]; self.am = D * KPC * ARCMIN
        qp = 1.0 if sph else 1 - cfg["eps"]
        if sph: self.inc = 90.0; qi = 1.0
        else:
            self.inc = incl_from(qp, cfg["q"]); qi = cfg["q"]
        self.qp = qp; self.qi = qi
        s_u, a_u = stellar_mge(cfg)
        self.s = s_u * cfg["rh"] * self.am                              # metres (major axis)
        Lj = 2 * math.pi * a_u * (s_u * cfg["rh"]) ** 2 * qp            # relative sky luminosity
        Ltot = L_from(cfg["mV"], D)
        self.L = Lj / Lj.sum() * Ltot                                   # Lsun
        self.qj = np.full(len(self.s), qi)
        self.rh_m = cfg["rh"] * self.am
        # gas
        self.gas = None
        if cfg.get("gas") and not sph:
            self.gas = gas_rings(cfg)
        elif cfg.get("gas") and sph:
            self.gas = "sph"
        self.sphgas = None
        if self.gas == "sph":
            Ra, Sig, Mg = gas_profile_m(cfg)
            Mcyl = cumtrapz0(Sig * 2 * math.pi * Ra, Ra); Mcyl = Mcyl * (Mg * MSUN / Mcyl[-1]); self.sphgas = (Ra, Mcyl)
        # JAM grid
        Rs = 0.02 * self.rh_m; Rmax = 40 * self.rh_m
        self.Rs, self.zs = Rs, 0.01 * self.rh_m * max(qi, 0.05) / 0.45 if not sph else Rs
        self.rho = np.linspace(0, math.asinh(Rmax / Rs), 170); self.Rg = Rs * np.sinh(self.rho)
        self.zeta = np.linspace(0, math.asinh(Rmax / self.zs), 170); self.zg = self.zs * np.sinh(self.zeta)
        RR, ZZ = np.meshgrid(self.Rg, self.zg, indexing="ij"); self.RR, self.ZZ = RR, ZZ
        gR, gz = mge_field(RR, ZZ, self.s, self.L * MSUN, self.qj)          # per unit Upsilon
        self.gRs, self.gzs = gR.reshape(RR.shape), gz.reshape(RR.shape)
        if isinstance(self.gas, dict):
            gR2, gz2 = ring_field(RR, ZZ, self.gas["a"], self.gas["m"], self.gas["h"], self.gas["soft"])
            self.gRg, self.gzg = gR2.reshape(RR.shape), gz2.reshape(RR.shape)
        elif self.gas == "sph":
            r = np.sqrt(RR ** 2 + ZZ ** 2); Mr = np.interp(r, self.sphgas[0], self.sphgas[1], left=0.0, right=self.sphgas[1][-1])
            g = G * Mr / np.maximum(r, 1e-3 * Rs) ** 2
            self.gRg, self.gzg = g * RR / np.maximum(r, 1e-3 * Rs), g * ZZ / np.maximum(r, 1e-3 * Rs)
        else:
            self.gRg = np.zeros_like(RR); self.gzg = np.zeros_like(RR)
        nu = np.zeros_like(RR)
        for sj, Lj_, qj in zip(self.s, self.L, self.qj):
            nu += Lj_ / ((2 * math.pi) ** 1.5 * sj ** 3 * qj) * np.exp(-(RR ** 2 + ZZ ** 2 / qj ** 2) / (2 * sj * sj))
        self.nu = nu
        # in-plane (z = 0) quantities for Model B
        self.Sig_s = np.array([np.sum(self.L / (2 * math.pi * self.s ** 2) * np.exp(-R * R / (2 * self.s ** 2))) for R in self.Rg])  # Lsun/m^2 face-on
        self.Sig_g = np.zeros_like(self.Rg)
        if isinstance(self.gas, dict):
            self.Sig_g = np.interp(self.Rg, self.gas["Ra"], self.gas["Sig"], left=self.gas["Sig"][0], right=0.0)

def gas_rings(cfg):
    if cfg["name"].startswith("IC 1613"):
        Ra, Sig, Mg = gas_profile_m(cfg)
    else:   # NGC 6822: exponential face-on gas disc
        D = cfg["D"]; Mg = 1.33 * 2.356e5 * (D / 1e3) ** 2 * 2619.0
        Rd = cfg["rh"] * D * KPC * ARCMIN / 1.678 * cfg["gscale"]
        Ra = np.linspace(0.0, 8 * Rd, 200); Sig = Mg * MSUN / (2 * math.pi * Rd * Rd) * np.exp(-Ra / Rd)
    nr = 300; edges = np.linspace(0, Ra[-1], nr + 1); a = 0.5 * (edges[1:] + edges[:-1])
    Mc = cumtrapz0(Sig * 2 * math.pi * Ra, Ra); m = np.diff(np.interp(edges, Ra, Mc)); m = m * (Mg * MSUN / m.sum())   # mass-conserving rings
    Mcum = np.cumsum(m); Rhalf = np.interp(0.5 * Mcum[-1], Mcum, a)
    return dict(a=a, m=m, h=cfg["qgas"] * Rhalf, soft=0.25 * (edges[1] - edges[0]), edges=edges, Ra=Ra, Sig=Sig, Mg=Mg, Rhalf=Rhalf)

# ------------------------------------------------------------------ laws on the axisymmetric field
def apply_law(gR, gz, law, foot, cut_info=None, RR=None, ZZ=None):
    if law == "N": return gR, gz
    a0 = A0_MOND if law == "M" else A0[foot]
    gm = np.hypot(gR, gz); f = np.where(gm > 0, g_law(gm, a0) / np.maximum(gm, 1e-300), 1.0)
    GR, GZ = gR * f, gz * f
    if cut_info is not None and cut_info[0] is not None:
        rJ, P = cut_info; r = np.sqrt(RR ** 2 + ZZ ** 2); out = r > rJ
        add = P * rJ ** 2 / np.maximum(r, 1e-300) ** 2
        GR = np.where(out, gR + add * RR / np.maximum(r, 1e-300), GR); GZ = np.where(out, gz + add * ZZ / np.maximum(r, 1e-300), GZ)
    return GR, GZ

def cut_for(cfg, law, foot, ups):
    if law != "B" or not cfg.get("host"): return None
    c = base_cfg(cfg["name"]); c.update(geom="major", D=cfg["D"], Z=cfg["Z"])
    mod, Mr, *_ = build(c, ups / UPS[cfg["name"]][cfg["Z"]])
    cut = CUT[cfg["host"]] / (cfg["dhost"] * KPC) ** 2
    g, rJ = g_profile(mod.r, Mr, "B", foot, cut)
    if rJ is None: return None
    gN = G * Mr / mod.r ** 2; gi = g_law(gN, A0[foot])
    return (rJ, float(np.interp(rJ, mod.r, gi - gN)))

# ------------------------------------------------------------------ Model A (JAM-type) and Model B
def jam(body, ups, law, foot, bz):
    cfg = body.cfg; b = 1 / (1 - bz)
    gRN = ups * body.gRs + body.gRg; gzN = ups * body.gzs + body.gzg
    gR, gz = apply_law(gRN, gzN, law, foot, cut_for(cfg, law, foot, ups), body.RR, body.ZZ)
    nu = body.nu; f = nu * gz; zg = body.zg
    seg = 0.5 * (f[:, 1:] + f[:, :-1]) * np.diff(zg)[None, :]
    nsz = np.zeros_like(f); nsz[:, :-1] = np.cumsum(seg[:, ::-1], axis=1)[:, ::-1]
    dn = np.gradient(nsz, body.Rg, axis=0) * body.Rg[:, None]
    nvp = b * (nsz + dn) + body.RR * nu * gR
    return dict(nu=nu, nsz=nsz, nvp=nvp, b=b)

def project(body, J, xs, ys):
    """V_rms^2 and kappa = 1 mean |V| at sky points (metres, x' along the line of nodes)."""
    i = math.radians(body.inc); si, ci = math.sin(i), math.cos(i)
    S0 = 0.01 * body.rh_m; t = np.linspace(-math.asinh(40 * body.rh_m / S0), math.asinh(40 * body.rh_m / S0), 1601); s = S0 * np.sinh(t)
    pts_r = (body.rho, body.zeta)
    I = {k: RegularGridInterpolator(pts_r, J[k], bounds_error=False, fill_value=0.0) for k in ("nu", "nsz", "nvp")}
    out_v2, out_vm = [], []
    for c0 in range(0, len(xs), 50):
        X = np.asarray(xs[c0:c0 + 50])[:, None] * np.ones((1, len(s))); Yp = np.asarray(ys[c0:c0 + 50])[:, None]
        Y = Yp * ci - s[None, :] * si; Z = Yp * si + s[None, :] * ci
        R = np.hypot(X, Y); c2 = np.where(R > 0, X * X / np.maximum(R * R, 1e-300), 1.0)
        P = np.stack([np.arcsinh(R / body.Rs).ravel(), np.arcsinh(np.abs(Z) / body.zs).ravel()], axis=1)
        nu = I["nu"](P).reshape(R.shape); nsz = I["nsz"](P).reshape(R.shape); nvp = I["nvp"](P).reshape(R.shape)
        num = si * si * (J["b"] * nsz * (1 - c2) + nvp * c2) + ci * ci * nsz
        den = np.trapz(nu, s, axis=1)
        out_v2.append(np.trapz(num, s, axis=1) / den)
        vm = np.sqrt(np.maximum(nvp - J["b"] * nsz, 0) * np.maximum(nu, 0))       # nu * v_phi_mean
        cosphi = np.where(R > 0, X / np.maximum(R, 1e-300), 0.0)
        out_vm.append(np.abs(np.trapz(vm * cosphi * si, s, axis=1)) / den)
    return np.concatenate(out_v2), np.concatenate(out_vm)

def model_b(body, ups, law, foot, bz, xs, ys):
    cfg = body.cfg; b = 1 / (1 - bz); i = math.radians(body.inc)
    gRN = ups * body.gRs[:, 0] + body.gRg[:, 0]
    Sig = ups * body.Sig_s * MSUN + body.Sig_g; gzN = 2 * math.pi * G * Sig
    gm = np.hypot(gRN, gzN)
    if law == "N": fac = np.ones_like(gm); gRl = gRN
    else:
        a0 = A0_MOND if law == "M" else A0[foot]
        fac = g_law(gm, a0) / gm; gRl = g_law(gRN, a0)
    Rd = body.rh_m / 1.678; hz = cfg["q"] * Rd
    sz2 = 1.5 * math.pi * G * fac * Sig * hz; sR2 = b * sz2
    Vc2 = body.Rg * gRl
    trc = body.Sig_s * sR2
    dl = np.gradient(np.log(np.maximum(trc, 1e-300)), np.log(np.maximum(body.Rg, 1e-300)))
    vp2 = Vc2 + sR2 * (1 + dl)
    X = np.asarray(xs); Y = np.asarray(ys) / math.cos(i); R = np.hypot(X, Y); c2 = np.where(R > 0, X * X / np.maximum(R * R, 1e-300), 1.0)
    f = lambda arr: np.interp(R, body.Rg, arr)
    return math.cos(i) ** 2 * f(sz2) + math.sin(i) ** 2 * (f(sR2) * (1 - c2) + f(vp2) * c2)

# ------------------------------------------------------------------ data with sky positions
def ml_mean_disp(v, e):
    sg, es = ml_disp(v, e); w = 1 / (sg * sg + e * e); mu = np.sum(w * v) / np.sum(w)
    return mu, math.sqrt(1 / np.sum(w)), sg, es
def kirby_members(gal):
    out = []
    for l in open(KIRBY):
        if l.startswith("#") or not l.strip(): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 10 or f[1].strip() != gal or f[8].strip() != "Y": continue
        try: v, e = float(f[6]), float(f[7])
        except ValueError: continue
        ra, de = sexa(f[3], f[4]); out.append((ra, de, v, e))
    return np.array(out)
def binned_kirby(cfg, nb, vsys=None):
    K = kirby_members("IC1613" if cfg["name"].startswith("IC 1613") else "NGC6822")
    xp, yp = sky_xy(K[:, 0], K[:, 1], cfg["cen"][0], cfg["cen"][1], cfg["pa"])
    rell = np.sqrt(xp ** 2 + (yp / (1 - cfg["eps"])) ** 2)
    v, e = K[:, 2], K[:, 3]
    if vsys is None: vsys = ml_mean_disp(v, e)[0]
    order = np.argsort(rell); groups = np.array_split(order, nb); rows = []
    for g_ in groups:
        mu, emu, sg, es = ml_mean_disp(v[g_], e[g_]); V = mu - vsys
        vr = math.sqrt(V * V + sg * sg); er = math.sqrt((V * emu) ** 2 + (sg * es) ** 2) / vr
        rows.append(dict(idx=g_, x=float(np.median(rell[g_])), V=V, sig=sg, vr=vr, e=er, xp=xp[g_], yp=yp[g_], n=len(g_)))
    return rows, vsys, len(v)
def fornax_xy():
    """LGJ1's Fornax member selection (copied logic) returning sky positions too."""
    v, ev, rell = fornax_members()
    # re-derive positions with the identical selection: rerun the same filter and keep ra/dec
    rows = {}
    for line in gzip.open(os.path.join(DATA, "walker2023", "m2fshi.dat.gz"), "rt"):
        if line[12:28].strip() != "Fornax_1": continue
        def F(a, b):
            try: return float(line[a - 1:b])
            except: return None
        gaia = line[71:90].strip(); key = gaia if gaia else line[29:64].strip()
        gn = F(689, 690); vm = F(700, 706); ev_ = F(708, 711); lg = F(754, 758)
        if key in rows or vm is None or ev_ is None or gn is None or gn < 1: continue
        rows[key] = dict(ra=F(234, 248), de=F(250, 264), v=vm, ev=ev_, logg=lg, pmra=F(188, 195), pmde=F(197, 204),
                         epa=F(206, 210), epd=F(212, 216), plx=F(218, 224), eplx=F(226, 232),
                         fchi=line[845:846], fc=line[847:848], fvar=line[849:850])
    S = []
    for k, r in rows.items():
        if r["ev"] >= 5 or r["logg"] is None or r["logg"] >= 4.0: continue
        if r["fchi"] == "1" or r["fc"] == "1" or r["fvar"] == "1": continue
        if r["pmra"] is not None and r["epa"] is not None and r["pmde"] is not None:
            if abs(r["pmra"] - 0.381) > 3 * math.hypot(r["epa"], 0.05) or abs(r["pmde"] + 0.358) > 3 * math.hypot(r["epd"], 0.05): continue
        if r["plx"] is not None and r["eplx"] and r["plx"] > 3 * r["eplx"]: continue
        S.append(r)
    vv = np.array([r["v"] for r in S]); keep = np.abs(vv - 55) < 40
    for _ in range(10):
        mu = np.mean(vv[keep]); sd = np.std(vv[keep]); k2 = np.abs(vv - mu) < 3 * sd
        if np.all(k2 == keep): break
        keep = k2
    S = [s for s, k in zip(S, keep) if k]
    ra = np.array([s["ra"] for s in S]); de = np.array([s["de"] for s in S])
    xp, yp = sky_xy(ra, de, FNX_C[0], FNX_C[1], FNX_PA)
    re2 = np.sqrt(xp ** 2 + (yp / (1 - FNX_E)) ** 2)
    assert len(re2) == len(rell) and np.allclose(np.sort(re2), np.sort(rell))
    order = np.argsort(re2); groups = np.array_split(order, 8)
    return [dict(idx=g_, xp=xp[g_], yp=yp[g_], x=float(np.median(re2[g_]))) for g_ in groups]

DATA_CACHE = {}
def icd_data(cfg):
    """returns list of bins: dict(O, e, xs_arcmin, ys_arcmin (arrays of points averaged in V_rms^2), x (radius label))."""
    d = cfg["data"]; rot = math.radians(cfg.get("rot", 0.0))
    if d == "muse":
        x, vr, e = muse_vrms()
        cen = IC_HI_C if cfg.get("cen_hi") else cfg["cen"]
        bins = []
        for k, (ra, de) in enumerate(MUSE_POS):
            xp, yp = sky_xy(np.array([ra]), np.array([de]), cen[0], cen[1], cfg["pa"])
            if cfg.get("place") == "point": xp, yp = np.array([x[k]]), np.array([0.0])
            if rot: xp, yp = xp * math.cos(rot) - yp * math.sin(rot), xp * math.sin(rot) + yp * math.cos(rot)
            bins.append(dict(O=vr[k], e=e[k], xs=xp, ys=yp, x=x[k]))
        if cfg.get("drop") == "F1": bins = bins[1:]
        if cfg.get("drop") == "F3": bins = bins[:-1]
        return bins
    if d == "geha":
        x, vr, e = geha_vrms(cfg["name"]); keep = x <= cfg.get("xmax", 99) + 1e-9
        return [dict(O=vr[k], e=e[k], xs=np.array([x[k]]), ys=np.array([0.0]), x=x[k]) for k in np.where(keep)[0]]
    if d == "fornax":
        if "fnx" not in DATA_CACHE: DATA_CACHE["fnx"] = fornax_xy()
        G8 = DATA_CACHE["fnx"]; x, s, es, *_ = FNX
        bins = []
        for k, gb in enumerate(G8):
            xs, ys = (np.array([gb["x"]]), np.array([0.0])) if cfg.get("place") == "point" else (gb["xp"], gb["yp"])
            bins.append(dict(O=s[k], e=es[k], xs=xs, ys=ys, x=x[k]))
        if cfg.get("nbins_keep"): bins = bins[:cfg["nbins_keep"]]
        return bins
    if d in ("kirby_ic", "kirby_6822"):
        key = (d, cfg["pa"], cfg["eps"])
        if key not in DATA_CACHE:
            DATA_CACHE[key] = binned_kirby(cfg, 3 if d == "kirby_ic" else 4, -230.9 if d == "kirby_ic" else None)
        rows = DATA_CACHE[key][0]
        bins = [dict(O=r["vr"], e=r["e"], xs=r["xp"], ys=r["yp"], x=r["x"], V=r["V"], sig=r["sig"], n=r["n"]) for r in rows]
        if cfg.get("nbins_keep"): bins = bins[:cfg["nbins_keep"]]
        return bins

# ------------------------------------------------------------------ prediction / evaluation
BODY_CACHE = {}
def get_body(cfg):
    sph = cfg.get("place") == "point"
    key = (cfg["name"].replace(" Kirby", ""), round(cfg["D"], 6), cfg["q"], cfg["eps"], cfg.get("gas"), cfg.get("qgas"), cfg.get("gscale"), sph,
           cfg["phot"], cfg["rh"], cfg["n"], cfg["mV"])
    if key not in BODY_CACHE:
        if len(BODY_CACHE) > 90: BODY_CACHE.pop(next(iter(BODY_CACHE)))
        BODY_CACHE[key] = Body(cfg, sph=sph)
    return BODY_CACHE[key]

def predict_icd(cfg, law, foot, ups_scale=1.0):
    body = get_body(cfg); ups = UPS[cfg["name"].replace(" Kirby", "")][cfg["Z"]] * ups_scale
    bins = icd_data(cfg); am = body.am
    O = np.array([b_["O"] for b_ in bins]); e = np.array([b_["e"] for b_ in bins])
    if cfg["model"] == "A":
        J = jam(body, ups, law, foot, cfg["bz"])
        allx = np.concatenate([b_["xs"] for b_ in bins]) * am; ally = np.concatenate([b_["ys"] for b_ in bins]) * am
        v2, vm = project(body, J, allx, ally)
    else:
        allx = np.concatenate([b_["xs"] for b_ in bins]) * am; ally = np.concatenate([b_["ys"] for b_ in bins]) * am
        v2 = model_b(body, ups, law, foot, cfg["bz"], allx, ally); vm = np.full(len(v2), np.nan)
    P, VM, k = [], [], 0
    for b_ in bins:
        n = len(b_["xs"]); P.append(math.sqrt(max(np.mean(v2[k:k + n]), 0)) / 1e3); VM.append(np.mean(vm[k:k + n]) / 1e3); k += n
    return O, e, np.array(P), np.array([b_["x"] for b_ in bins]), np.array(VM), body

def evaluate_icd(cfg, law, foot, mut=None):
    def obs(O):
        return O * 1.5 if mut == "x1.5" else O
    O, e, Pm, x, VM, body = predict_icd(cfg, law, foot)
    O = obs(O)
    d, st, chi_s, N = fit_level(O, e, Pm)
    h = 0.05
    def dlev(c2, us=1.0):
        O2, e2, P2, *_ = predict_icd(c2, law, foot, us); return fit_level(obs(O2), e2, P2)[0]
    kU = (dlev(cfg, 10 ** h) - dlev(cfg, 10 ** -h)) / (2 * h)
    cp = dict(cfg); cp["D"] = cfg["D"] * 10 ** h; cm = dict(cfg); cm["D"] = cfg["D"] * 10 ** -h
    kD = (dlev(cp) - dlev(cm)) / (2 * h)
    sD = cfg["eD"] / (cfg["D"] * math.log(10))
    s = math.sqrt(st ** 2 + (kU * UPS_PRIOR) ** 2 + (kD * sD) ** 2)
    p_shape = float(CHI2.sf(chi_s, N - 1)) if N > 1 else 1.0
    return dict(Delta=d, s=s, stat=st, kU=kU, kD=kD, chi_shape=chi_s, N=N, p_shape=p_shape, inc=body.inc,
                pred=[float(v) for v in Pm], obs=[float(v) for v in O], err=[float(v) for v in e], x=[float(v) for v in x],
                vmean_k1=[float(v) for v in VM])

# ------------------------------------------------------------------ known answers
def icd_known_answers():
    from scipy.special import erf
    ka = {}
    # KA1 MGE fits
    worst = {}
    for nm, c in (("exp", dict(phot="sersic", n=1.0)), ("sersic 1.78", dict(phot="sersic", n=1.78)),
                  ("sersic 0.73", dict(phot="sersic", n=0.73)), ("plummer", dict(phot="plummer", n=None))):
        prof, rs = sky_profile(c); s, a = stellar_mge(c)
        R = np.logspace(math.log10(0.05), math.log10(4), 200)
        worst[nm] = float(np.max(np.abs(mge_sigma(R, s, a) / prof(R) - 1)))
    ka["KA1"] = max(worst.values()); ka["KA1_detail"] = worst
    # KA1 gas, frozen MGE form (non-negative Gaussians, absolute weights) on IC 1613's map profile: enclosed-mass curve
    Ra, Sig, Mg = gas_profile_m(icfg("IC 1613")); kp = KPC
    sg, ag = mge_fit(lambda R: np.interp(R, Ra / kp, Sig), 1.0, n=24, lo=0.02, hi=4.0, absw=True)
    Mc = cumtrapz0(Sig * 2 * math.pi * Ra, Ra); Mc = Mc * (Mg * MSUN / Mc[-1])
    gr = gas_rings(icfg("IC 1613")); E = gr["edges"][1:]; ok = E >= 0.3 * kp
    Mmap = np.interp(E, Ra, Mc)
    Mm = np.array([np.sum(ag * 2 * math.pi * sg ** 2 * kp ** 2 * (1 - np.exp(-0.5 * (r / kp / sg) ** 2))) for r in E]); Mm *= Mg * MSUN / Mm[-1]
    ka["KA1_gas_frozen_MGE"] = float(np.max(np.abs(Mm / Mmap - 1)[ok]))
    Mr_ring = np.cumsum(gr["m"])
    ka["KA1_gas_rings"] = max(abs(gr["m"].sum() / (Mg * MSUN) - 1), float(np.max(np.abs(Mr_ring / Mmap - 1)[ok])))
    # KA2 spherical MGE field
    c = dict(phot="sersic", n=1.0); s, a = stellar_mge(c); s = s * KPC; M = a * s ** 2; M = M / M.sum() * 1e8 * MSUN
    r = np.logspace(math.log10(0.05), math.log10(10), 40) * KPC
    gR, gz = mge_field(r, np.zeros_like(r), s, M, np.ones(len(s)))
    Menc = np.array([np.sum(M * (erf(ri / s / math.sqrt(2)) - math.sqrt(2 / math.pi) * ri / s * np.exp(-0.5 * (ri / s) ** 2))) for ri in r])
    ka["KA2"] = float(np.max(np.abs(gR / (G * Menc / r ** 2) - 1)))
    # KA3 thin-disc limit (stars MGE at q = 0.02) and the A1 ring sum, vs Freeman
    Rd = 1.0 * KPC; sx, ax = mge_fit(lambda R: np.exp(-R), 1.0, lo=0.005, hi=12.0); sx = sx * Rd
    Mx = ax * sx ** 2; Mx = Mx / Mx.sum() * 1e8 * MSUN
    Re_ = np.array([0.5, 1, 2, 3, 5]) * Rd
    gR, _ = mge_field(Re_, np.zeros(5), sx, Mx, np.full(len(sx), 0.02))
    ka["KA3"] = float(np.max(np.abs(gR / g_freeman(Re_, 1e8 * MSUN, Rd) - 1)))
    a_ = (np.arange(300) + 0.5) * 12 / 300 * Rd; m_ = np.exp(-a_ / Rd) * a_; m_ = m_ / m_.sum() * 1e8 * MSUN
    gR2, _ = ring_field(Re_, np.zeros(5), a_, m_, 1e-3 * Rd, 0.25 * 12 / 300 * Rd)
    ka["KA3_rings"] = float(np.max(np.abs(gR2 / g_freeman(Re_, 1e8 * MSUN, Rd) - 1)))
    # KA4 spherical limit, stars only, vs LGJ1 spherical Jeans
    worst4 = 0.0
    cfg = icfg("IC 1613"); cfg.update(gas=None, place="point")
    body = Body(cfg, sph=True); am = body.am; ups = UPS["IC 1613"][-1.31]
    Re = cfg["rh"] * am; mod = Model(lambda rr: nu_abel(rr, Re, 1.0), Re, L_from(cfg["mV"], cfg["D"])); Mr = ups * mod.Lr * MSUN
    R = MUSE_X * am
    for law, foot in (("N", "canonical"), ("B", "canonical")):
        g, _ = g_profile(mod.r, Mr, law, foot, None); vS = jeans_vrms(mod, Mr, g, 0.0, R)
        J = jam(body, ups, law, foot, 0.0); v2, _ = project(body, J, R, np.zeros(3)); vA = np.sqrt(v2) / 1e3
        worst4 = max(worst4, float(np.max(np.abs(vA / vS - 1))))
        ka[f"KA4_{law}"] = dict(spherical=[float(v) for v in vS], jam=[float(v) for v in vA])
    ka["KA4"] = worst4
    # KA6 cold thin disc
    c6 = dict(name="KA6", D=1000.0, eD=0.0, phot="sersic", rh=1.678 * 1.0 / (1000 * ARCMIN), n=1.0, mV=5.0,
              eps=1 - math.sqrt(0.25 + 0.0025 * 0.75), q=0.05, gas=None, host=None, Z=-1.31)
    b6 = Body(c6); Ltot = L_from(c6["mV"], c6["D"]); upsx = 1e8 / Ltot
    J = jam(b6, upsx, "N", "canonical", 0.0); Rq = np.array([2.0 * KPC]); v2, _ = project(b6, J, Rq, np.zeros(1))
    Vc = math.sqrt(g_freeman(Rq, 1e8 * MSUN, 1.0 * KPC)[0] * Rq[0]); vexp = Vc * math.sin(math.radians(b6.inc))
    ka["KA6"] = abs(math.sqrt(v2[0]) / vexp - 1); ka["KA6_inc"] = b6.inc
    # A2: the same disc's expected V_rms including its own midplane pressure terms (thin-disc limit of the JAM formula)
    k0 = int(np.argmin(np.abs(b6.Rg - Rq[0]))); nsz0 = J["nsz"][:, 0] / np.maximum(J["nu"][:, 0], 1e-300); nvp0 = J["nvp"][:, 0] / np.maximum(J["nu"][:, 0], 1e-300)
    si = math.sin(math.radians(b6.inc)); ci = math.cos(math.radians(b6.inc))
    vA2 = math.sqrt(si * si * np.interp(Rq[0], b6.Rg, nvp0) + ci * ci * np.interp(Rq[0], b6.Rg, nsz0))
    ka["KA6_A2"] = abs(math.sqrt(v2[0]) / vA2 - 1)
    c7 = dict(c6); c7.update(q=0.02, eps=1 - math.sqrt(0.25 + 0.0004 * 0.75)); b7 = Body(c7)
    J7 = jam(b7, upsx, "N", "canonical", 0.0); v27, _ = project(b7, J7, Rq, np.zeros(1))
    ka["KA6_q002"] = abs(math.sqrt(v27[0]) / vexp - 1)
    return ka

# ------------------------------------------------------------------ brackets, words, main
def families(name):
    F = [("q", {"q 0.30": dict(q=0.30), "q 0.60": dict(q=0.60)}),
         ("beta_z", {"beta_z -0.3": dict(bz=-0.3), "beta_z +0.5": dict(bz=0.5)}),
         ("[M/H]", {"[M/H] -1.71": dict(Z=-1.71), "[M/H] -0.71": dict(Z=-0.71)})]
    if name == "IC 1613":
        F += [("D", {"D 759": dict(D=759.0)}), ("eps", {"eps 0.15": dict(eps=0.15), "eps 0.25": dict(eps=0.25)}),
              ("PA", {"PA 72 (HI kinematic axis)": dict(pa=72.0)}), ("centre", {"centre: HI (Read 2016)": dict(cen_hi=True)}),
              ("q_gas", {"q_gas 0.45": dict(qgas=0.45)}), ("gas", {"gas: Oh 2015 M_gas": dict(gas="oh"), "gas: map flux x 1.33": dict(gas="map")}),
              ("range", {"range: drop F1": dict(drop="F1"), "range: drop F3": dict(drop="F3")})]
    if name == "NGC 185":
        F += [("D", {"D 648.6 (LVD)": dict(D=648.63)}), ("range", {"range |x| <= 10'": dict(xmax=10.0), "range |x| <= 4'": dict(xmax=4.0)})]
    if name == "Fornax":
        F += [("range", {"range: inner 6 bins": dict(nbins_keep=6)})]
    if name == "NGC 6822":
        F += [("gas", {"gas scale 1 x R_d": dict(gscale=1.0), "gas scale 3 x R_d": dict(gscale=3.0)}),
              ("range", {"range: inner 3 bins": dict(nbins_keep=3)})]
    F += [("model", {"Model B (vertical equilibrium)": dict(model="B")})]
    return F

def line_of(lab, ev, w):
    return (f"  {lab:14s} Delta_J {ev['Delta']:+.3f}  s {ev['s']:.3f} (stat {ev['stat']:.3f}, kU {ev['kU']:+.2f}, kD {ev['kD']:+.2f})"
            f"  D+2s {ev['Delta']+2*ev['s']:+.3f}  shape chi2 {ev['chi_shape']:.1f}/{ev['N']} p {ev['p_shape']:.3g}  i {ev['inc']:.1f}  -> {w}")

LGJ1_A3 = {"IC 1613": (-0.509, -0.547), "NGC 185": (0.151, 0.117), "Fornax": (0.048, 0.008), "NGC 6822": (None, None)}
LAWS = [("B", "canonical"), ("B", "alt"), ("N", "canonical"), ("M", "canonical")]
LABS = {("B", "canonical"): "B canonical", ("B", "alt"): "B alt", ("N", "canonical"): "Newton", ("M", "canonical"): "MOND 1.2e-10"}

def run_object(nm, KAOK, res, mut=None):
    P(f"\n=== {nm}  (Model A, JAM-type; q {icfg(nm)['q']}, beta_z 0)")
    base = icfg(nm); oo = {}
    for law, foot in LAWS:
        lab = LABS[(law, foot)]; lw = "N" if (mut == "newton_in_B" and law == "B") else law
        ev = evaluate_icd(base, lw, foot, "x1.5" if mut == "x1.5" else None); w0 = word(ev, KAOK); ev["word"] = w0
        P(line_of(lab, ev, w0))
        if law == "B" and not mut:
            br = {}; flips = []; up, dn = {}, {}
            for fam, opts in families(nm):
                for bn, mod in opts.items():
                    c = dict(base); c.update(mod)
                    e2 = evaluate_icd(c, lw, foot); w2 = word(e2, KAOK)
                    br[bn] = dict(Delta=e2["Delta"], s=e2["s"], p_shape=e2["p_shape"], word=w2, inc=e2["inc"], pred=e2["pred"])
                    if w2 != w0: flips.append(bn)
                    P(f"      {bn:34s} Delta_J {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f} p {e2['p_shape']:.3g} i {e2['inc']:.1f} -> {w2}")
                    dd = e2["Delta"] - ev["Delta"]
                    if fam in ("range", "model"): continue
                    if dd > 0 and (fam not in up or dd > up[fam][0]): up[fam] = (dd, mod)
                    if dd < 0 and (fam not in dn or dd < dn[fam][0]): dn[fam] = (dd, mod)
            for cn, dct in (("corner: every bracket that raises Delta", up), ("corner: every bracket that lowers Delta", dn)):
                c = dict(base)
                for _, (dd, mod) in dct.items(): c.update(mod)
                if c.get("q") is not None and incl_from(1 - c["eps"], c["q"]) is None: c["q"] = 0.45
                e2 = evaluate_icd(c, lw, foot)
                P(f"      {cn:34s} Delta_J {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f}  ({', '.join(sorted(dct))})")
                ev[cn] = dict(Delta=e2["Delta"], s=e2["s"])
            ev["brackets"] = br; ev["flips"] = flips; ev["final"] = w0 + (", FRAGILE" if flips else "")
            lg = LGJ1_A3[nm][0 if foot == "canonical" else 1]
            P(f"   => {nm} [{foot}]: {ev['final']}  (flipped by: {flips})" + (f"; LGJ1 A3 spherical {lg:+.3f}, shift {ev['Delta']-lg:+.3f}" if lg is not None else ""))
        oo[lab] = ev
    if not mut:
        # Model B on its own, every law
        for law, foot in LAWS:
            c = dict(base); c["model"] = "B"; ev = evaluate_icd(c, law, foot); w0 = word(ev, KAOK)
            P(line_of("ModelB " + LABS[(law, foot)].split()[0] + ("" if law != "B" else " " + foot[:3]), ev, w0))
            oo["Model B " + LABS[(law, foot)]] = dict(ev, word=w0)
        P("   profile (x', obs V_rms +- err | Model A: B canonical / Newton / MOND | kappa=1 mean |V| under B can):")
        eB, eN, eM = oo["B canonical"], oo["Newton"], oo["MOND 1.2e-10"]
        for k in range(eB["N"]):
            P(f"     {eB['x'][k]:6.2f}  {eB['obs'][k]:5.1f} +- {eB['err'][k]:4.1f} | {eB['pred'][k]:5.1f} / {eN['pred'][k]:5.1f} / {eM['pred'][k]:5.1f} | {eB['vmean_k1'][k]:5.1f}")
    res.setdefault("objects" if not mut else f"mutation:{mut}", {})[nm] = oo
    return oo

def main():
    global HI, OH, FNX
    P(f"ICD1 {'MUTATE ' if MUT else ''}run: IC 1613 stars as an axisymmetric oblate body (JAM-type) and a vertical-equilibrium disc;")
    P("controls NGC 185, Fornax, NGC 6822. Form B (canonical / alt), Newton, constant-a0 MOND. kappa = 1/2 FITTED; not theory closed.")
    P("TEST lane; relabels nothing. Form B: no external field. Amendments A1 (gas as rings), A2 (KA6) in AMENDMENTS.md.")
    res = {}
    HI = ic1613_hi(); FNX = fornax_profile()
    ka = icd_known_answers()
    # KA5: full-pipeline spherical limit vs LGJ1 A3
    k5 = {}
    for nm in ("IC 1613", "NGC 185", "Fornax"):
        c = icfg(nm); c.update(place="point", bz=0.0)
        vals = []
        for foot in ("canonical", "alt"):
            ev = evaluate_icd(c, "B", foot); vals.append(ev["Delta"])
        k5[nm] = vals
    dev5 = max(max(abs(k5["IC 1613"][j] - LGJ1_A3["IC 1613"][j]) / 0.05 for j in (0, 1)),
               max(abs(k5[n][j] - LGJ1_A3[n][j]) / 0.03 for n in ("NGC 185", "Fornax") for j in (0, 1)))
    ka["KA5"] = k5; ka["KA5_ratio_to_limit"] = dev5
    lims = {"KA1": 0.01, "KA2": 0.005, "KA3": 0.03, "KA4": 0.01, "KA6": 0.05}
    frozen_ok = True; a_ok = True
    for k in ("KA1", "KA2", "KA3", "KA4", "KA6"):
        ok = ka[k] <= lims[k]; frozen_ok &= ok
        if k != "KA6": a_ok &= ok
        P(f"{k} {'PASS' if ok else 'FAIL'}  {ka[k]:.4g} (limit {lims[k]})" + (f"  {ka['KA1_detail']}" if k == "KA1" else ""))
    ok = ka["KA1_gas_frozen_MGE"] <= 0.03; frozen_ok &= ok
    P(f"KA1 gas (frozen Gaussian expansion) {'PASS' if ok else 'FAIL'}  enclosed-mass error {ka['KA1_gas_frozen_MGE']:.3g} (limit 0.03): the HI hole cannot be built from centred Gaussians -> A1 rings")
    ok = ka["KA1_gas_rings"] <= 0.03 and ka["KA3_rings"] <= 0.03; a_ok &= ok
    P(f"KA1/KA3 gas rings (A1) {'PASS' if ok else 'FAIL'}  mass {ka['KA1_gas_rings']:.2g}, thin ring disc vs Freeman {ka['KA3_rings']:.4g} (limit 0.03)")
    ok = ka["KA6_A2"] <= 0.03 and ka["KA6_q002"] <= 0.05; a_ok &= ok
    P(f"KA6 (A2) {'PASS' if ok else 'FAIL'}  JAM vs its own thin-disc expectation {ka['KA6_A2']:.4g} (limit 0.03); q 0.02 vs V_c sin i {ka['KA6_q002']:.4g} (limit 0.05)")
    ok5 = dev5 <= 1.0; frozen_ok &= ok5; a_ok &= ok5
    P(f"KA5 {'PASS' if ok5 else 'FAIL'}  spherical limit Delta_J (can/alt): " + "; ".join(f"{n} {k5[n][0]:+.3f}/{k5[n][1]:+.3f} (LGJ1 {LGJ1_A3[n][0]:+.3f}/{LGJ1_A3[n][1]:+.3f})" for n in k5) + f"  worst/limit {dev5:.2f}")
    P(f"     KA4 V_rms (spherical / JAM q=1) Newton {np.round(ka['KA4_N']['spherical'],2).tolist()} / {np.round(ka['KA4_N']['jam'],2).tolist()}; B {np.round(ka['KA4_B']['spherical'],2).tolist()} / {np.round(ka['KA4_B']['jam'],2).tolist()}")
    P(f"     FROZEN known answers {'all PASS' if frozen_ok else 'FAIL -> under the frozen rule every word is NO VERDICT'}; with A1 + A2: {'all PASS' if a_ok else 'FAIL'}")
    res["ka"] = dict(values=ka, frozen_ok=bool(frozen_ok), amended_ok=bool(a_ok))
    KAOK = a_ok
    if MUT:
        for mut in ("x1.5", "newton_in_B"):
            P(f"\n######## MUTATION {mut}")
            for nm in ("IC 1613", "NGC 185", "Fornax", "NGC 6822"): run_object(nm, KAOK, res, mut)
        P("\n######## MUTATION rotate IC 1613's fields by 90 deg on the sky")
        out = {}
        for lab, extra in (("q 0.45", {}), ("spherical limit", dict(place_sph=True))):
            c = icfg("IC 1613"); c2 = dict(c); c2["rot"] = 90.0
            if extra:
                c.update(eps=1e-6, q=0.45); c2.update(eps=1e-6, q=0.45)
            for foot in ("canonical", "alt"):
                e1 = evaluate_icd(c, "B", foot); e2 = evaluate_icd(c2, "B", foot)
                P(f"  {lab:16s} [{foot}] Delta_J {e1['Delta']:+.4f} -> rotated {e2['Delta']:+.4f} (change {e2['Delta']-e1['Delta']:+.4f}); pred {np.round(e1['pred'],1).tolist()} -> {np.round(e2['pred'],1).tolist()}")
                out[f"{lab}:{foot}"] = (e1["Delta"], e2["Delta"])
        res["MU3"] = out
    else:
        for nm in ("IC 1613", "NGC 185", "Fornax", "NGC 6822"):
            run_object(nm, KAOK, res)
        # IC 1613 shape and minor-axis sample
        P("\n=== IC 1613 minor-axis sample (Kirby 2014; reported, not graded)")
        ck = icfg("IC 1613 Kirby"); rows = icd_data(ck)
        P("   bins: " + "; ".join(f"r_ell {b_['x']:.2f}' n {b_['n']} V {b_['V']:+.1f} sigma {b_['sig']:.1f} V_rms {b_['O']:.1f} +- {b_['e']:.1f}" for b_ in rows))
        kk = {}
        for law, foot in LAWS:
            ev = evaluate_icd(ck, law, foot); kk[LABS[(law, foot)]] = ev
            P(line_of(LABS[(law, foot)], ev, word(ev, KAOK)) + f"  pred {np.round(ev['pred'],1).tolist()}")
        res["kirby_ic1613"] = kk
        # q / beta_z scan for IC 1613 (explore; not graded)
        P("\n=== IC 1613 scan over intrinsic q and beta_z (Model A, explore, not graded): Delta_J (D+2s) can | alt")
        scan = {}
        for bz in (-0.3, 0.0, 0.5):
            for q in (0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.78):
                c = icfg("IC 1613"); c.update(q=q, bz=bz); r_ = []
                for foot in ("canonical", "alt"):
                    ev = evaluate_icd(c, "B", foot); r_.append((ev["Delta"], ev["Delta"] + 2 * ev["s"], ev["pred"], ev["p_shape"]))
                scan[f"bz {bz} q {q}"] = r_
                P(f"   beta_z {bz:+.1f} q {q:.2f} i {incl_from(0.8, q):5.1f}: {r_[0][0]:+.3f} ({r_[0][1]:+.3f}) | {r_[1][0]:+.3f} ({r_[1][1]:+.3f})  pred can {np.round(r_[0][2],1).tolist()} p {r_[0][3]:.2g}")
        res["scan"] = scan
    res["runtime_s"] = time.time() - T0
    P(f"\nruntime {res['runtime_s']:.0f} s")
    with open(os.path.join(HERE, TAG + ".out"), "w") as f: f.write("\n".join(OUT) + "\n")
    with open(os.path.join(HERE, TAG + ".json"), "w") as f: json.dump(res, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))

if __name__ == "__main__":
    main()
