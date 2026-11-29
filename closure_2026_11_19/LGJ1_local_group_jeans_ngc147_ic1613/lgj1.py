#!/usr/bin/env python3
"""LGJ1 (criteria FROZEN_CRITERIA.md, written before this script): full-profile spherical Jeans modelling of NGC 147 and
IC 1613 (row 36) with NGC 185 and Fornax as controls, under form B (canonical / alt), Newton and constant-a0 MOND.

    OMP_NUM_THREADS=1 python3 -I -B lgj1.py            -> lgj1.out, lgj1.json
    OMP_NUM_THREADS=1 python3 -I -B lgj1.py --mutate   -> lgj1_MUTATE.out, lgj1_MUTATE.json

The law, tidal cut and SFH Upsilon code are COPIED (not imported) from RB36 (closure_2026_11_19/RB36_local_group_low_rows_rebuild/
rb36.py), which copied them from RB2 / CFG827. TEST lane; relabels nothing. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle."""
import os, sys, json, math, csv, gzip, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "lgj1_MUTATE" if MUT else "lgj1"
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
UPS = {n: {Z: ups_sfh(SFH[n], Z) for Z in (-1.31, -1.71, -0.71)} for n in ("NGC 147", "NGC 185", "IC 1613", "Fornax")}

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
for r in csv.DictReader(l for l in open(os.path.join(HERE, "inputs", "geha2010_major_axis.csv")) if not l.startswith("#")):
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

def brackets(name):
    b = {}
    b["beta -0.5"] = dict(beta=-0.5); b["beta +0.5"] = dict(beta=0.5)
    b["[M/H] -1.71"] = dict(Z=-1.71); b["[M/H] -0.71"] = dict(Z=-0.71)
    if GEOM == "circ": b["geometry: major-axis radii"] = dict(geom="major")
    else: b["geometry: circularised radii"] = dict(geom="circ")
    if name == "NGC 147":
        b["D 712"] = dict(D=712.0); b["D 734.5 (LVD)"] = dict(D=734.51)
        b["photometry: Geha 2010 j(R,z)"] = dict(phot="geha")
        b["range |x| <= 10'"] = dict(xmax=10.0); b["range |x| <= 4'"] = dict(xmax=4.0)
    if name == "NGC 185":
        b["D 648.6 (LVD)"] = dict(D=648.63)
        b["photometry: Geha 2010 j(R,z)"] = dict(phot="geha")
        b["range |x| <= 10'"] = dict(xmax=10.0); b["range |x| <= 4'"] = dict(xmax=4.0)
    if name == "IC 1613":
        b["D 759"] = dict(D=759.0)
        b["r_h from R_D 0.58 kpc (Hunter)"] = dict(reff=1.678 * 0.58 * (731.14 / 700.0) / 731.14 / ARCMIN / math.sqrt(0.8))
        b["gas: Oh 2015 M_gas"] = dict(gas="oh"); b["gas: map flux x 1.33"] = dict(gas="map")
        b["range: drop F1"] = dict(drop="F1"); b["range: drop F3"] = dict(drop="F3")
    if name == "Fornax":
        b["range: inner 6 bins"] = dict(nbins_keep=6)
    return b

# =============================================================================== IC 1613 gas rotation curve
def gas_rc(cfg, law, foot, inc=48.0, extra_p=False, rmin=0.0, ups_scale=1.0, thick=False):
    D = cfg["D"]; R7, V48, E48 = OH
    R = R7 * D / 700.0 * KPC
    sf = math.sin(math.radians(48.0)) / math.sin(math.radians(inc))
    V = V48 * sf; E = E48 * sf
    Ra, Sig, Mg = gas_profile_m(cfg)
    gg = vdisc_grid(Ra, Sig, R, 0.1 * KPC) if thick else vdisc_ring(Ra, Sig, R)
    am = D * KPC * ARCMIN; Re = cfg["reff"] * am * math.sqrt(1 - cfg["eps"]); Rd = Re / 1.678
    Ms = UPS[cfg["name"]][cfg["Z"]] * ups_scale * L_from(cfg["mV"], D) * MSUN
    gN = g_freeman(R, Ms, Rd) + gg
    if law == "N": gp = gN
    elif law == "M": gp = g_law(gN, A0_MOND)
    else: gp = g_law(gN, A0[foot])
    Vp = np.sqrt(np.maximum(gp * R, 0)) / 1e3
    Vo2 = V ** 2
    if extra_p:
        Rs = HI["R_arcsec"] * D * KPC * math.pi / 180 / 3600; sg = np.nan_to_num(HI["sig"]); pr = np.maximum(HI["prof"], 1e-30)
        lnP = np.log(pr * np.maximum(sg, 1e-3) ** 2); dl = np.gradient(lnP, np.log(np.maximum(Rs, 1e-10)))
        corr = -np.interp(R, Rs, sg ** 2 * dl)
        Vo2 = Vo2 + np.maximum(corr, 0)
    keep = R / KPC >= rmin
    Vo2, Vp, E, Rk, V = Vo2[keep], Vp[keep], E[keep], R[keep], V[keep]
    Vo = np.sqrt(Vo2)
    w = (2 * Vo * E) ** 2
    m = np.sum(Vo2 * Vp ** 2 / w) / np.sum(Vp ** 4 / w); em = math.sqrt(1 / np.sum(Vp ** 4 / w))
    neff = (R7.max() * 700.0 / 700.0) / (HI["beam"] / 3600 * math.pi / 180 * 700.0)    # R_max / beam at 0.7 Mpc (kpc/kpc)
    infl = math.sqrt(len(Vo) / min(neff, len(Vo)))
    d = math.log10(m); st = em / (m * math.log(10)) * infl
    chi_s = float(np.sum((Vo - math.sqrt(m) * Vp) ** 2 / E ** 2)) / infl ** 2
    return dict(Delta=d, stat=st, chi_shape=chi_s, neff=neff, N=len(Vo), Vp=Vp, Vo=Vo, R=Rk / KPC)

def gas_eval(cfg, law, foot, **kw):
    ev = gas_rc(cfg, law, foot, **kw)
    h = 0.05
    kU = (gas_rc(cfg, law, foot, ups_scale=10 ** h, **kw)["Delta"] - gas_rc(cfg, law, foot, ups_scale=10 ** -h, **kw)["Delta"]) / (2 * h)
    cp = dict(cfg); cp["D"] *= 10 ** h; cm = dict(cfg); cm["D"] *= 10 ** -h
    kD = (gas_rc(cp, law, foot, **kw)["Delta"] - gas_rc(cm, law, foot, **kw)["Delta"]) / (2 * h)
    s = math.sqrt(ev["stat"] ** 2 + (kU * UPS_PRIOR) ** 2 + (kD * cfg["eD"] / (cfg["D"] * math.log(10))) ** 2)
    dof = max(ev["neff"] - 1, 1)
    p = float(CHI2.sf(ev["chi_shape"], dof))
    return dict(Delta=ev["Delta"], s=s, stat=ev["stat"], p_shape=p, chi_shape=ev["chi_shape"], neff=ev["neff"], N=ev["N"],
                pred=[float(v) for v in ev["Vp"]], obs=[float(v) for v in ev["Vo"]], R=[float(v) for v in ev["R"]])

# =============================================================================== main
def main():
    global HI, OH, FNX
    P(f"LGJ1 {'MUTATE ' if MUT else ''}run: full-profile spherical Jeans, form B (canonical / alt), Newton, constant-a0 MOND.")
    P("kappa = 1/2 FITTED; not theory closed. TEST lane; relabels nothing. Form B: no external field.")
    res = {"ka": {}, "objects": {}, "gas": {}, "fornax": {}}
    ka = ka_checks()
    HI = ic1613_hi(); OH = oh_curve()
    FNX = fornax_profile()
    # KA4 thin disc
    Rd = 0.9 * KPC; Md = 1e8 * MSUN
    Rr = np.linspace(0.005, 12, 600) * KPC; Sg = Md / (2 * math.pi * Rd ** 2) * np.exp(-Rr / Rd)
    Re_ = np.array([0.5, 1, 2, 3, 5]) * Rd
    gk = vdisc_ring(Rr, Sg, Re_); gf = g_freeman(Re_, Md, Rd)
    ka['KA4_frozen_softened'] = float(np.max(np.abs(vdisc_grid(Rr, Sg, Re_, 0.1 * KPC) / gf - 1)))
    ka["KA4"] = float(np.max(np.abs(gk / gf - 1)))
    ka["KA6"] = max(abs(UPS["NGC 147"][-1.31] - 1.1713), abs(UPS["IC 1613"][-1.31] - 0.6571))
    ka["KA7"] = abs(FNX[4] / 12.1 - 1)
    lims = {"KA1": 0.01, "KA2": 0.03, "KA3": 0.03, "KA4": 0.03, "KA5": 0.25, "KA6": 1e-4, "KA7": 0.15}
    KABASE = True
    for k in sorted(lims):
        if k == "KA5": continue
        ok = ka[k] <= lims[k]; KABASE &= ok
        P(f"{k} {'PASS' if ok else 'FAIL'}  {ka[k]:.4g} (limit {lims[k]})")
    P(f"     (KA4 with the frozen softened polar-grid sum: {ka['KA4_frozen_softened']:.4g}, FAIL -> amendment A2; KA3 uses the exact Abel deprojection, A1)")
    def ka5_for(geom):
        out = {}
        for nm, target in (("NGC 147", 4.24), ("NGC 185", 4.57)):
            c = base_cfg(nm); c.update(phot="geha", xmax=4.0, D=675.0 if nm == "NGC 147" else 616.0, geom=geom)
            O, e, Pm, *_ , ups = predict(c, "N", "canonical")
            d, *_ = fit_level(O, e, Pm)
            out[nm] = ups * 10 ** d
        return out, max(abs(out["NGC 147"] / 4.24 - 1), abs(out["NGC 185"] / 4.57 - 1))
    KA5 = {}
    for geom in ("circ", "major"):
        k5, dev = ka5_for(geom); KA5[geom] = dict(ML=k5, dev=dev, ok=bool(dev <= 0.25))
        P(f"KA5 [{geom}] {'PASS' if dev <= 0.25 else 'FAIL'}  {dev:.4g} (limit 0.25): Newton M/L_V fitted inside 4' on Geha photometry: NGC 147 {k5['NGC 147']:.2f} (Geha 4.24 +- 0.56), NGC 185 {k5['NGC 185']:.2f} (Geha 4.57 +- 0.56)")
    P(f"     Fornax members {FNX[3]}, global sigma {FNX[4]:.2f} +- {FNX[5]:.2f} (LVD 12.1); bins x' {np.round(FNX[0],1).tolist()} sigma {np.round(FNX[1],2).tolist()} +- {np.round(FNX[2],2).tolist()}")
    P(f"     IC 1613 HI map: S {HI['S_tot']:.0f} Jy km/s (M_HI {2.356e5*0.7**2*HI['S_tot']:.3g} at 0.7 Mpc), beam {HI['beam']:.1f}\"; Oh curve {len(OH[0])} points to {OH[0].max():.2f} kpc")
    P(f"     SFH Upsilon_V: " + "; ".join(f"{n} " + "/".join(f"{UPS[n][z]:.3f}" for z in (-1.31, -1.71, -0.71)) for n in UPS) + "  ([M/H] -1.31 / -1.71 / -0.71)")
    res["ka"] = dict(values=ka, limits=lims, ka5=KA5, base_pass=bool(KABASE))
    readings = [("A3", "major")] if MUT else [("FROZEN", "circ"), ("A3", "major")]
    for rname, rgeom in readings:
        globals()["GEOM"] = rgeom
        KAOK = KABASE and KA5[rgeom]["ok"]
        P(f"\n################ READING {rname}: geometry {rgeom}; known answers {'all PASS' if KAOK else 'FAIL (KA5) -> every word NO VERDICT under the frozen rule'}")
        run_reading(res, rname, KAOK)
    res["runtime_s"] = time.time() - T0
    P(f"\nruntime {res['runtime_s']:.0f} s")
    with open(os.path.join(HERE, TAG + ".out"), "w") as f: f.write("\n".join(OUT) + "\n")
    with open(os.path.join(HERE, TAG + ".json"), "w") as f: json.dump(res, f, indent=1, default=float)

def run_reading(res, rname, KAOK):
    mut = None
    RB36 = {"NGC 147": (-0.164, -0.196), "IC 1613": (-0.389, -0.433), "NGC 185": (0.091, 0.064), "Fornax": (0.063, 0.025)}
    LAWS = [("B", "canonical"), ("B", "alt"), ("N", "canonical"), ("M", "canonical")]
    mutations = ["shuffle", "newton_in_B", "x1.5"] if MUT else [None]
    for mut in mutations:
        if MUT: P(f"\n######## MUTATION {mut}")
        for nm in ("NGC 147", "IC 1613", "NGC 185", "Fornax"):
            P(f"\n=== {nm}")
            base = base_cfg(nm); oo = {}
            for law, foot in LAWS:
                lab = {"B": f"B {foot}", "N": "Newton", "M": "MOND 1.2e-10"}[law]
                lw = "N" if (mut == "newton_in_B" and law == "B") else law
                ev = evaluate(base, lw, foot, mut if mut in ("shuffle", "x1.5") else None)
                w0 = word(ev, KAOK)
                line = (f"  {lab:14s} Delta_J {ev['Delta']:+.3f}  s {ev['s']:.3f} (stat {ev['stat']:.3f}, kU {ev['kU']:+.2f}, kD {ev['kD']:+.2f})"
                        f"  D+2s {ev['Delta']+2*ev['s']:+.3f}  chi2_fix {ev['chi_fix']:.1f}/{ev['N']}  shape chi2 {ev['chi_shape']:.1f} p {ev['p_shape']:.3g}  -> {w0}")
                if ev["rJ_kpc"]: line += f"  (r_J {ev['rJ_kpc']:.1f} kpc)"
                P(line)
                ev["word"] = w0
                if law == "B":
                    flips = []; br = {}
                    for bn, mod in brackets(nm).items():
                        c = dict(base); c.update(mod)
                        e2 = evaluate(c, lw, foot, mut if mut in ("shuffle", "x1.5") else None); w2 = word(e2, KAOK)
                        br[bn] = dict(Delta=e2["Delta"], s=e2["s"], p_shape=e2["p_shape"], word=w2)
                        if w2 != w0: flips.append(bn)
                        P(f"      {bn:34s} Delta_J {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f} p {e2['p_shape']:.3g} -> {w2}")
                    # corners
                    tow = dict(base); awy = dict(base)
                    tow.update(Z=-1.71, beta=-0.5); awy.update(Z=-0.71, beta=0.5)
                    for cn, c in (("corner toward the law", tow), ("corner away from the law", awy)):
                        e2 = evaluate(c, lw, foot, None); P(f"      {cn:34s} Delta_J {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f}")
                    ev["brackets"] = br; ev["flips"] = flips
                    ev["final"] = w0 + (", FRAGILE" if flips else "")
                    rb = RB36[nm][0 if foot == "canonical" else 1]
                    P(f"   => {nm} [{foot}]: {ev['final']}  (flipped by: {flips}); RB36 single-radius {rb:+.3f}, shift {ev['Delta']-rb:+.3f}")
                oo[lab] = ev
            P("   profile (x', obs V_rms +- err | B canonical / Newton / MOND):")
            evB, evN, evM = oo["B canonical"], oo["Newton"], oo["MOND 1.2e-10"]
            for i in range(evB["N"]):
                P(f"     {evB['x'][i]:5.2f}  {evB['obs'][i]:5.1f} +- {evB['err'][i]:4.1f} | {evB['pred'][i]:5.1f} / {evN['pred'][i]:5.1f} / {evM['pred'][i]:5.1f}")
            res["objects"].setdefault(rname + ":" + str(mut), {})[nm] = {k: {kk: vv for kk, vv in v.items()} for k, v in oo.items()}
        # IC 1613 gas
        P("\n=== IC 1613 gas rotation curve (Oh 2015, asymmetric-drift corrected)")
        c = base_cfg("IC 1613"); go = {}
        for law, foot in LAWS:
            lab = {"B": f"B {foot}", "N": "Newton", "M": "MOND 1.2e-10"}[law]
            lw = "N" if (mut == "newton_in_B" and law == "B") else law
            ev = gas_eval(c, lw, foot); w0 = word(ev, KAOK)
            P(f"  {lab:14s} Delta_gas {ev['Delta']:+.3f}  s {ev['s']:.3f}  D+2s {ev['Delta']+2*ev['s']:+.3f}  shape chi2 {ev['chi_shape']:.1f} (n_eff {ev['neff']:.0f}) p {ev['p_shape']:.3g} -> {w0}")
            ev["word"] = w0
            if law == "B":
                flips = []; br = {}
                gb = {"i 39 (Read 2016)": dict(kw=dict(inc=39.0)), "i 53.5 (FN4a cube)": dict(kw=dict(inc=53.5)),
                      "extra pressure (own maps)": dict(kw=dict(extra_p=True)), "R >= 1 kpc": dict(kw=dict(rmin=1.0)),
                      "[M/H] -1.71": dict(cfg=dict(Z=-1.71)), "[M/H] -0.71": dict(cfg=dict(Z=-0.71)),
                      "gas: Oh 2015 M_gas": dict(cfg=dict(gas="oh")), "gas: map flux x 1.33": dict(cfg=dict(gas="map")),
                      "D 759": dict(cfg=dict(D=759.0)), "thick gas disc (0.1 kpc softening)": dict(kw=dict(thick=True))}
                for bn, spec in gb.items():
                    c2 = dict(c); c2.update(spec.get("cfg", {}))
                    e2 = gas_eval(c2, lw, foot, **spec.get("kw", {})); w2 = word(e2, KAOK)
                    br[bn] = dict(Delta=e2["Delta"], s=e2["s"], word=w2)
                    if w2 != w0: flips.append(bn)
                    P(f"      {bn:34s} Delta_gas {e2['Delta']:+.3f} s {e2['s']:.3f} D+2s {e2['Delta']+2*e2['s']:+.3f} p {e2['p_shape']:.3g} -> {w2}")
                # inclination needed
                lo_i, hi_i = 5.0, 48.0
                for _ in range(40):
                    mid = 0.5 * (lo_i + hi_i)
                    if gas_rc(c, lw, foot, inc=mid)["Delta"] > 0: lo_i = mid
                    else: hi_i = mid
                ev["i_needed"] = 0.5 * (lo_i + hi_i)
                ev["brackets"] = br; ev["flips"] = flips; ev["final"] = w0 + (", FRAGILE" if flips else "")
                P(f"   => IC 1613 gas [{foot}]: {ev['final']} (flipped by: {flips}); inclination for Delta_gas = 0: {ev['i_needed']:.1f} deg")
            go[lab] = ev
        evB = go["B canonical"]; evN = go["Newton"]; evM = go["MOND 1.2e-10"]
        P("   curve (R kpc, V_obs | B canonical / Newton / MOND), every 8th point:")
        for i in range(0, evB["N"], 8):
            P(f"     {evB['R'][i]:5.2f}  {evB['obs'][i]:5.1f} | {evB['pred'][i]:5.1f} / {evN['pred'][i]:5.1f} / {evM['pred'][i]:5.1f}")
        res["gas"][rname + ":" + str(mut)] = go

if __name__ == "__main__":
    main()
