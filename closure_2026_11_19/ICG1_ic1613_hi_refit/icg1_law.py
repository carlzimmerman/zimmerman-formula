"""ICG1: law, baryon and statistic code COPIED VERBATIM from LGJ1 (closure_2026_11_19/LGJ1_local_group_jeans_ngc147_ic1613/lgj1.py),
line ranges noted below; only the module header (paths) is new. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
EXT = os.path.join(REPO, "_external_data", "lgj1")
# ---- lgj1.py lines 26-71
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
# ---- lgj1.py lines 94-95
def cumtrapz0(y, x):
    out = np.zeros_like(y); out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x)); return out
# ---- lgj1.py lines 118-121
# =============================================================================== gravity
def g_law(gN, a0):
    """sign-preserving: an outward Newtonian pull (inside IC 1613's central HI hole) is boosted by nu(|g_N|/a0)."""
    gN = np.asarray(gN, float); return np.sign(gN) * a0 * gl(np.abs(gN) / a0)
# ---- lgj1.py lines 184-212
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
# ---- lgj1.py lines 287-329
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
GEOM = "circ"
# ---- lgj1.py lines 330-361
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
# ---- lgj1.py lines 471-514 (gas_rc, gas_eval)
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

