#!/usr/bin/env python3
"""
FHS1 blind repeat. Written from FROZEN_CRITERIA.md alone; the first program and its outputs were not opened.

Question: f = (speeds of halo stars at 80 to 120 kpc) / (speeds that the model's pull requires), for form B canonical and alt.

Usage (single-threaded, at most 4 worker processes):
    python3 -I -B fhs1_blind.py known     known answers, star counts, satellites (chi); no speed of a halo star is fitted
    python3 -I -B fhs1_blind.py all       everything; writes fhs1_blind.json and fhs1_blind.out
All paths are relative to this file. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, math, csv, time
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import warnings
warnings.filterwarnings("ignore", message=".*matmul.*")
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree

np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(LANE))
EXT = os.path.join(REPO, "_external_data")
OCR = os.path.join(os.path.dirname(REPO), "ocr1_data_2026_12_02")
F_FIELD = os.path.join(LANE, "fhs1_field.json")
F_KG = os.path.join(LANE, "data", "kg_xue14_rgc40.tsv")
F_RL = os.path.join(LANE, "data", "rl_cohen17.tsv")
F_BHB = os.path.join(EXT, "desi_dr1_mws_bhb_v1.0", "MWS_BHB.fits")
F_XM = os.path.join(OCR, "ocr1_xm.csv")
F_RRL = os.path.join(OCR, "ocr1_rrl_dr4.csv")
F_PS1 = os.path.join(EXT, "ps1_rrlyrae_sesar2017_J_AJ_153_204", "table5_subset.tsv")
F_DES = os.path.join(EXT, "des_y6_rrlyrae_stringer2021_J_ApJ_911_109", "table1.tsv")

K = 4.74047                       # km/s per (mas/yr kpc)
KPC_M = 3.0856775814913673e19     # metres
R0, ZSUN = 8.122, 0.0208          # kpc
VSUN = np.array([12.9, 245.6, 7.78])
ALPHA0, DALPHA = 4.4, 0.5
RLO, RHI = 80.0, 120.0
FOOT = ("canonical", "alt")
CIRCLES = [("LMC", 80.89, -69.76, 15), ("SMC", 13.19, -72.83, 8), ("Fornax", 40.00, -34.45, 3), ("Sculptor", 15.04, -33.71, 3),
           ("Draco", 260.06, 57.92, 3), ("Ursa Minor", 227.29, 67.22, 3), ("Sextans", 153.26, -1.61, 3), ("Carina", 100.40, -50.97, 3),
           ("Leo I", 152.12, 12.31, 3), ("Leo II", 168.37, 22.15, 3), ("Bootes I", 210.03, 14.50, 3), ("Crater II", 177.31, -18.41, 3),
           ("NGC 2419", 114.54, 38.88, 1), ("Ursa Major I", 158.72, 51.92, 2), ("Pal 3", 151.38, 0.07, 1), ("Pal 4", 172.32, 28.97, 1),
           ("Pal 14", 242.75, 14.96, 1), ("Eridanus", 66.19, -21.19, 1), ("Hercules", 247.76, 12.79, 1), ("AM 1", 58.76, -49.62, 1)]
SATS = [("Draco", 0.75), ("Sculptor", 0.75), ("Ursa Minor", 0.75), ("Sextans", 0.75), ("NGC 2419", 0.10)]


# ============================================================================================================ geometry
def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], axis=-1)


def _frame():
    """Rows = Galactocentric x (Sun to centre), y (rotation), z (north) written in ICRS components."""
    xg = unit(266.4051, -28.936175)                     # Sgr A*, the centre direction
    ngp = unit(192.8594812065348, 27.12825118085622)    # north Galactic pole
    zg = ngp - (ngp @ xg) * xg
    zg /= np.linalg.norm(zg)
    yg = np.cross(zg, xg)
    st = ZSUN / R0
    ct = math.sqrt(1 - st * st)
    ex = ct * xg + st * zg                               # tilt that puts the Sun 20.8 pc above the plane
    ez = -st * xg + ct * zg
    return np.vstack([ex, yg, ez]), np.array([-R0 * ct, 0.0, ZSUN])


FRAME, PSUN = _frame()


def _galactic_matrix():
    """ICRS to Galactic (l, b): pole, and l of the north celestial pole 122.93191857 deg."""
    ngp = unit(192.8594812065348, 27.12825118085622)
    ncp = np.array([0.0, 0.0, 1.0])
    e = ncp - (ncp @ ngp) * ngp
    e /= np.linalg.norm(e)                               # direction of l = 122.93 deg on the plane
    f = np.cross(ngp, e)
    l0 = math.radians(122.9319185680026)
    gx = math.cos(l0) * e - math.sin(l0) * f
    gy = math.sin(l0) * e + math.cos(l0) * f
    return np.vstack([gx, gy, ngp])


GAL = _galactic_matrix()


def lb(ra, dec):
    v = unit(ra, dec) @ GAL.T
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360.0, np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1)))


def _sgr_matrix():
    """Law and Majewski (2010), the matrix RAW1 used."""
    def rz(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1.0]])

    def rx(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[1.0, 0, 0], [0, c, s], [0, -s, c]])
    D = rz(math.radians(180 + 3.75))
    C = rx(math.radians(90 - 13.46))
    B = rz(math.radians(180 + 14.111534))
    return np.diag([1.0, 1.0, -1.0]) @ B @ C @ D


SGR = _sgr_matrix()


def sgr_coords(ra, dec):
    v = (unit(ra, dec) @ GAL.T) @ SGR.T
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360.0, np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1)))


def sep_deg(ra, dec, ra0, dec0):
    u, w = unit(ra, dec), unit(ra0, dec0)
    return np.degrees(2 * np.arcsin(np.clip(0.5 * np.linalg.norm(u - w, axis=-1), 0, 1)))


def triad(ra, dec):
    """Line of sight, east, north directions in the Galactocentric frame."""
    a, d = np.radians(ra), np.radians(dec)
    n = unit(ra, dec)
    e = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], axis=-1)
    m = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], axis=-1)
    return n @ FRAME.T, e @ FRAME.T, m @ FRAME.T


def geometry(ra, dec, dist):
    n, e, m = triad(ra, dec)
    pos = PSUN + dist[:, None] * n
    r = np.linalg.norm(pos, axis=1)
    rh = pos / r[:, None]
    R = np.hypot(pos[:, 0], pos[:, 1])
    ph = np.stack([-pos[:, 1] / R, pos[:, 0] / R, np.zeros_like(R)], axis=-1)   # right-handed about z (north)
    return dict(n=n, e=e, m=m, pos=pos, r=r, rh=rh, ph=ph)


# ============================================================================================================ the pull and the Jeans integral
class Field:
    """g(s) on the file's grid, a power law between neighbouring nodes and beyond the last one: the integral is then exact."""
    def __init__(self, s, g):
        self.s, self.g = np.asarray(s, float), np.asarray(g, float)
        self.ls = np.log(self.s)
        self.p = np.diff(np.log(self.g)) / np.diff(self.ls)

    def g_at(self, r):
        return np.exp(np.interp(np.log(r), self.ls, np.log(self.g)))

    def vc(self, r):
        r = np.asarray(r, float)
        return np.sqrt(self.g_at(r) * r * KPC_M) / 1e3

    def sr2_nodes(self, beta, alpha, brk=None):
        """sigma_r^2 (km/s)^2 at the nodes. brk = (radius, outer slope): n steepens there."""
        s, g, ls = self.s, self.g, self.ls
        if brk is None:
            lnn = -alpha * ls
            slope = np.full(len(s) - 1, -alpha)
            tail = -alpha
        else:
            rb, ao = brk
            lnn = np.where(s <= rb, -alpha * ls, -alpha * math.log(rb) - ao * (ls - math.log(rb)))
            slope = np.diff(lnn) / np.diff(ls)
            tail = -ao
        lnw = lnn + 2 * beta * ls + np.log(g) + ls       # ln(n s^(2 beta) g s)
        ref = lnw[0]
        w = np.exp(lnw - ref)
        q = slope + 2 * beta + self.p + 1.0
        x = q * np.diff(ls)
        seg = w[:-1] * np.diff(ls) * np.where(np.abs(x) < 1e-9, 1 + 0.5 * x, np.expm1(x) / np.where(x == 0, 1, x))
        qt = tail + 2 * beta + self.p[-1] + 1.0
        last = -w[-1] / qt if qt < 0 else np.inf
        cum = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]]) + last
        return cum * np.exp(ref - lnn - 2 * beta * ls) * KPC_M / 1e6

    def sr2(self, r, beta, alpha, brk=None):
        return np.exp(np.interp(np.log(r), self.ls, np.log(self.sr2_nodes(beta, alpha, brk))))


BGRID = np.linspace(-4.05, 0.96, 335)


class SigmaTable:
    """ln sigma_r^2(r_i; beta) for fixed radii as a smooth function of beta."""
    def __init__(self, field, r, alpha, brk=None):
        lr = np.log(np.asarray(r, float))
        T = np.empty((len(BGRID), len(lr)))
        for i, b in enumerate(BGRID):
            T[i] = np.interp(lr, field.ls, np.log(field.sr2_nodes(b, alpha, brk)))
        self.h = BGRID[1] - BGRID[0]
        self.c = CubicSpline(BGRID, T, axis=0).c         # (4, nseg, nr)

    def __call__(self, beta):
        j = min(max(int((beta - BGRID[0]) / self.h), 0), len(BGRID) - 2)
        t = beta - BGRID[j]
        c = self.c[:, j]
        v = np.exp(((c[0] * t + c[1]) * t + c[2]) * t + c[3])
        return v, v * ((3 * c[0] * t + 2 * c[1]) * t + c[2])


def load_fields():
    d = json.load(open(F_FIELD))
    return {k: Field(d["r_kpc"], v) for k, v in d["g"].items()}


# ============================================================================================================ loaders
def read_tsv(path):
    rows, names, seen = [], None, 0
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#") or not line.strip():
                continue
            seen += 1
            if seen == 1:
                names = line.split("\t")
            elif seen > 3:
                rows.append(line.split("\t"))
    return names, rows


def col(names, rows, name, typ=float):
    j = names.index(name)
    if typ is str:
        return np.array([r[j].strip() for r in rows])
    return np.array([typ(r[j]) if r[j].strip() else np.nan for r in rows])


def load_bhb(need_ref=False):
    """need_ref=False is the rules' text: one probable DR4 match of the file's Gaia DR3 id, ruwe < 1.4. need_ref=True adds RAW1's older condition that
    the Legacy Survey's REF_ID equals that id; for faint stars REF_ID is simply 0 (absent), so it throws away sound matches (test only)."""
    from astropy.io import fits
    with fits.open(F_BHB, memmap=False) as h:
        rv, fm, ga = h["RVTAB"].data, h["FIBERMAP"].data, h["GAIA"].data
        assert np.array_equal(np.asarray(rv["TARGETID"], np.int64), np.asarray(fm["TARGETID"], np.int64))
        prim = np.asarray(rv["PRIMARY"]).astype(bool)
        v, e = np.asarray(rv["VRAD"], float), np.asarray(rv["VRAD_ERR"], float)
        d = np.asarray(fm["DIST"], float)
        ok = prim & np.isfinite(v) & np.isfinite(e) & (e > 0) & np.isfinite(d) & (d > 0)
        out = dict(ra=np.asarray(rv["TARGET_RA"], float)[ok], dec=np.asarray(rv["TARGET_DEC"], float)[ok], dist=d[ok], hrv=v[ok], e_rv=e[ok],
                   tid=np.asarray(rv["TARGETID"], np.int64)[ok], sid=np.asarray(ga["SOURCE_ID"], np.int64)[ok],
                   ref=np.asarray(fm["REF_ID"], np.int64)[ok], gmag=np.asarray(fm["MAG_DERED_G"], float)[ok])
    xm, count = {}, {}
    with open(F_XM) as fh:
        for r in csv.DictReader(fh):
            if r["probable_match"].strip().lower() != "true":
                continue
            i = int(r["dr3_source_id"])                  # exact integer
            count[i] = count.get(i, 0) + 1
            xm[i] = r
    n = len(out["ra"])
    pm = np.full((n, 5), np.nan)
    why = dict(no_gaia=0, ref_mismatch=0, no_dr4=0, ruwe=0, not_finite=0, used=0)
    for k in range(n):
        i = int(out["sid"][k])
        if i <= 0:
            why["no_gaia"] += 1
            continue
        if need_ref and i != int(out["ref"][k]):
            why["ref_mismatch"] += 1
            continue
        if count.get(i, 0) != 1:
            why["no_dr4"] += 1
            continue
        r = xm[i]
        try:
            vals = [float(r[c]) for c in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe")]
        except ValueError:
            why["not_finite"] += 1
            continue
        if not np.all(np.isfinite(vals)):
            why["not_finite"] += 1
            continue
        if not vals[5] < 1.4:
            why["ruwe"] += 1
            continue
        pm[k] = vals[:5]
        why["used"] += 1
    out["pm"] = pm
    out["pm_bookkeeping"] = why
    return out


def load_kg():
    nm, rows = read_tsv(F_KG)
    return dict(ra=col(nm, rows, "RAJ2000"), dec=col(nm, rows, "DEJ2000"), dist=col(nm, rows, "Dist"), hrv=col(nm, rows, "HRV"),
                e_rv=col(nm, rows, "e_HRV"), feh=col(nm, rows, "[Fe/H]"), e_dist=col(nm, rows, "e_Dist"), prgb=col(nm, rows, "pRGB"))


def load_rl():
    nm, rows = read_tsv(F_RL)
    out = dict(ra=col(nm, rows, "RAJ2000"), dec=col(nm, rows, "DEJ2000"), dist=col(nm, rows, "Dist"), vgsr=col(nm, rows, "RV-GSR"),
               e_rv=col(nm, rows, "e_RV-GSR"), sgr=col(nm, rows, "Sgr", str), qual=col(nm, rows, "Qual"))
    keep = (out["sgr"] != "a") & np.isfinite(out["vgsr"]) & np.isfinite(out["e_rv"])
    out["n_all"], out["n_sgr"] = len(keep), int(np.sum(out["sgr"] == "a"))
    for k in ("ra", "dec", "dist", "vgsr", "e_rv", "qual"):
        out[k] = out[k][keep]
    return out


def load_pm():
    """Gaia DR4 RRab confirmed by PS1 (S3ab > 0.9) or, failing that, by DES (RF3 > 0.9), within 1 arcsec."""
    need = ("ra", "dec", "b", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe", "g")
    raw, sid = [], []
    with open(F_RRL) as fh:
        for r in csv.DictReader(fh):
            if r["cls"].strip() != "RRab":
                continue
            raw.append([float(r[c]) if r[c].strip() else np.nan for c in need])
            sid.append(int(r["source_id"]))
    A = np.array(raw)
    sid = np.array(sid, np.int64)
    ok = np.all(np.isfinite(A[:, :9]), axis=1) & (np.abs(A[:, 2]) > 20.0) & (A[:, 8] < 1.4) & (A[:, 5] > 0) & (A[:, 6] > 0)
    A, sid = A[ok], sid[ok]
    U = unit(A[:, 0], A[:, 1])
    lim = 2 * math.sin(math.radians(1.0 / 3600) / 2)

    def nearest(path, score, dm):
        nm, rows = read_tsv(path)
        ra, dec, sc, mu = (col(nm, rows, c) for c in ("RAJ2000", "DEJ2000", score, dm))
        good = np.isfinite(sc) & (sc > 0.9) & np.isfinite(mu)
        dd, jj = cKDTree(unit(ra[good], dec[good])).query(U, distance_upper_bound=lim)
        hit = np.isfinite(dd)
        m = np.full(len(U), np.nan)
        m[hit] = mu[good][jj[hit]]
        return m
    m_ps, m_des = nearest(F_PS1, "S3ab", "DM"), nearest(F_DES, "RF3", "mu")
    dm = np.where(np.isfinite(m_ps), m_ps, m_des)
    keep = np.isfinite(dm)
    src = np.where(np.isfinite(m_ps), "PS1", "DES")
    A = A[keep]
    return dict(ra=A[:, 0], dec=A[:, 1], dm=dm[keep], dist=10 ** (dm[keep] / 5 - 2), pm=A[:, 3:8], ruwe=A[:, 8], gmag=A[:, 9],
                src=src[keep], sid=sid[keep], n_gaia=int(ok.sum()))


def load_all():
    return dict(BHB=load_bhb(), KG=load_kg(), RL=load_rl(), PM=load_pm())


# ============================================================================================================ sample
def sky_keep(ra, dec, band=15.0, circles=True):
    keep = np.abs(sgr_coords(ra, dec)[1]) >= band
    if circles:
        for _, a, d, rad in CIRCLES:
            keep &= sep_deg(ra, dec, a, d) > rad
    return keep


def _cat(parts):
    keys = [k for k in parts[0]]
    return {k: np.concatenate([p[k] for p in parts]) for k in keys}


def build(D, rlo=RLO, rhi=RHI, band=15.0, circles=True, use=("BHB", "KG", "RL"), use_pm=True, pm_dscale=1.0, pm_src=None, rl_shift=0.0,
          rv_keep=None, pm_keep=None, rv_dscale=1.0, rv_circles=True):
    """Star tables: rv = radial velocities (list, components), pm = proper-motion RR Lyrae. BHB rows carry both where DR4 has them."""
    rows, taken = [], None
    for name in ("BHB", "KG", "RL"):
        s = D[name]
        G = geometry(s["ra"], s["dec"], s["dist"] * rv_dscale)
        vg = s["vgsr"] + rl_shift * G["n"][:, 1] if name == "RL" else s["hrv"] + G["n"] @ VSUN
        keep = (G["r"] >= rlo) & (G["r"] < rhi) & (np.abs(vg) <= 400.0) & sky_keep(s["ra"], s["dec"], band, circles and rv_circles)
        u = unit(s["ra"], s["dec"])
        lim = 2 * math.sin(math.radians(2.0 / 3600) / 2)
        if taken is not None and len(taken):
            keep &= ~(cKDTree(taken).query(u)[0] <= lim)
        i = np.where(keep)[0]
        taken = u[i] if taken is None else np.vstack([taken, u[i]])
        if name not in use or len(i) == 0:
            continue
        d = s["dist"][i] * rv_dscale
        rows.append(dict(kind=np.array([name] * len(i)), idx=i, ra=s["ra"][i], dec=s["dec"][i], dist=d, vg=vg[i], e_rv=s["e_rv"][i],
                         mu=s["pm"][i] if "pm" in s else np.full((len(i), 5), np.nan), **{k: G[k][i] for k in G}))
    rv = _cat(rows) if rows else None
    if rv is not None and rv_keep is not None:
        k = rv_keep(rv)
        rv = {a: b[k] for a, b in rv.items()}
    s = D["PM"]
    dist = s["dist"] * pm_dscale
    G = geometry(s["ra"], s["dec"], dist)
    keep = (G["r"] >= rlo) & (G["r"] < rhi) & sky_keep(s["ra"], s["dec"], band, circles)
    if pm_src:
        keep &= s["src"] == pm_src
    if not use_pm:
        keep &= False
    i = np.where(keep)[0]
    pm = dict(kind=np.array(["PM"] * len(i)), idx=i, ra=s["ra"][i], dec=s["dec"][i], dist=dist[i], mu=s["pm"][i], src=s["src"][i], gmag=s["gmag"][i],
              ruwe=s["ruwe"][i], sid=s["sid"][i], **{k: G[k][i] for k in G})
    if pm_keep is not None:
        k = pm_keep(pm)
        pm = {a: b[k] for a, b in pm.items()}
    return dict(rv=rv, pm=pm)


# ============================================================================================================ likelihood
FD = 0.05      # distance error on the observed tangential velocity
SB = 400.0     # spread of the broad contaminant


def _pm_block(t):
    """Observed heliocentric tangential velocity, its Galactic rest-frame value, and the unscaled error matrix (km/s)."""
    kd = K * t["dist"]
    vh = np.stack([kd * t["mu"][:, 0], kd * t["mu"][:, 1]], axis=-1)
    y = vh + np.stack([t["e"] @ VSUN, t["m"] @ VSUN], axis=-1)
    e1, e2, rho = kd * t["mu"][:, 2], kd * t["mu"][:, 3], t["mu"][:, 4]
    S = np.empty((len(kd), 2, 2))
    S[:, 0, 0], S[:, 1, 1] = e1 ** 2, e2 ** 2
    S[:, 0, 1] = S[:, 1, 0] = rho * e1 * e2
    return vh, y, S


class Problem:
    """All data of one fit. Parameters: f, beta, Ux, Uy, Uz, v_r0, v_phi, chi, eps_q, eps_b."""
    def __init__(self, S, field, alpha=ALPHA0, brk=None, chi0=1.05, schi=0.03, contam=True, fix_chi=None, pub=None, drop_rv=False, fd_diag=False):
        self.fd_diag = fd_diag
        self.chi0, self.schi, self.contam, self.fix_chi, self.pub = chi0, schi, contam, fix_chi, pub
        rv, pm = S["rv"], S["pm"]
        has3 = np.isfinite(rv["mu"][:, 0]) if rv is not None else np.zeros(0, bool)
        self.set_rv({k: v[~has3] for k, v in rv.items()} if (rv is not None and not drop_rv) else None)
        self.set_3d({k: v[has3] for k, v in rv.items()} if rv is not None else None, drop_rv)
        self.set_pm(pm)
        rr = [x["r"] for x in (self.a, self.b, self.c) if x is not None]
        self.n = [0 if x is None else len(x["r"]) for x in (self.a, self.b, self.c)]
        extra = [pub[2]] if pub is not None else []
        self.tab = SigmaTable(field, np.concatenate(rr + [np.array(extra + [90.0])]), alpha, brk)
        self.nd = self.n[0] + (self.n[1] * (2 if drop_rv else 3)) + 2 * self.n[2]

    def _fd(self, vh):
        """Distance error: 5 per cent of the observed tangential velocity, along that velocity (fd_diag: on each component separately)."""
        M = FD ** 2 * np.einsum("ni,nj->nij", vh, vh)
        return M * np.eye(2) if self.fd_diag else M

    @staticmethod
    def _dirs(t, which):
        L = np.stack([t[w] for w in which], axis=1)                         # (N, k, 3)
        q = np.einsum("nkj,nj->nk", L, t["rh"])
        h = np.einsum("nkj,nj->nk", L, t["ph"])
        return q, np.concatenate([L, q[:, :, None], h[:, :, None]], axis=2)   # A: (N, k, 5)

    def set_rv(self, t):
        self.a = None
        if t is None or len(t["r"]) == 0:
            return
        q, A = self._dirs(t, ("n",))
        self.a = dict(r=t["r"], q=q[:, 0], A=A[:, 0], y=t["vg"].copy(), e2=t["e_rv"] ** 2)

    def set_3d(self, t, drop_rv):
        self.b = None
        if t is None or len(t["r"]) == 0:
            return
        vh, y, S = _pm_block(t)
        if drop_rv:
            q, A = self._dirs(t, ("e", "m"))
            self.b = dict(r=t["r"], q=q, A=A, y=y, S=S, F=self._fd(vh), k=2)
        else:
            q, A = self._dirs(t, ("n", "e", "m"))
            N = len(t["r"])
            S3, F3 = np.zeros((N, 3, 3)), np.zeros((N, 3, 3))
            S3[:, 1:, 1:] = S
            F3[:, 1:, 1:] = self._fd(vh)
            F3[:, 0, 0] = t["e_rv"] ** 2
            self.b = dict(r=t["r"], q=q, A=A, y=np.column_stack([t["vg"], y]), S=S3, F=F3, k=3)
        self.b["qq"] = np.einsum("ni,nj->nij", self.b["q"], self.b["q"])

    def set_pm(self, t):
        self.c = None
        if t is None or len(t["r"]) == 0:
            return
        vh, y, S = _pm_block(t)
        q, A = self._dirs(t, ("e", "m"))
        self.c = dict(r=t["r"], q=q, A=A, y=y, vh=vh, S=S, F=self._fd(vh), qq=np.einsum("ni,nj->nij", q, q))

    # ---- one Gaussian block: value per star, d/dC, d/dm
    @staticmethod
    def _gauss(z, C):
        k = z.shape[1]
        if k == 2:
            a, b, d = C[:, 0, 0], C[:, 0, 1], C[:, 1, 1]
            det = a * d - b * b
            W = np.empty_like(C)
            W[:, 0, 0], W[:, 1, 1], W[:, 0, 1] = d / det, a / det, -b / det
            W[:, 1, 0] = W[:, 0, 1]
            ld = np.log(det)
        else:
            W = np.linalg.inv(C)
            ld = np.linalg.slogdet(C)[1]
        w = np.einsum("nij,nj->ni", W, z)
        ln = -0.5 * (np.einsum("ni,ni->n", z, w) + ld + k * math.log(2 * math.pi))
        dC = 0.5 * (np.einsum("ni,nj->nij", w, w) - W)
        return ln, dC, w

    def lnl(self, p, grad=True, parts=False):
        f, beta, mvec, chi, eq, eb = p[0], p[1], p[2:7], p[7], p[8], p[9]
        s2, ds2 = self.tab(beta)
        g = np.zeros(10)
        tot, out, o = 0.0, {}, 0
        if self.a is not None:
            t = self.a
            N = self.n[0]
            s, ds = s2[o:o + N], ds2[o:o + N]
            o += N
            P = 1 - beta + beta * t["q"] ** 2
            V = f * f * s * P + t["e2"]
            z = t["y"] - t["A"] @ mvec
            ln = -0.5 * (np.log(2 * math.pi * V) + z * z / V)
            tot += ln.sum()
            out["rv"] = ln
            dV = 0.5 * (z * z / V - 1) / V
            g[0] += np.sum(dV * 2 * f * s * P)
            g[1] += np.sum(dV * f * f * (ds * P + s * (t["q"] ** 2 - 1)))
            g[2:7] += (z / V) @ t["A"]
        if self.b is not None:
            t = self.b
            N, k = self.n[1], t["k"]
            s, ds = s2[o:o + N], ds2[o:o + N]
            o += N
            I = np.eye(k)
            M = (1 - beta) * I + beta * t["qq"]
            C = (f * f * s)[:, None, None] * M + chi * chi * t["S"] + t["F"]
            z = t["y"] - t["A"] @ mvec
            ln, dC, w = self._gauss(z, C)
            tot += ln.sum()
            out["3d"] = ln
            dm = np.einsum("nij,nij->n", dC, M)
            g[0] += np.sum(2 * f * s * dm)
            g[1] += f * f * np.sum(ds * dm + s * np.einsum("nij,nij->n", dC, t["qq"] - I))
            g[7] += 2 * chi * np.einsum("nij,nij->", dC, t["S"])
            g[2:7] += np.einsum("ni,nij->j", w, t["A"])
        if self.c is not None:
            t = self.c
            N = self.n[2]
            s, ds = s2[o:o + N], ds2[o:o + N]
            o += N
            I = np.eye(2)
            M = (1 - beta) * I + beta * t["qq"]
            CS = chi * chi * t["S"]
            z = t["y"] - t["A"] @ mvec
            lh, dC, w = self._gauss(z, (f * f * s)[:, None, None] * M + CS + t["F"])
            if self.contam:
                lq, dCq, _ = self._gauss(t["vh"], CS)
                lb_, dCb, _ = self._gauss(t["y"], SB * SB * I + CS + t["F"])
                e0 = 1 - eq - eb
                top = np.maximum(np.maximum(lh, lq), lb_)
                ph, pq, pb = np.exp(lh - top), np.exp(lq - top), np.exp(lb_ - top)
                den = e0 * ph + eq * pq + eb * pb
                ln = top + np.log(den)
                rh, rq, rb = e0 * ph / den, eq * pq / den, eb * pb / den
                g[8] += np.sum((pq - ph) / den)
                g[9] += np.sum((pb - ph) / den)
                g[7] += 2 * chi * np.sum(rq * np.einsum("nij,nij->n", dCq, t["S"]) + rb * np.einsum("nij,nij->n", dCb, t["S"]))
                out["resp"] = np.stack([rh, rq, rb], axis=-1)
            else:
                ln, rh = lh, np.ones(N)
            tot += ln.sum()
            out["pm"] = ln
            dm = rh * np.einsum("nij,nij->n", dC, M)
            g[0] += np.sum(2 * f * s * dm)
            g[1] += f * f * np.sum(ds * dm + rh * s * np.einsum("nij,nij->n", dC, t["qq"] - I))
            g[7] += 2 * chi * np.sum(rh * np.einsum("nij,nij->n", dC, t["S"]))
            g[2:7] += np.einsum("n,ni,nij->j", rh, w, t["A"])
        if self.pub is not None:
            S, e, _ = self.pub
            sr = math.sqrt(s2[o])
            dz = (f * sr - S) / e
            tot += -0.5 * dz * dz
            g[0] += -dz * sr / e
            g[1] += -dz * f * 0.5 * ds2[o] / sr / e
        if self.fix_chi is None:
            dz = (chi - self.chi0) / self.schi
            tot += -0.5 * dz * dz
            g[7] += -dz / self.schi
        if parts:
            return tot, out
        return tot, g

    # ---- optimiser
    SC = np.array([0.1, 0.3, 20.0, 20.0, 20.0, 20.0, 20.0, 0.03, 0.02, 0.02])
    LO = np.array([0.05, -4.0, -600.0, -600.0, -600.0, -400.0, -600.0, 0.5, 0.0, 0.0])
    HI = np.array([5.0, 0.95, 600.0, 600.0, 600.0, 400.0, 600.0, 2.0, 0.15, 0.15])

    def bounds(self, fixf=None):
        lo, hi = self.LO.copy(), self.HI.copy()
        if fixf is not None:
            lo[0] = hi[0] = fixf
        if self.fix_chi is not None:
            lo[7] = hi[7] = self.fix_chi
        if not self.contam or self.c is None:
            lo[8:] = hi[8:] = 0.0
        return lo, hi

    def maximise(self, p0, fixf=None):
        lo, hi = self.bounds(fixf)
        free = hi > lo
        base = np.clip(np.asarray(p0, float), lo, hi)
        sc = self.SC

        def fun(x):
            p = base.copy()
            p[free] = x * sc[free]
            v, g = self.lnl(p)
            if not np.isfinite(v):
                return 1e12, np.zeros(free.sum())
            return -v, -g[free] * sc[free]
        x = base[free] / sc[free]
        b = list(zip(lo[free] / sc[free], hi[free] / sc[free]))
        for _ in range(3):
            r = minimize(fun, x, jac=True, method="L-BFGS-B", bounds=b, options=dict(maxiter=600, ftol=1e-13, gtol=1e-6, maxcor=20))
            done = np.max(np.abs(r.x - x)) < 1e-4
            x = r.x
            if done:
                break
        p = base.copy()
        p[free] = x * sc[free]
        return -r.fun, p

    def start(self, f=1.0, beta=0.2):
        c = self.fix_chi if self.fix_chi is not None else self.chi0
        return np.array([f, beta, 0, -10, -10, 0, 0, c, 0.01, 0.01], float)

    def fit(self, profile=True, starts=((1.0, 0.2), (0.8, -1.0), (1.1, 0.75))):
        best = None
        vals = []
        for f0, b0 in starts:
            v, p = self.maximise(self.start(f0, b0))
            vals.append(v)
            if best is None or v > best[0]:
                best = (v, p)
        L, p = best
        res = dict(lnl=L, p=p, f=p[0], beta=p[1], starts_spread=float(max(vals) - min(vals)))
        s2 = self.tab(p[1])[0][-1]
        res["sr90"], res["st90"] = p[0] * math.sqrt(s2), p[0] * math.sqrt(s2 * (1 - p[1]))
        if profile:
            res["lo"], res["hi"] = self._side(L, p, -1), self._side(L, p, +1)
            res["sig"] = 0.5 * (res["hi"] - res["lo"])
        return res

    def _side(self, L, p, sgn):
        warm = [p.copy()]

        def h(f):
            v, q = self.maximise(warm[0], fixf=f)
            warm[0] = q
            return v - L + 0.5
        a, step = p[0], 0.05
        ha = 0.5
        for _ in range(40):
            b = max(a + sgn * step, 0.06)
            hb = h(b)
            if hb < 0:
                return brentq(h, min(a, b), max(a, b), xtol=1e-4)
            a, ha = b, hb
            step *= 1.3
        return b


# ============================================================================================================ error scale on satellites
def measure_chi(PM, reml=True, subset=None, quiet=True):
    """Common factor on the DR4 proper-motion errors from RR Lyrae inside satellites; own mean motion per system; 10 km/s internal spread."""
    groups = []
    for name, rad in SATS:
        _, a, d, _ = [c for c in CIRCLES if c[0] == name][0]
        k = np.where(sep_deg(PM["ra"], PM["dec"], a, d) <= rad)[0]
        if len(k) == 0:
            continue
        med = np.median(PM["dm"][k])
        k = k[np.abs(PM["dm"][k] - med) <= 0.35]
        if subset is not None:
            k = k[subset[k]]
        if len(k) < 3:
            continue
        D = 10 ** (np.median(PM["dm"][k]) / 5 - 2)
        m = PM["pm"][k]
        S = np.empty((len(k), 2, 2))
        S[:, 0, 0], S[:, 1, 1] = m[:, 2] ** 2, m[:, 3] ** 2
        S[:, 0, 1] = S[:, 1, 0] = m[:, 4] * m[:, 2] * m[:, 3]
        groups.append(dict(name=name, k=k, y=m[:, :2], S=S, s0=(10.0 / (K * D)) ** 2, keep=np.ones(len(k), bool), D=D, g=PM["gmag"][k]))

    def pieces(g, chi):
        C = chi * chi * g["S"] + g["s0"] * np.eye(2)
        W = np.linalg.inv(C)
        kk = g["keep"]
        H = W[kk].sum(0)
        mu = np.linalg.solve(H, np.einsum("nij,nj->i", W[kk], g["y"][kk]))
        z = g["y"] - mu
        q = np.einsum("ni,nij,nj->n", z, W, z)
        return C, H, mu, q

    def nll(chi, ml=False):
        t = 0.0
        for g in groups:
            C, H, mu, q = pieces(g, chi)
            kk = g["keep"]
            t += 0.5 * (q[kk].sum() + np.linalg.slogdet(C[kk])[1].sum())
            if reml and not ml:
                t += 0.5 * np.linalg.slogdet(H)[1]
        return t

    def solve(ml=False):
        c = np.linspace(0.6, 2.0, 141)
        v = [nll(x, ml) for x in c]
        i = int(np.argmin(v))
        r = minimize(lambda x: nll(x[0], ml), [c[i]], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9))
        c0, v0 = r.x[0], r.fun
        lo = brentq(lambda x: nll(x, ml) - v0 - 0.5, 0.3 * c0, c0)
        hi = brentq(lambda x: nll(x, ml) - v0 - 0.5, c0, 3 * c0)
        return c0, 0.5 * (hi - lo)
    for it in range(50):
        chi, err = solve()
        changed = False
        for g in groups:
            q = pieces(g, chi)[3]
            new = np.sqrt(q) <= 4.0
            if np.any(new != g["keep"]):
                g["keep"], changed = new, True
        if not changed:
            break
    chi, err = solve()
    ml = solve(ml=True)
    per = []
    for g in groups:
        gg = groups
        C, H, mu, q = pieces(g, chi)
        kk = g["keep"]
        groups_save, groups = groups, [g]
        try:
            c1, e1 = solve()
        finally:
            groups = groups_save
        per.append(dict(name=g["name"], n=int(kk.sum()), clipped=int((~kk).sum()), mean_pm=[float(mu[0]), float(mu[1])], chi=float(c1), err=float(e1),
                        gmed=float(np.median(g["g"][kk])), D=float(g["D"])))
    used = np.concatenate([g["k"][g["keep"]] for g in groups])
    return dict(chi=float(chi), err=float(err), chi_ml=float(ml[0]), err_ml=float(ml[1]), n=int(sum(g["keep"].sum() for g in groups)),
                clipped=int(sum((~g["keep"]).sum() for g in groups)), systems=per, used=used)


# ============================================================================================================ mocks
def mock(S, field, rng, f=1.0, beta=0.3, U=(0.0, -17.0, -31.0), vr0=-20.0, vphi=-10.0, chi=1.05, eq=0.01, eb=0.01, alpha=ALPHA0):
    """Same positions and errors, invented speeds."""
    out = {}
    mvec = np.array([*U, vr0, vphi])
    for key in ("rv", "pm"):
        t = S[key]
        if t is None:
            out[key] = None
            continue
        t = dict(t)
        N = len(t["r"])
        s = f * np.sqrt(field.sr2(t["r"], beta, alpha))
        rh, ph = t["rh"], t["ph"]
        th = np.cross(ph, rh)
        g = rng.normal(size=(N, 3))
        v = mvec[:3] + mvec[3] * rh + mvec[4] * ph + s[:, None] * (g[:, :1] * rh + math.sqrt(1 - beta) * (g[:, 1:2] * th + g[:, 2:3] * ph))
        if key == "pm":
            u = rng.random(N)
            wide = u < eb
            v[wide] = rng.normal(size=(wide.sum(), 3)) * SB
            quas = (u >= eb) & (u < eb + eq)
        else:
            quas = np.zeros(N, bool)
            t["vg"] = np.sum(v * t["n"], axis=1) + rng.normal(size=N) * t["e_rv"]
        vh = v - VSUN
        kd = K * t["dist"]
        dd = 1 + FD * rng.normal(size=N)
        ma = np.sum(vh * t["e"], axis=1) * dd / kd
        md = np.sum(vh * t["m"], axis=1) * dd / kd
        ma[quas] = md[quas] = 0.0
        mu = t["mu"].copy()
        z1, z2, rho = rng.normal(size=N), rng.normal(size=N), mu[:, 4]
        mu[:, 0] = ma + chi * mu[:, 2] * z1
        mu[:, 1] = md + chi * mu[:, 3] * (rho * z1 + np.sqrt(1 - rho ** 2) * z2)
        t["mu"] = mu
        out[key] = t
    return out


_G = {}


def _init(payload):
    _G.update(payload)


def _mock_job(a):
    seed, ftrue, schi = a
    rng = np.random.default_rng([20261222, seed, int(round(1000 * ftrue))])
    M = mock(_G["S"], _G["field"], rng, f=ftrue)
    P = Problem(M, _G["field"], chi0=1.05 + schi * rng.normal(), schi=schi)
    r = P.fit()
    return [seed, ftrue, r["f"], r["lo"], r["hi"], r["beta"], r["sr90"], r["st90"], r["starts_spread"], r["p"][7], r["p"][8], r["p"][9]]


def pool_map(func, jobs, payload, workers=4, chunk=5):
    import multiprocessing as mp
    if workers <= 1:
        _init(payload)
        return [func(j) for j in jobs]
    with mp.get_context("spawn").Pool(workers, initializer=_init, initargs=(payload,)) as P:
        return P.map(func, jobs, chunksize=chunk)


# ============================================================================================================ output
class Log:
    def __init__(self, path):
        self.fh = open(path, "w")

    def __call__(self, s=""):
        print(s, flush=True)
        self.fh.write(str(s) + "\n")
        self.fh.flush()


def known(say, D, F):
    ok = True

    def chk(name, good, txt):
        nonlocal ok
        ok &= bool(good)
        say(f"  [{'PASS' if good else 'FAIL'}] {name}: {txt}")
    say("KNOWN ANSWERS")
    # geometry against astropy, with full space velocities
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
    gc = Galactocentric(galcen_distance=R0 * u.kpc, z_sun=ZSUN * u.kpc, galcen_v_sun=CartesianDifferential(VSUN * u.km / u.s))
    ra, dec = np.array([269.4520769586187, 80.89, 13.0, 200.0, 350.0]), np.array([4.693364966, -69.76, -72.8, 45.0, -10.0])
    di, pa, pd, rv = np.array([0.00182, 49.6, 62.0, 95.0, 110.0]), np.array([-801.551, 1.91, 0.7, -0.4, 0.3]), np.array([10362.394, 0.23, -1.2, -0.6, 0.2]), \
        np.array([-110.51, 262.2, 145.6, 80.0, -120.0])
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=di * u.kpc, pm_ra_cosdec=pa * u.mas / u.yr, pm_dec=pd * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(gc)
    ref_x = np.stack([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)], -1)
    ref_v = np.stack([c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)], -1)
    G = geometry(ra, dec, di)
    mine = VSUN + rv[:, None] * G["n"] + (K * di * pa)[:, None] * G["e"] + (K * di * pd)[:, None] * G["m"]
    # tolerance: 1 arcsec of direction. My axes and astropy's differ by a roll of 0.30 arcsec about the direction to the centre, because astropy rounds the
    # roll angle while this file projects the north Galactic pole; at 110 kpc that is 1.6e-4 kpc and under 0.001 km/s.
    chk("frame against astropy (Barnard's star, LMC, SMC, two made-up far stars)", np.max(np.linalg.norm(G["pos"] - ref_x, axis=1) / np.maximum(di, 1)) < 4.85e-6 and np.max(np.abs(mine - ref_v)) < 0.01,
        f"largest difference {np.max(np.abs(G['pos'] - ref_x)):.1e} kpc, {np.max(np.abs(mine - ref_v)):.1e} km/s; LMC speed {np.linalg.norm(mine[1]):.1f} km/s")
    g2 = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic
    l, b = lb(ra, dec)
    chk("l, b against astropy (tolerance 1 arcsec)", max(np.max(np.abs(l - g2.l.deg)), np.max(np.abs(b - g2.b.deg))) < 2.8e-4, f"largest difference {max(np.max(np.abs(l - g2.l.deg)), np.max(np.abs(b - g2.b.deg))):.1e} deg")
    s0 = SkyCoord(l=5.569 * u.deg, b=-14.166 * u.deg, frame="galactic").icrs
    lam, bb = sgr_coords(np.array([s0.ra.deg]), np.array([s0.dec.deg]))
    chk("Sagittarius core at the origin of its band", min(lam[0], 360 - lam[0]) < 2 and abs(bb[0]) < 2, f"Lambda {lam[0]:.2f}, B {bb[0]:.2f}")
    # K1
    worst = 0.0
    s = np.logspace(1, 4, 1201)
    for gam in (-1.0, -0.8, -1.3):
        for al, be in ((4.4, 0.3), (3.9, 0.9), (4.9, -3.0), (4.4, 0.95)):
            fl = Field(s, 1e-11 * (s / 90.0) ** gam)
            ex = 1e-11 * (90.0 / 90.0) ** gam * 90.0 * KPC_M / 1e6 / (al - 2 * be - gam - 1)
            worst = max(worst, abs(fl.sr2(90.0, be, al) / ex - 1))
            tb = SigmaTable(fl, [90.0], al)(be + 0.0037)[0][0]
            ex2 = 1e-11 * 90.0 * KPC_M / 1e6 / (al - 2 * (be + 0.0037) - gam - 1)
            worst = max(worst, abs(tb / ex2 - 1)) if be < 0.95 else worst
    chk("K1 Jeans integral against the closed form", worst < 1e-3, f"largest error {worst:.1e}")
    q = 0.0
    from scipy.integrate import quad
    for be, brk in ((0.3, None), (-1.0, None), (0.3, (103.0, 7.5))):
        fl = F["B_canonical"]
        n = lambda x: x ** -4.4 if (brk is None or x < 103.0) else 103.0 ** (-4.4 + 7.5) * x ** -7.5
        I = sum(quad(lambda x: n(x) * x ** (2 * be) * fl.g_at(x), a, bb_, epsrel=1e-9, limit=800)[0] for a, bb_ in ((90, 99.48), (99.48, 103), (103, 300), (300, 3000), (3000, 10000)))
        q = max(q, abs(I * KPC_M / 1e6 / (n(90.0) * 90.0 ** (2 * be)) / fl.sr2(90.0, be, 4.4, brk) - 1))
    chk("K1b the same integral by adaptive quadrature on form B's own pull (also with the break of v6)", q < 1e-3, f"largest difference {q:.1e}")
    # K2
    ref = {"B_canonical": (174.9, 174.4, 174.0, 175.6, 175.4, 172.3), "B_alt": (182.9, 182.3, 181.9, 181.9, 180.1, 175.5)}
    rr = np.array([80, 90, 100, 120, 150, 200.0])
    w = max(np.max(np.abs(F[k].vc(rr) / np.array(v) - 1)) for k, v in ref.items())
    chk("K2 circular speeds of section 2", w < 3e-3, f"largest difference {100 * w:.3f} per cent; canonical at 90 kpc {F['B_canonical'].vc(90.0):.2f}, alt {F['B_alt'].vc(90.0):.2f}")
    w = np.max(np.abs(F["H"].vc(rr[:5]) / np.array([182.7, 180.0, 177.4, 172.3, 165.3]) - 1))
    m = [F[k].g_at(80.0) * (80 * KPC_M) ** 2 / 6.6743e-11 / 1.98841e30 / 1e11 for k in ("B_canonical", "B_alt")]
    chk("K2 comparator H and RAW1's masses at 80 kpc", w < 3e-3 and abs(m[0] / 5.691 - 1) < 3e-3 and abs(m[1] / 6.218 - 1) < 3e-3, f"H {100 * w:.3f} per cent; masses {m[0]:.3f} / {m[1]:.3f} e11")
    pr = []
    for be in (-0.5, 0, 0.3, 0.5, 0.8):
        sr = math.sqrt(F["B_canonical"].sr2(90.0, be, 4.4))
        pr.append((sr, sr * math.sqrt(1 - be)))
    exp = [(75, 92), (83, 83), (89, 75), (94, 67), (104, 46)]
    chk("predicted (sigma_r, sigma_t) of section 2", max(abs(a - c) for p, e in zip(pr, exp) for a, c in zip(p, e)) < 1.0, "; ".join(f"{a:.1f}, {b_:.1f}" for a, b_ in pr))
    # K3
    b3 = D["BHB"]
    G = geometry(b3["ra"], b3["dec"], b3["dist"])
    vg = b3["hrv"] + G["n"] @ VSUN
    k3 = (G["r"] >= 55) & (G["r"] < 80) & (np.abs(sgr_coords(b3["ra"], b3["dec"])[1]) >= 15) & (np.abs(vg) <= 400)
    sd = simple_dispersion(vg[k3], b3["e_rv"][k3])
    chk("K3 RAW1's BHB stars at 55 to 80 kpc", k3.sum() == 125 and abs(sd[1] - 95.3) <= 0.5, f"{k3.sum()} stars, {sd[1]:.1f} km/s")
    return ok


def simple_dispersion(v, e):
    """Gaussian with free mean and spread, measurement errors added: mean, spread, error of the spread."""
    v, e = np.asarray(v, float), np.asarray(e, float)

    def nll(ls, full=False):
        V = math.exp(2 * ls) + e ** 2
        m = np.sum(v / V) / np.sum(1 / V)
        t = 0.5 * np.sum(np.log(V) + (v - m) ** 2 / V)
        return (t, m) if full else t
    g = np.log(np.linspace(5, 400, 400))
    i = int(np.argmin([nll(x) for x in g]))
    r = minimize(lambda x: nll(x[0]), [g[i]], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-10))
    L, m = nll(r.x[0], True)
    try:
        lo = brentq(lambda x: nll(x) - L - 0.5, r.x[0] - 3, r.x[0])
        hi = brentq(lambda x: nll(x) - L - 0.5, r.x[0], r.x[0] + 3)
        err = 0.5 * (math.exp(hi) - math.exp(lo))
    except ValueError:
        err = float("nan")
    return m, math.exp(r.x[0]), err


def counts(say, D, S):
    say("COUNTS after all cuts (no speed used beyond the 400 km/s cut)")
    rv, pm = S["rv"], S["pm"]
    t = {k: int(np.sum(rv["kind"] == k)) for k in ("BHB", "KG", "RL")}
    n3 = int(np.sum(np.isfinite(rv["mu"][:, 0])))
    b = lb(pm["ra"], pm["dec"])[1]
    kd = K * pm["dist"]
    med = np.median(np.concatenate([kd * pm["mu"][:, 2], kd * pm["mu"][:, 3]]))
    say(f"  80 to 120 kpc: {t}; BHB with DR4 proper motion {n3}; PM {len(pm['r'])} (PS1 {np.sum(pm['src'] == 'PS1')}, DES {np.sum(pm['src'] == 'DES')}; north {np.sum(b > 0)}); "
        f"median error {med:.0f} km/s per component")
    return dict(**t, BHB_with_pm=n3, PM=len(pm["r"]), PM_PS1=int(np.sum(pm["src"] == "PS1")), PM_DES=int(np.sum(pm["src"] == "DES")), PM_north=int(np.sum(b > 0)), PM_median_error=float(med))


# ============================================================================================================ independent check of the fit: a sampler
def sample(P, p0, nwalk=40, nstep=2500, burn=700, seed=1):
    """Affine-invariant ensemble sampler (Goodman and Weare 2010), flat priors inside the bounds. Returns the chain of the free parameters."""
    rng = np.random.default_rng(seed)
    lo, hi = P.bounds()
    free = np.where(hi > lo)[0]
    lo, hi, base = lo[free], hi[free], np.asarray(p0, float).copy()

    def lp(x):
        if np.any(x < lo) or np.any(x > hi):
            return -np.inf
        q = base.copy()
        q[free] = x
        return P.lnl(q)[0]
    X = np.empty((nwalk, len(free)))
    for w in range(nwalk):
        X[w] = np.clip(base[free] + 0.3 * P.SC[free] * rng.normal(size=len(free)), lo + 1e-6, hi - 1e-6)
    L = np.array([lp(x) for x in X])
    half, chain, acc = nwalk // 2, [], 0
    for t in range(nstep):
        for h in (0, 1):
            me, other = np.arange(half) + h * half, np.arange(half) + (1 - h) * half
            z = (1 + rng.random(half)) ** 2 / 2.0
            j = rng.choice(other, half)
            for a, (w, zz, jj) in enumerate(zip(me, z, j)):
                y = X[jj] + zz * (X[w] - X[jj])
                ly = lp(y)
                if math.log(rng.random()) < (len(free) - 1) * math.log(zz) + ly - L[w]:
                    X[w], L[w] = y, ly
                    acc += 1
        if t >= burn:
            chain.append(X.copy())
    C = np.concatenate(chain)
    out = np.tile(base, (len(C), 1))
    out[:, free] = C
    return out, acc / (nstep * nwalk)


def chain_summary(P, C):
    s2 = np.array([P.tab(b)[0][-1] for b in C[::7, 1]])
    c = C[::7]
    sr = c[:, 0] * np.sqrt(s2)
    st = sr * np.sqrt(1 - c[:, 1])

    def q(x):
        a, m, b = np.percentile(x, [16, 50, 84])
        return [float(m), float(0.5 * (b - a)), float(a), float(b)]
    return dict(f=q(c[:, 0]), beta=q(c[:, 1]), sr90=q(sr), st90=q(st), chi=q(c[:, 7]), Ux=q(c[:, 2]), Uy=q(c[:, 3]), Uz=q(c[:, 4]), vr0=q(c[:, 5]), vphi=q(c[:, 6]), eps_q=q(c[:, 8]), eps_b=q(c[:, 9]))


# ============================================================================================================ the test (sections 5 and 6 of the rules)
def word(z, sf):
    if not (sf <= 0.15):
        return "NO VERDICT"
    if abs(z) <= 2:
        return "PASSES"
    side = "COLD" if z < 0 else "HOT"
    return ("LEANS " if abs(z) <= 3 else "FAILS ") + side


def mock_summary(M):
    a = M[M[:, 1] == 1.0]
    f = a[:, 2]
    return dict(n=len(a), mean=float(f.mean()), err_of_mean=float(f.std(ddof=1) / math.sqrt(len(f))), scatter=float(f.std(ddof=1)), median=float(np.median(f)),
                mean_halfwidth=float(np.mean(0.5 * (a[:, 4] - a[:, 3]))), coverage68=float(np.mean((a[:, 3] <= 1.0) & (a[:, 4] >= 1.0))),
                beta_mean=float(a[:, 5].mean()), beta_scatter=float(a[:, 5].std(ddof=1)), sr90_mean=float(a[:, 6].mean()), sr90_scatter=float(a[:, 6].std(ddof=1)),
                st90_mean=float(a[:, 7].mean()), st90_scatter=float(a[:, 7].std(ddof=1)), worst_start_spread=float(a[:, 8].max()))


PUBLISHED = {"K giants 101.4 +- 6.1 at 92 kpc": (101.4, 6.1, 92.0), "H3+ giants 77 +- 4.5 at 100 kpc": (77.0, 4.5, 100.0), "Keck RR Lyrae 70.0 +- 7.0 at 100 kpc": (70.0, 7.0, 100.0)}


def clip_rv(D, field, kw, nsig=3.0):
    """v3: radial velocities more than nsig (total) sigma from the fitted model are dropped, the fit repeated until nothing changes."""
    drop = set()
    for _ in range(20):
        S = build(D, rv_keep=lambda t: np.array([(k, int(i)) not in drop for k, i in zip(t["kind"], t["idx"])]))
        p = Problem(S, field, **kw).fit(profile=False)["p"]
        t = S["rv"]
        q = np.sum(t["n"] * t["rh"], axis=1)
        mean = t["n"] @ p[2:5] + p[5] * q + p[6] * np.sum(t["n"] * t["ph"], axis=1)
        V = p[0] ** 2 * field.sr2(t["r"], p[1], ALPHA0) * (1 - p[1] + p[1] * q ** 2) + t["e_rv"] ** 2
        bad = np.abs(t["vg"] - mean) > nsig * np.sqrt(V)
        if not bad.any():
            break
        drop |= {(k, int(i)) for k, i in zip(t["kind"][bad], t["idx"][bad])}
    return S, sorted(drop)


def graded(foot, kw, F, D, S, bias, scatter):
    """Everything of sections 5 and 6 for one footing. Variants keep the nominal bias factor and sigma_f."""
    fld = F["B_" + foot]
    P = Problem(S, fld, **kw)
    r = P.fit()
    fa = {a: Problem(S, fld, alpha=a, **kw).fit(profile=False)["f"] for a in (3.9, 4.9)}
    s_alpha = 0.5 * abs(fa[4.9] - fa[3.9])
    s_stat = max(r["sig"], scatter)
    sf = math.hypot(s_stat, s_alpha)
    f = r["f"] / bias
    z = (f - 1) / sf
    out = dict(n_rv_only=P.n[0], n_bhb_3d=P.n[1], n_pm=P.n[2], f_raw=r["f"], f=f, interval_raw=[r["lo"], r["hi"]], sigma_profile=r["sig"], sigma_stat=s_stat, sigma_alpha=s_alpha,
               f_alpha_3p9=fa[3.9] / bias, f_alpha_4p9=fa[4.9] / bias, sigma_f=sf, z=z, word=word(z, sf), beta=r["beta"], sigma_r_90=r["sr90"], sigma_t_90=r["st90"],
               U=r["p"][2:5].tolist(), v_r0=float(r["p"][5]), v_phi=float(r["p"][6]), chi=float(r["p"][7]), eps_q=float(r["p"][8]), eps_b=float(r["p"][9]), p=r["p"].tolist(),
               lnl=r["lnl"], vc90_model=float(fld.vc(90.0)), vc90_measured=f * float(fld.vc(90.0)), start_spread=r["starts_spread"])
    V = {}

    def add(name, prob, note=""):
        q = prob.fit(profile=False)
        g = q["f"] / bias
        V[name] = dict(f=g, z=(g - 1) / sf, word=word((g - 1) / sf, sf), beta=q["beta"], sigma_r_90=q["sr90"], sigma_t_90=q["st90"], chi=float(q["p"][7]), n=prob.n, note=note)
    add("v1 chi = 1", Problem(S, fld, fix_chi=1.0, **kw))
    add("v2 no contamination parts", Problem(S, fld, contam=False, **kw))
    S3, dropped = clip_rv(D, fld, kw)
    add("v3 radial velocities clipped at 3 sigma", Problem(S3, fld, **kw), f"{len(dropped)} dropped")
    add("v4 Sagittarius band 20 deg", Problem(build(D, band=20.0), fld, **kw))
    add("v5 the law at every radius (no Rule 6)", Problem(S, F["law_" + foot], **kw))
    add("v6 counts steepen to r^-7.5 beyond 103 kpc", Problem(S, fld, brk=(103.0, 7.5), **kw))
    add("v7 without the BHB", Problem(build(D, use=("KG", "RL")), fld, **kw))
    add("v8 without the K giants", Problem(build(D, use=("BHB", "RL")), fld, **kw))
    add("v9 without the RR Lyrae radial velocities", Problem(build(D, use=("BHB", "KG")), fld, **kw))
    add("v10 window 80 to 100 kpc", Problem(build(D, rhi=100.0), fld, **kw))
    add("v11 PS1 stars only in PM", Problem(build(D, pm_src="PS1"), fld, **kw))
    add("v12a PM distances x 1.05", Problem(build(D, pm_dscale=1.05), fld, **kw))
    add("v12b PM distances x 0.95", Problem(build(D, pm_dscale=0.95), fld, **kw))
    add("v13 RR Lyrae speeds, solar rotation +20 km/s", Problem(build(D, rl_shift=20.0), fld, **kw))
    add("v13 RR Lyrae speeds, solar rotation -20 km/s", Problem(build(D, rl_shift=-20.0), fld, **kw))
    out["variants"] = V
    out["fragile"] = sorted(k for k, v in V.items() if v["word"] != out["word"])
    C = {}
    for name, pub in PUBLISHED.items():
        q = Problem(S, fld, drop_rv=True, pub=pub, **kw)
        w = q.fit()
        g = w["f"] / bias
        C[name] = dict(f=g, z=(g - 1) / sf, word=word((g - 1) / sf, sf), beta=w["beta"], own_sigma_stat=w["sig"], sigma_r_90=w["sr90"], sigma_t_90=w["st90"], n=q.n)
    out["contested_fits"] = C
    out["contested"] = sorted(k for k, v in C.items() if v["word"] != out["word"])
    out["full_word"] = out["word"] + (", FRAGILE (" + "; ".join(x.split(" ")[0] for x in out["fragile"]) + ")" if out["fragile"] else "") \
        + (", CONTESTED (" + "; ".join(x.split(" at ")[0] for x in out["contested"]) + ")" if out["contested"] else "")
    return out


def comparator(name, kw, F, S, bias, scatter):
    r = Problem(S, F[name], **kw).fit()
    fa = [Problem(S, F[name], alpha=a, **kw).fit(profile=False)["f"] for a in (3.9, 4.9)]
    sa = 0.5 * abs(fa[1] - fa[0])
    sf = math.hypot(max(r["sig"], scatter), sa)
    f = r["f"] / bias
    return dict(f=f, sigma_stat=max(r["sig"], scatter), sigma_alpha=sa, sigma_f=sf, z=(f - 1) / sf, beta=r["beta"], sigma_r_90=r["sr90"], sigma_t_90=r["st90"], vc90_model=float(F[name].vc(90.0)))


# ============================================================================================================ a critical look (point 5), apart from the word
def cut(S, frv, fpm=None):
    fpm = frv if fpm is None else fpm
    out = {}
    for k, f in (("rv", frv), ("pm", fpm)):
        t = S[k]
        q = f(t)
        out[k] = {a: v[q] for a, v in t.items()}
    return out


def glat(t):
    return lb(t["ra"], t["dec"])[1]


def everyone(t):
    return np.ones(len(t["ra"]), bool)


def north(t):
    return glat(t) > 0


def south(t):
    return glat(t) < 0


def pisces_box(t):
    return (t["ra"] > 340) & (np.abs(t["dec"]) < 8) & (t["dist"] > 75) & (t["dist"] < 100)


SMALL = [("Phoenix II", 354.99, -54.41), ("Grus I", 344.18, -50.16), ("Indus I", 317.20, -51.16), ("Pictor I", 70.95, -50.28), ("Horologium I", 43.88, -54.11), ("Horologium II", 49.13, -50.02),
         ("Reticulum III", 56.36, -60.45), ("Eridanus III", 35.69, -52.28), ("Aquarius II", 338.48, -9.33), ("Virgo I", 180.04, -0.68), ("Pegasus IV", 328.54, 26.62)]


def in_small(t):
    k = np.zeros(len(t["ra"]), bool)
    for _, a, d in SMALL:
        k |= sep_deg(t["ra"], t["dec"], a, d) < 0.5
    return k


def _ms_frame():
    """Magellanic Stream coordinates (Nidever et al. 2008): pole l 188.5, b -7.5; longitude 0 at the LMC."""
    b, l = math.radians(-7.5), math.radians(188.5)
    pole = np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    v = unit(80.89, -69.76) @ GAL.T
    x = v - (v @ pole) * pole
    x /= np.linalg.norm(x)
    return pole, x, np.cross(pole, x)


MS = _ms_frame()


def ms_coords(t):
    v = unit(t["ra"], t["dec"]) @ GAL.T
    return np.degrees(np.arctan2(v @ MS[2], v @ MS[1])), np.degrees(np.arcsin(np.clip(v @ MS[0], -1, 1)))


def in_strip(t, w):
    L, b = ms_coords(t)
    return (np.abs(b) < w) & (L > -150) & (L < 30) & south(t)


def strip_motion(pm, q, chi):
    """Mean rest-frame speed of proper-motion stars along the Stream (positive = the way the LMC moves), and the spread."""
    vh, y, E = _pm_block(pm)
    v = unit(pm["ra"], pm["dec"]) @ GAL.T
    eL = np.cross(MS[0], v)
    eL /= np.linalg.norm(eL, axis=1)[:, None]
    a, d = np.radians(pm["ra"]), np.radians(pm["dec"])
    e = np.stack([-np.sin(a), np.cos(a), 0 * a], -1) @ GAL.T
    m = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1) @ GAL.T
    c1, c2 = np.sum(e * eL, 1), np.sum(m * eL, 1)
    vL = y[:, 0] * c1 + y[:, 1] * c2
    s = chi * np.sqrt(c1 ** 2 * E[:, 0, 0] + 2 * c1 * c2 * E[:, 0, 1] + c2 ** 2 * E[:, 1, 1])
    mean, sp, _ = simple_dispersion(vL[q], s[q])
    return float(mean), float(1 / math.sqrt(np.sum(1 / (s[q] ** 2 + sp ** 2)))), float(sp)


def sideways_spread(pm, q, chi):
    """Direct estimate without any model of the pull: isotropic spread of the two sideways components about a free drift vector (sigma_t^2 may come out negative)."""
    vh, y, E = _pm_block(pm)
    A = np.stack([pm["e"][q], pm["m"][q]], 1)
    Y, C0 = y[q], chi ** 2 * E[q] + FD ** 2 * np.einsum("ni,nj->nij", vh[q], vh[q])
    low = np.min(np.linalg.eigvalsh(C0))

    def nll(s2):
        if s2 <= -low:
            return np.inf
        W = np.linalg.inv(C0 + s2 * np.eye(2))
        H = np.einsum("nki,nkl,nlj->ij", A, W, A)
        z = Y - A @ np.linalg.solve(H, np.einsum("nki,nkl,nl->i", A, W, Y))
        return 0.5 * (np.einsum("ni,nij,nj->", z, W, z) - np.linalg.slogdet(W)[1].sum() + np.linalg.slogdet(H)[1])
    g = np.arange(-6000.0, 40001.0, 50.0)
    v = np.array([nll(x) for x in g])
    k = int(np.argmin(v))
    ok = g[v < v[k] + 0.5]

    def root(x):
        return math.copysign(math.sqrt(abs(x)), x)
    return dict(n=int(np.sum(q)), sigma_t2=float(g[k]), sigma_t=root(g[k]), lo=root(ok.min()), hi=root(ok.max()), median_error=float(np.median(np.sqrt(0.5 * (E[q][:, 0, 0] + E[q][:, 1, 1])))))


def parallax_scale(sid, dist):
    """Independent check of the error scale: scatter of the parallaxes of far stars (true value known to be about 0.01 mas), zero point free, 4.4-sigma clip."""
    w = np.array([PLX[int(i)] for i in sid])
    x, e = w[:, 0] - 1 / dist, w[:, 1]
    m = np.sum(x / e ** 2) / np.sum(1 / e ** 2)
    k = np.abs((x - m) / e) < 4.4
    m = np.sum(x[k] / e[k] ** 2) / np.sum(1 / e[k] ** 2)
    n = int(k.sum())
    c = math.sqrt(np.sum(((x[k] - m) / e[k]) ** 2) / (n - 1))
    return dict(n=n, scale=c, err=c / math.sqrt(2 * (n - 1)), clipped=int((~k).sum()))


def keck_check(R):
    """For each star of the Keck list: is it in PS1's full RR Lyrae table (any score), its S3ab there, and is it in the Gaia DR4 RRab list? 2 arcsec."""
    nm, rows = read_tsv(F_PS1)
    a, d, s3 = (col(nm, rows, c) for c in ("RAJ2000", "DEJ2000", "S3ab"))
    ra, dec = [], []
    with open(F_RRL) as fh:
        for r in csv.DictReader(fh):
            ra.append(float(r["ra"]))
            dec.append(float(r["dec"]))
    U = unit(R["ra"], R["dec"])
    lim = 2 * math.sin(math.radians(2.0 / 3600) / 2)
    d1, j1 = cKDTree(unit(a, d)).query(U)
    d2, _ = cKDTree(unit(np.array(ra), np.array(dec))).query(U)
    return dict(ps1=d1 < lim, s3ab=np.where(d1 < lim, s3[j1], np.nan), gaia=d2 < lim, near_ps1=np.degrees(d1) * 3600, near_gaia=np.degrees(d2) * 3600)


PLX = {}


def load_plx():
    with open(F_RRL) as fh:
        for r in csv.DictReader(fh):
            PLX[int(r["source_id"])] = (float(r["parallax"]), float(r["parallax_error"]))


def _split_job(a):
    """One catalogue drawn from the common best fit; fitted whole, north and south. seed < 0 is the real catalogue."""
    seed, p, chi0, schi = a
    fld = _G["field"]
    if seed < 0:
        M, c0 = _G["S"], chi0
    else:
        rng = np.random.default_rng([555, seed])
        M = mock(_G["S"], fld, rng, f=p[0], beta=p[1], U=p[2:5], vr0=p[5], vphi=p[6], chi=chi0, eq=p[8], eb=p[9])
        c0 = chi0 + schi * rng.normal()
    out = []
    for q in (everyone, north, south):
        r = Problem(cut(M, q), fld, chi0=c0, schi=schi).fit(profile=False)
        out += [r["f"], r["beta"], r["sr90"], r["st90"], r["lnl"]]
    return out


def _drop_job(a):
    """Leave-one-out: (table, row) removed; warm start at the full fit."""
    key, i, p, kw = a
    S = {k: (v if k != key else {c: np.delete(x, i, axis=0) for c, x in v.items()}) for k, v in _G["S"].items()}
    v, q = Problem(S, _G["field"], **kw).maximise(p)
    return [q[0], q[1]]


def _boot_job(a):
    """Stars drawn again with replacement, the two tables separately; the prior centre of chi redrawn too."""
    seed, p, kw = a
    rng = np.random.default_rng([777, seed])
    S = {}
    for k, v in _G["S"].items():
        j = rng.integers(0, len(v["ra"]), len(v["ra"]))
        S[k] = {c: x[j] for c, x in v.items()}
    r = Problem(S, _G["field"], **dict(kw, chi0=kw["chi0"] + kw["schi"] * rng.normal())).fit(profile=False)
    return [r["f"], r["beta"], r["sr90"], r["st90"]]


def _chain_job(a):
    foot, p, kw = a
    P = Problem(_G["S"], _G["F"]["B_" + foot], **kw)
    C, acc = sample(P, p, nstep=1600, burn=500)
    return dict(chain_summary(P, C), acceptance=acc)


def look(say, F, D, S, kw, res, bias, chi):
    L = {}
    sfn = {foot: res[foot]["sigma_f"] for foot in FOOT}

    def both(name, S1, own=False, **k2):
        """f on both footings; z with the nominal sigma_f, or with this subset's own error."""
        row = {}
        for foot in FOOT:
            fld = F["B_" + foot]
            P = Problem(S1, fld, **{**kw, **k2})
            r = P.fit(profile=own)
            sf = sfn[foot]
            if own:
                fa = [Problem(S1, fld, alpha=a, **{**kw, **k2}).fit(profile=False)["f"] for a in (3.9, 4.9)]
                sf = math.hypot(r["sig"], 0.5 * abs(fa[1] - fa[0]))
            f = r["f"] / bias
            row[foot] = dict(f=f, sigma_f=sf, z=(f - 1) / sf, word=word((f - 1) / sf, sf), sigma_stat=r.get("sig"), beta=r["beta"], sigma_r_90=r["sr90"], sigma_t_90=r["st90"], chi=float(r["p"][7]))
        row["n"] = P.n
        c, a = row["canonical"], row["alt"]
        say("  %-52s canonical f %.3f z %+.2f %-10s | alt f %.3f z %+.2f %-10s | sr %5.1f st %5.1f beta %+.2f n %s" % (
            name, c["f"], c["z"], c["word"], a["f"], a["z"], a["word"], c["sigma_r_90"], c["sigma_t_90"], c["beta"], P.n))
        return row
    say("\nA CRITICAL LOOK (apart from the word). z uses the nominal sigma_f unless 'own error' is said; the words here are what the same rule would say, not results")
    say(" The Keck RR Lyrae against the PS1 and Gaia DR4 RR Lyrae catalogues (the rules ask this of the PM stars, not of the Keck stars)")
    R = D["RL"]
    K2 = keck_check(R)
    lost = ~K2["ps1"] & ~K2["gaia"]
    n_, a_, b_ = len(lost), int(np.sum(~K2["ps1"])), int(np.sum(~K2["gaia"]))
    say("    whole list without Sagittarius members: %d stars, %d not in PS1, %d not in Gaia, %d in neither; independent misses would give %.1f in neither" % (n_, a_, b_, lost.sum(), a_ * b_ / n_))
    rv, pm = S["rv"], S["pm"]
    rl = np.where(rv["kind"] == "RL")[0]
    un = rl[lost[rv["idx"][rl]]]
    good = K2["gaia"] & (np.nan_to_num(K2["s3ab"]) > 0.9)
    qf = R["qual"][rv["idx"][rl]]
    L["keck"] = dict(whole=n_, not_ps1=a_, not_gaia=b_, neither=int(lost.sum()), expected_neither=a_ * b_ / n_, window=len(rl), window_neither=len(un), spread_neither_whole=simple_dispersion(R["vgsr"][lost], R["e_rv"][lost])[1:],
                     spread_listed_whole=simple_dispersion(R["vgsr"][~lost], R["e_rv"][~lost])[1:], stars=[])
    say("    whole list: spread of the %d in neither %.0f +- %.0f km/s, of the other %d %.0f +- %.0f" % (lost.sum(), *L["keck"]["spread_neither_whole"], np.sum(~lost), *L["keck"]["spread_listed_whole"]))
    for i in un[np.argsort(-np.abs(rv["vg"][un]))]:
        k = rv["idx"][i]
        rank = int(np.sum(np.abs(rv["vg"][rl]) > abs(rv["vg"][i]))) + 1
        L["keck"]["stars"].append(dict(ra=float(rv["ra"][i]), dec=float(rv["dec"][i]), v_gsr=float(rv["vg"][i]), r=float(rv["r"][i]), flag=int(R["qual"][k]), speed_rank=rank))
        say("      in neither, in the window: RA %.3f Dec %+.3f, r %.0f kpc, v %+.0f km/s (rank %d of %d by speed), flag %d; nearest PS1 entry %.0f arcsec, nearest Gaia RRab %.0f arcsec" % (
            rv["ra"][i], rv["dec"][i], rv["r"][i], rv["vg"][i], rank, len(rl), R["qual"][k], K2["near_ps1"][k], K2["near_gaia"][k]))

    def without(idx):
        m = np.ones(len(rv["ra"]), bool)
        m[idx] = False
        return dict(rv={x: v[m] for x, v in rv.items()}, pm=pm)
    clean_S = without(un)
    L["keck_listed"] = both("without the %d Keck stars in neither catalogue" % len(un), clean_S)
    L["keck_listed_own"] = both("the same, own error", clean_S, own=True)
    L["keck_both"] = both("only Keck stars that pass the PM rule (both, S3ab > 0.9)", without(rl[~good[rv["idx"][rl]]]))
    L["keck_flag1"] = both("only Keck stars with quality flag 1", without(rl[qf >= 2]))
    L["keck_listed_north"] = both("without those %d, north, own error" % len(un), cut(clean_S, north), own=True)
    L["keck_listed_south"] = both("without those %d, south, own error" % len(un), cut(clean_S, south), own=True)
    rng = np.random.default_rng(4)
    q = [Problem(without(rng.choice(rl, len(un), False)), F["B_canonical"], **kw).fit(profile=False)["f"] / bias for _ in range(100)]
    L["keck_random"] = dict(mean=float(np.mean(q)), scatter=float(np.std(q)), smallest=float(min(q)))
    say("    dropping %d Keck stars at random instead (100 times, canonical): f %.3f +- %.3f, smallest %.3f" % (len(un), np.mean(q), np.std(q), min(q)))
    say(" Hemisphere (Galactic latitude), each half fitted alone, own error (own statistical part and own alpha part)")
    L["north"] = both("north, own error", cut(S, north), own=True)
    L["south"] = both("south, own error", cut(S, south), own=True)
    say(" The same split in shells, canonical, statistical errors only: is it there where proper-motion errors are small?")
    sh, w, ws = [], 0.0, 0.0
    for lo, hi in ((40, 50), (50, 60), (60, 70), (70, 80), (80, 90), (90, 120)):
        T = build(D, rlo=float(lo), rhi=float(hi))
        q = []
        for h in (north, south):
            P = Problem(cut(T, h), F["B_canonical"], **kw)
            r = P.fit()
            v, y, E = _pm_block(cut(T, h)["pm"])
            q.append((r["f"] / bias, r["sig"], r["sr90"], r["st90"], P.n, float(np.median(np.sqrt(0.5 * (E[:, 0, 0] + E[:, 1, 1]))))))
        d, e = q[1][0] - q[0][0], math.hypot(q[0][1], q[1][1])
        if hi <= 80:
            w, ws = w + 1 / e ** 2, ws + d / e ** 2
        sh.append(dict(shell=[lo, hi], north=q[0], south=q[1], difference=d, err=e))
        say("    %3d to %3d kpc: north f %.3f +- %.3f (sr %.0f st %.0f), south %.3f +- %.3f (sr %.0f st %.0f), south - north %+.3f +- %.3f; median proper-motion error %.0f / %.0f km/s" % (
            lo, hi, q[0][0], q[0][1], q[0][2], q[0][3], q[1][0], q[1][1], q[1][2], q[1][3], d, e, q[0][5], q[1][5]))
    L["shells"] = sh
    L["shells_40_80"] = dict(difference=ws / w, err=1 / math.sqrt(w))
    say("    40 to 80 kpc together (stars outside the graded window): south - north %+.3f +- %.3f" % (ws / w, 1 / math.sqrt(w)))
    # chance of the split
    fld = F["B_canonical"]
    p = res["canonical"]["p"]
    R = np.array(pool_map(_split_job, [(i, p, kw["chi0"], kw["schi"]) for i in range(-1, 200)], dict(S=S, field=fld)))
    d, m = R[0], R[1:]
    gain, dif, dst = m[:, 9] + m[:, 14] - m[:, 4], m[:, 10] - m[:, 5], m[:, 13] - m[:, 8]
    g0, f0, t0 = d[9] + d[14] - d[4], d[10] - d[5], d[13] - d[8]
    L["split_chance"] = dict(n=len(m), lnl_gain=float(g0), mock_gain_mean=float(gain.mean()), mock_gain_max=float(gain.max()), p_gain=float(np.mean(gain >= g0)), df_raw=float(f0), mock_df=[float(dif.mean()), float(dif.std(ddof=1))],
                             p_df=float(np.mean(np.abs(dif) >= f0)), dsigma_t=float(t0), mock_dsigma_t=[float(dst.mean()), float(dst.std(ddof=1))], p_dsigma_t=float(np.mean(np.abs(dst) >= t0)))
    say("  200 mocks of one common halo: gain in ln L from fitting the halves apart %.1f, mocks mean %.1f, largest %.1f, as large in %.3f; sigma_t south - north %.0f km/s, mocks %.0f +- %.0f, as large in %.3f; f south - north %.3f, as large in %.3f" % (
        g0, gain.mean(), gain.max(), np.mean(gain >= g0), t0, dst.mean(), dst.std(ddof=1), np.mean(np.abs(dst) >= t0), f0, np.mean(np.abs(dif) >= f0)))
    L["bias_at_best_fit"] = dict(ratio=float(m[:, 0].mean() / p[0]), err=float(m[:, 0].std(ddof=1) / p[0] / math.sqrt(len(m))), scatter=float(m[:, 0].std(ddof=1)))
    say("  the bias factor measured at the best fit (beta %.2f) instead of the rules' mock (beta 0.3): %.3f +- %.3f; it would make f %.3f" % (p[1], L["bias_at_best_fit"]["ratio"], L["bias_at_best_fit"]["err"], p[0] / L["bias_at_best_fit"]["ratio"]))
    say(" Error scale checked with the parallaxes of the same kind of star (independent of the proper motions)")
    PM = D["PM"]
    r_all = geometry(PM["ra"], PM["dec"], PM["dist"])["r"]
    b_all = lb(PM["ra"], PM["dec"])[1]
    L["parallax_scale"] = {}
    for nm, q in (("sample north", None), ("sample south", None), ("all confirmed RRab 60 to 140 kpc, north", (r_all >= 60) & (r_all < 140) & (b_all > 0)), ("all confirmed RRab 60 to 140 kpc, south", (r_all >= 60) & (r_all < 140) & (b_all < 0))):
        if q is None:
            t = cut(S, north if "north" in nm else south)["pm"]
            v = parallax_scale(t["sid"], t["dist"])
        else:
            v = parallax_scale(PM["sid"][q], PM["dist"][q])
        L["parallax_scale"][nm] = v
        say("    %-42s %.3f +- %.3f (n %d)" % (nm, v["scale"], v["err"], v["n"]))
    say(" Direct spreads, no model of the pull")
    rv = S["rv"]
    L["direct"] = {}
    for nm, q in (("all radial velocities", everyone(rv)), ("BHB", rv["kind"] == "BHB"), ("K giants", rv["kind"] == "KG"), ("RR Lyrae", rv["kind"] == "RL"), ("north", north(rv)), ("south", south(rv))):
        a, b_, c_ = simple_dispersion(rv["vg"][q], rv["e_rv"][q])
        L["direct"]["rv " + nm] = [int(q.sum()), a, b_, c_]
        say("    radial %-24s n %3d mean %+6.1f spread %5.1f +- %.1f" % (nm, q.sum(), a, b_, c_))
    pm = S["pm"]
    for nm, q in (("all", everyone(pm)), ("north", north(pm)), ("south", south(pm)), ("PS1", pm["src"] == "PS1"), ("DES", pm["src"] == "DES")):
        v = sideways_spread(pm, q, chi["chi"])
        L["direct"]["pm " + nm] = v
        say("    sideways %-22s n %3d spread %5.1f (%.0f to %.0f), median error %.0f" % (nm, v["n"], v["sigma_t"], v["lo"], v["hi"], v["median_error"]))
    a, b_ = L["direct"]["rv all radial velocities"][2], L["direct"]["pm all"]["sigma_t"]
    L["direct"]["f_by_hand"] = {foot: math.sqrt(2.4 * a * a + 2 * b_ * b_) / float(F["B_" + foot].vc(90.0)) for foot in FOOT}
    say("    by hand, sqrt(2.4 sr^2 + 2 st^2) / V_c: canonical %.3f, alt %.3f" % (L["direct"]["f_by_hand"]["canonical"], L["direct"]["f_by_hand"]["alt"]))
    say(" Known structures taken out")
    L["pisces"] = both("without the Pisces Overdensity box", cut(S, lambda t: ~pisces_box(t)))
    say("      in the box: %d radial velocities, %d proper-motion stars" % (pisces_box(rv).sum(), pisces_box(pm).sum()))
    L["small"] = both("without members of small satellites not in the rules", cut(S, lambda t: ~in_small(t)))
    say("      they are: " + "; ".join("%s (%.2f deg, %.0f kpc)" % (nm, sep_deg(pm["ra"], pm["dec"], a, d)[i], pm["dist"][i]) for nm, a, d in SMALL for i in np.where(sep_deg(pm["ra"], pm["dec"], a, d) < 0.5)[0]))
    for w_ in (10, 15, 20):
        L["stream_%d" % w_] = both("without the Magellanic Stream strip, %d deg" % w_, cut(S, lambda t: ~in_strip(t, w_)))
    q = in_strip(pm, 15)
    v = strip_motion(pm, q, chi["chi"])
    L["stream_motion"] = dict(n=int(q.sum()), mean=v[0], err=v[1], spread=v[2])
    say("      %d proper-motion stars in the 15 deg strip move along the Stream at %+.0f +- %.0f km/s (the LMC itself: about +316)" % (q.sum(), v[0], v[1]))
    rng = np.random.default_rng(3)
    i1, i2 = np.where(south(rv))[0], np.where(south(pm))[0]
    k1, k2 = int(in_strip(rv, 20).sum()), int(in_strip(pm, 20).sum())
    q = []
    for _ in range(40):
        a, b_ = rng.choice(i1, k1, False), rng.choice(i2, k2, False)
        q.append(Problem(dict(rv={x: np.delete(v, a, axis=0) for x, v in rv.items()}, pm={x: np.delete(v, b_, axis=0) for x, v in pm.items()}), F["B_canonical"], **kw).fit(profile=False)["f"] / bias)
    L["strip_random"] = dict(rv=[k1, len(i1)], pm=[k2, len(i2)], mean=float(np.mean(q)), scatter=float(np.std(q)))
    say("      the 20 deg strip holds %d of %d southern radial and %d of %d southern PM stars; dropping as many southern stars at random gives f %.3f +- %.3f" % (k1, len(i1), k2, len(i2), np.mean(q), np.std(q)))
    L["clouds"] = both("LMC circle 30 deg, SMC circle 20 deg", cut(S, lambda t: (sep_deg(t["ra"], t["dec"], 80.89, -69.76) > 30) & (sep_deg(t["ra"], t["dec"], 13.19, -72.83) > 20)))
    for b in (12, 18, 25, 30):
        L["band_%d" % b] = both("Sagittarius band %d deg" % b, build(D, band=float(b)))
    say(" Single stars")
    kw0 = dict(kw)
    jobs = [("rv", i, p, kw0) for i in range(len(rv["ra"]))] + [("pm", i, p, kw0) for i in range(len(pm["ra"]))]
    J = np.array(pool_map(_drop_job, jobs, dict(S=S, field=fld), chunk=20))
    df = (J[:, 0] - p[0]) / bias
    N = len(df)
    top = []
    for k in np.argsort(-np.abs(df))[:6]:
        key, i = jobs[k][:2]
        t = S[key]
        top.append(dict(kind=str(t["kind"][i]), ra=float(t["ra"][i]), dec=float(t["dec"][i]), r=float(t["r"][i]), v_gsr=(float(t["vg"][i]) if key == "rv" else None), df=float(df[k])))
        say("    without %s at RA %.2f Dec %+.2f, r %.0f kpc%s: f %+.3f" % (top[-1]["kind"], top[-1]["ra"], top[-1]["dec"], top[-1]["r"], ", v %+.0f km/s" % top[-1]["v_gsr"] if key == "rv" else "", df[k]))
    L["jackknife"] = dict(largest=top, error=float(math.sqrt((N - 1) / N * np.sum((df - df.mean()) ** 2))))
    o = np.argsort(-np.abs(rv["vg"]))
    for k in (1, 3):
        L["fastest_%d" % k] = both("without the %d fastest radial speeds (one-sided cut)" % k, dict(rv={x: np.delete(v, o[:k], axis=0) for x, v in rv.items()}, pm=pm))
    Bt = np.array(pool_map(_boot_job, [(i, p, kw0) for i in range(200)], dict(S=S, field=fld)))
    L["bootstrap"] = dict(n=200, mean=float(Bt[:, 0].mean() / bias), scatter=float(Bt[:, 0].std(ddof=1)), sr90=[float(Bt[:, 2].mean()), float(Bt[:, 2].std(ddof=1))], st90=[float(Bt[:, 3].mean()), float(Bt[:, 3].std(ddof=1))])
    say("    errors of f: jackknife %.3f, bootstrap %.3f (profile likelihood %.3f)" % (L["jackknife"]["error"], L["bootstrap"]["scatter"], res["canonical"]["sigma_profile"]))
    say(" Other subsets")
    none = {k: v[:0] for k, v in pm.items()}
    L["no_pm"] = both("without the PM sample (own error)", dict(rv=rv, pm=none), own=True)
    for lo, hi in ((80, 87), (87, 95), (95, 120)):
        L["r_%d_%d" % (lo, hi)] = both("r %d to %d kpc, own error" % (lo, hi), cut(S, lambda t: (t["r"] >= lo) & (t["r"] < hi)), own=True)
    L["bridge_60_80"] = both("60 to 80 kpc (section 8), own error", build(D, rlo=60.0, rhi=80.0), own=True)
    L["all_far"] = both("all distances x 1.05 (every list)", build(D, rv_dscale=1.05, pm_dscale=1.05))
    L["all_near"] = both("all distances x 0.95 (every list)", build(D, rv_dscale=0.95, pm_dscale=0.95))
    say(" Other readings of the rules")
    L["read_no_circles"] = both("satellite circles not applied to the RV lists", build(D, rv_circles=False))
    D2 = dict(D)
    D2["BHB"] = load_bhb(need_ref=True)
    L["read_refid"] = both("BHB motions only where REF_ID equals SOURCE_ID", build(D2))
    L["read_chi_ml"] = both("chi prior centred on plain maximum likelihood", S, chi0=chi["chi_ml"])
    L["read_fd_diag"] = both("5 per cent distance error on each component alone", S, fd_diag=True)
    P = Problem(S, fld, **kw)
    base = P.maximise(np.array(p))[0]
    L["contaminants"] = {}
    for k, nm in ((8, "quasars"), (9, "400 km/s part")):
        def drop(e):
            P.LO, P.HI = Problem.LO.copy(), Problem.HI.copy()
            P.LO[k] = P.HI[k] = e
            q_ = np.array(p)
            q_[k] = e
            return base - P.maximise(q_)[0]
        L["contaminants"][nm] = float(brentq(lambda e: drop(e) - 2.0, 1e-4, 0.149, xtol=1e-4))
    say("  best-fitting contamination is zero; ln L falls by 2 at a quasar fraction of %.3f and a 400 km/s fraction of %.3f" % (L["contaminants"]["quasars"], L["contaminants"]["400 km/s part"]))
    return L


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode not in ("known", "all"):
        sys.exit("usage: fhs1_blind.py [known|all]")
    say = Log(os.path.join(HERE, "fhs1_blind.out")) if mode == "all" else print
    say("FHS1 BLIND REPEAT (own code from FROZEN_CRITERIA.md). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
    F, D = load_fields(), load_all()
    if not known(say, D, F):
        say("A KNOWN ANSWER FAILED: NO VERDICT")
        sys.exit(2)
    S = build(D)
    n = counts(say, D, S)
    A = build(D, circles=False, rhi=140.0)["rv"]["kind"]
    n["without_circles_80_140"] = {k: int(np.sum(A == k)) for k in ("BHB", "KG", "RL")}
    say(f"  without the satellite circles, 80 to 140 kpc: {n['without_circles_80_140']} (the rules' section 2 counts are 28, 10, 39)")
    chi = measure_chi(D["PM"])
    chi.pop("used")
    kw = dict(chi0=chi["chi"], schi=math.hypot(chi["err"], 0.03))
    say("ERROR SCALE chi from %d RR Lyrae in five satellites: %.3f +- %.3f (plain maximum likelihood %.3f); clipped %d; prior width %.3f; allowed range 0.9 to 1.3: %s" % (
        chi["n"], chi["chi"], chi["err"], chi["chi_ml"], chi["clipped"], kw["schi"], "inside" if 0.9 <= chi["chi"] <= 1.3 else "OUTSIDE, NO VERDICT"))
    for g in chi["systems"]:
        say("    %-11s n %3d  chi %.3f +- %.3f  median G %.2f  distance %.1f kpc" % (g["name"], g["n"], g["chi"], g["err"], g["gmed"], g["D"]))
    if mode == "known":
        return
    jobs = [(i, 1.0, kw["schi"]) for i in range(200)] + [(i, f, kw["schi"]) for f in (0.75, 0.85, 1.15, 1.25) for i in range(100)]
    M = np.array(pool_map(_mock_job, jobs, dict(S=S, field=F["B_canonical"])))
    ms = mock_summary(M)
    bias, scatter = ms["mean"], ms["scatter"]
    say("MOCKS (200, f = 1): mean f %.3f +- %.3f (the bias factor), scatter %.3f, mean half width %.3f, 68 per cent interval holds the truth in %.1f per cent; three starting points agree to %.0e in ln L" % (
        bias, ms["err_of_mean"], scatter, ms["mean_halfwidth"], 100 * ms["coverage68"], ms["worst_start_spread"]))
    good = abs(bias - 1) <= 0.05 and 0.55 <= ms["coverage68"] <= 0.80
    say("  [%s] K4" % ("PASS" if good else "FAIL"))
    res = {foot: graded(foot, kw, F, D, S, bias, scatter) for foot in FOOT}
    sf = res["canonical"]["sigma_f"]
    power = {str(f): float(np.mean(np.abs(M[M[:, 1] == f][:, 2] / bias - 1) > 2 * sf)) for f in (0.75, 0.85, 1.15, 1.25)}
    say("  power: the word leaves PASSES in " + ", ".join("%.0f per cent of mocks at f = %s" % (100 * v, k) for k, v in power.items()))
    ch = dict(zip(FOOT, pool_map(_chain_job, [(foot, res[foot]["p"], kw) for foot in FOOT], dict(S=S, F=F), workers=2, chunk=1)))
    say("\nRESULT BY THE RULES")
    for foot in FOOT:
        q = res[foot]
        q["sampler"] = ch[foot]
        c = ch[foot]
        say(" %s: %s" % (foot.upper(), q["full_word"]))
        say("    stars: %d radial only + %d BHB with all three + %d PM" % (q["n_rv_only"], q["n_bhb_3d"], q["n_pm"]))
        say("    f = %.3f (raw %.3f), sigma_stat %.3f, sigma_alpha %.3f, sigma_f %.3f, z = %+.2f; circular speed at 90 kpc %.0f +- %.0f against the model's %.1f km/s" % (
            q["f"], q["f_raw"], q["sigma_stat"], q["sigma_alpha"], q["sigma_f"], q["z"], q["vc90_measured"], q["sigma_f"] * q["vc90_model"], q["vc90_model"]))
        say("    best fit: beta %.2f, sigma_r %.1f, sigma_t %.1f at 90 kpc, chi %.3f, U (%.0f, %.0f, %.0f), v_r0 %.0f, v_phi %.0f, eps_q %.3f, eps_b %.3f" % (
            q["beta"], q["sigma_r_90"], q["sigma_t_90"], q["chi"], *q["U"], q["v_r0"], q["v_phi"], q["eps_q"], q["eps_b"]))
        say("    sampler (median, half of the 68 per cent interval): f raw %.3f +- %.3f, beta %.2f +- %.2f, sigma_r %.1f +- %.1f, sigma_t %.1f +- %.1f, chi %.3f +- %.3f" % (
            *c["f"][:2], *c["beta"][:2], *c["sr90"][:2], *c["st90"][:2], *c["chi"][:2]))
        for k, v in list(q["variants"].items()) + [("replaced by " + a, b) for a, b in q["contested_fits"].items()]:
            say("    %-50s f %.3f z %+.2f %-10s beta %+.2f sr %5.1f st %4.1f n %s %s" % (k, v["f"], v["z"], v["word"], v["beta"], v["sigma_r_90"], v["sigma_t_90"], v["n"], v.get("note", "")))
    cmp_ = {nm: comparator(nm, kw, F, S, bias, scatter) for nm in ("H", "N")}
    for nm, v in cmp_.items():
        say(" comparator %s (not graded): f %.3f, sigma_f %.3f, z %+.2f" % (nm, v["f"], v["sigma_f"], v["z"]))
    load_plx()
    lk = look(say, F, D, S, kw, res, bias, chi)
    say("\nseconds %.0f" % (time.time() - t0))
    out = dict(lane="FHS1", part="blind repeat", rules="FROZEN_CRITERIA.md", status="information only; adopts nothing; footings never pooled", counts=n, chi=chi, chi_prior_width=kw["schi"], mocks=ms, power=power,
               mock_f_at_1=[round(float(x), 5) for x in M[M[:, 1] == 1.0][:, 2]], result=res, comparators=cmp_, look=lk)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        if isinstance(o, (np.floating, float)):
            return float(o) if np.isfinite(o) else None
        if isinstance(o, np.integer):
            return int(o)
        return o
    with open(os.path.join(HERE, "fhs1_blind.json"), "w") as fh:
        json.dump(clean(out), fh, indent=1)


if __name__ == "__main__":
    main()
