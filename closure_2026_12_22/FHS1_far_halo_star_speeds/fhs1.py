#!/usr/bin/env python3
"""FHS1: do the halo stars beyond 80 kpc move as fast as form B says? Rules: FROZEN_CRITERIA.md (committed alone first).
  python3 -I -B fhs1.py known                 K1 to K3 and the error scale from satellites -> fhs1_known.json / .out
  python3 -I -B fhs1.py mocks F N SEED        mock catalogues with true ratio F -> runs/mocks_F_SEED.json
  python3 -I -B fhs1.py grade MODEL           the fits for one model (B_canonical, B_alt, H, N) -> runs/stars_MODEL.json
  python3 -I -B fhs1.py stars                 collects them, adds the words -> fhs1_stars.json / .out
  python3 -I -B fhs1.py mutate                M1 to M3 -> fhs1_MUTATE.json / .out
Velocity frame: v_galactic = v_heliocentric + v_sun. U is the mean velocity of the stars, so the Milky Way travels with -U.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import sys, json, math, csv, time
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
import astropy.units as u
from astropy.io import fits
from astropy.coordinates import SkyCoord, Galactocentric, CartesianRepresentation, CartesianDifferential
from astropy.coordinates.matrix_utilities import rotation_matrix
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data")
F_BHB = os.path.join(EXT, "desi_dr1_mws_bhb_v1.0", "MWS_BHB.fits"); F_PS1 = os.path.join(EXT, "ps1_rrlyrae_sesar2017_J_AJ_153_204", "table5_subset.tsv")
F_DES = os.path.join(EXT, "des_y6_rrlyrae_stringer2021_J_ApJ_911_109", "table1.tsv"); DR4 = os.path.join(os.path.dirname(REPO), "ocr1_data_2026_12_02")
F_XM = os.path.join(DR4, "ocr1_xm.csv"); F_RRL = os.path.join(DR4, "ocr1_rrl_dr4.csv")
F_KG = os.path.join(HERE, "data", "kg_xue14_rgc40.tsv"); F_RL = os.path.join(HERE, "data", "rl_cohen17.tsv")
K474, KPC, G_AST = 4.74047, 3.0857e19, 4.30091e-6
R0, ZSUN, VSUN = 8.122, 20.8, np.array([12.9, 245.6, 7.78])
SATS = dict(LMC=(80.89, -69.76, 15), SMC=(13.19, -72.83, 8), Fornax=(40.00, -34.45, 3), Sculptor=(15.04, -33.71, 3), Draco=(260.06, 57.92, 3), UMi=(227.29, 67.22, 3),
            Sextans=(153.26, -1.61, 3), Carina=(100.40, -50.97, 3), LeoI=(152.12, 12.31, 3), LeoII=(168.37, 22.15, 3), BooI=(210.03, 14.50, 3), CraterII=(177.31, -18.41, 3),
            NGC2419=(114.54, 38.88, 1), UMaI=(158.72, 51.92, 2), Pal3=(151.38, 0.07, 1), Pal4=(172.32, 28.97, 1), Pal14=(242.75, 14.96, 1), Eridanus=(66.19, -21.19, 1),
            Hercules=(247.76, 12.79, 1), AM1=(58.76, -49.62, 1))
CAL = dict(Draco=0.75, Sculptor=0.75, UMi=0.75, Sextans=0.75, NGC2419=0.1)
ALPHA, DALPHA, WIN, DFRAC = 4.4, 0.5, (80.0, 120.0), 0.05
FOOT = ("canonical", "alt")

# ---------------------------------------------------------------- geometry
def _frame():
    gc = Galactocentric(galcen_distance=R0 * u.kpc, z_sun=ZSUN * u.pc, galcen_v_sun=CartesianDifferential([0, 0, 0] * u.km / u.s))
    def tr(xyz):
        c = SkyCoord(CartesianRepresentation(np.asarray(xyz, float).T * u.kpc), frame="icrs").transform_to(gc); return np.vstack([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)]).T
    p0 = tr(np.zeros((1, 3)))[0]; return p0, (tr(np.eye(3)) - p0).T
P0, RM = _frame()
_SGR = np.diag([1., 1., -1.]) @ rotation_matrix((180 + 14.111534) * u.deg, "z") @ rotation_matrix((90 - 13.46) * u.deg, "x") @ rotation_matrix((180 + 3.75) * u.deg, "z")
_ICRS2GAL = np.array(SkyCoord(CartesianRepresentation(np.eye(3)), frame="icrs").galactic.cartesian.xyz)
rot = lambda M, v: np.einsum("ij,nj->ni", M, v)
def icrs_basis(ra, dec):
    a, d = np.radians(ra), np.radians(dec); z = np.zeros_like(a)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], np.c_[-np.sin(a), np.cos(a), z], np.c_[-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]
def geometry(ra, dec, d):
    ni, ei, no = icrs_basis(np.asarray(ra, float), np.asarray(dec, float)); gal = rot(_ICRS2GAL, ni); sg = rot(_SGR, gal)
    n, e, m = rot(RM, ni), rot(RM, ei), rot(RM, no); pos = P0 + np.asarray(d, float)[:, None] * n; r = np.sqrt((pos ** 2).sum(1))
    return dict(ni=ni, n=n, e=e, m=m, r=r, rh=pos / r[:, None], b=np.degrees(np.arcsin(np.clip(gal[:, 2], -1, 1))), bsgr=np.degrees(np.arcsin(np.clip(sg[:, 2], -1, 1))))
def sep_deg(ni, ra, dec): return np.degrees(np.arccos(np.clip(np.einsum("ij,j->i", ni, icrs_basis(np.array([ra]), np.array([dec]))[0][0]), -1, 1)))
def near_sats(ni):
    k = np.zeros(len(ni), bool)
    for a, d, rad in SATS.values(): k |= sep_deg(ni, a, d) < rad
    return k

# ---------------------------------------------------------------- readers
def read_tsv(f, cols):
    L = (l.rstrip("\n").split("\t") for l in open(f) if l.strip() and not l.startswith("#")); h = next(L); next(L); next(L); ix = [h.index(c) for c in cols]
    out = [[x[i].strip() for i in ix] for x in L if len(x) >= len(h)]; return {c: np.array([row[k] for row in out]) for k, c in enumerate(cols)}
fl = lambda a: np.array([float(x) if x else np.nan for x in a])
def load_bhb():
    h = fits.open(F_BHB, memmap=False); rv, fm, ga = h["RVTAB"].data, h["FIBERMAP"].data, h["GAIA"].data
    assert np.array_equal(np.asarray(rv["TARGETID"]), np.asarray(fm["TARGETID"]))
    v, ev, d = np.asarray(rv["VRAD"], float), np.asarray(rv["VRAD_ERR"], float), np.asarray(fm["DIST"], float)
    ok = np.asarray(rv["PRIMARY"]).astype(bool) & np.isfinite(v) & (ev > 0) & (d > 0) & np.isfinite(np.asarray(fm["MAG_DERED_G"], float)) & np.isfinite(np.asarray(fm["ABS_MAG_G"], float))
    sid = np.asarray(ga["SOURCE_ID"]).astype(np.int64); X = {}
    for x in csv.DictReader(open(F_XM)):
        if x["probable_match"].strip().lower() == "true": X.setdefault(int(x["dr3_source_id"]), []).append(x)
    n = len(v); pm = np.full((n, 5), np.nan)
    for i in np.where(ok & (sid > 0))[0]:   # run 1 also asked REF_ID == SOURCE_ID, which is 0 for faint stars and lost 21 of 24 matches (DEPARTURES 1)
        q = X.get(int(sid[i]), [])
        if len(q) == 1:
            t = [float(q[0][k]) if q[0][k] else np.nan for k in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe")]
            if np.all(np.isfinite(t)) and t[5] < 1.4: pm[i] = t[:5]
    k = np.where(ok)[0]; return dict(ra=np.asarray(rv["TARGET_RA"], float)[k], dec=np.asarray(rv["TARGET_DEC"], float)[k], d=d[k], v=v[k], ev=ev[k], pm=pm[k], helio=True)
def load_kg():
    t = read_tsv(F_KG, ["RAJ2000", "DEJ2000", "HRV", "e_HRV", "Dist"]); a = {k: fl(v) for k, v in t.items()}; ok = np.isfinite(a["HRV"]) & (a["e_HRV"] > 0) & (a["Dist"] > 0)
    return dict(ra=a["RAJ2000"][ok], dec=a["DEJ2000"][ok], d=a["Dist"][ok], v=a["HRV"][ok], ev=a["e_HRV"][ok], pm=np.full((ok.sum(), 5), np.nan), helio=True)
def load_rl():
    t = read_tsv(F_RL, ["RAJ2000", "DEJ2000", "RV-GSR", "e_RV-GSR", "Dist", "Sgr"]); a = {k: fl(t[k]) for k in ("RAJ2000", "DEJ2000", "RV-GSR", "e_RV-GSR", "Dist")}
    ok = np.isfinite(a["RV-GSR"]) & (a["e_RV-GSR"] > 0) & (a["Dist"] > 0) & (t["Sgr"] != "a")
    return dict(ra=a["RAJ2000"][ok], dec=a["DEJ2000"][ok], d=a["Dist"][ok], v=a["RV-GSR"][ok], ev=a["e_RV-GSR"][ok], pm=np.full((ok.sum(), 5), np.nan), helio=False)
def load_rrl():
    """DR4 RRab with a confirmed match (PS1 S3ab > 0.9 first, else DES RF3 > 0.9) and that catalogue's distance."""
    L = []
    for x in csv.DictReader(open(F_RRL)):
        if x["cls"].strip().lower() != "rrab": continue
        try: L.append([float(x[k]) for k in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe", "g")])
        except ValueError: continue
    A = np.array(L); A = A[np.all(np.isfinite(A), 1) & (A[:, 7] < 1.4)]; T = cKDTree(icrs_basis(A[:, 0], A[:, 1])[0]); lim = 2 * math.sin(math.radians(1 / 3600) / 2)
    dm = np.full(len(A), np.nan); src = np.zeros(len(A), int)
    for k, (f, s, m) in enumerate(((F_PS1, "S3ab", "DM"), (F_DES, "RF3", "mu")), 1):
        t = read_tsv(f, ["RAJ2000", "DEJ2000", s, m]); q = {c: fl(v) for c, v in t.items()}; g = (q[s] > 0.9) & np.isfinite(q[m])
        dd, ii = T.query(icrs_basis(q["RAJ2000"][g], q["DEJ2000"][g])[0], distance_upper_bound=lim); ok = np.isfinite(dd); new = np.isnan(dm[ii[ok]]); dm[ii[ok][new]] = q[m][g][ok][new]; src[ii[ok][new]] = k
    k = np.isfinite(dm); A, dm, src = A[k], dm[k], src[k]
    return dict(ra=A[:, 0], dec=A[:, 1], pm=A[:, 2:7], ruwe=A[:, 7], g=A[:, 8], dm=dm, d=10 ** ((dm + 5) / 5) / 1000, src=src)

# ---------------------------------------------------------------- samples
def cpm(pm):
    C = np.zeros((len(pm), 2, 2)); C[:, 0, 0] = pm[:, 2] ** 2; C[:, 1, 1] = pm[:, 3] ** 2; C[:, 0, 1] = C[:, 1, 0] = pm[:, 4] * pm[:, 2] * pm[:, 3]; return C
def derive(S, flip=1.0):
    """tangential velocities (Galactic rest) and their error pieces from the proper motions in S['pm']"""
    d = S["d"][:, None]; vh = K474 * d * S["pm"][:, :2]; S["vsunt"] = np.c_[np.einsum("ij,j->i", S["e"], VSUN), np.einsum("ij,j->i", S["m"], VSUN)]
    S["vt"] = vh + flip * S["vsunt"]; S["Cv"] = cpm(S["pm"]) * (K474 * S["d"][:, None, None]) ** 2; S["Dd"] = DFRAC ** 2 * np.einsum("ni,nj->nij", vh, vh); return S
def pack(L, k, g, dscale=1.0):
    S = {q: g[q][k] for q in ("n", "e", "m", "rh", "r", "ni")}; S.update(ra=L["ra"][k], dec=L["dec"][k], d=L["d"][k] * dscale, pm=L["pm"][k])
    ph = np.c_[-S["rh"][:, 1], S["rh"][:, 0], np.zeros(k.sum())]; S["ph"] = ph / np.maximum(np.sqrt((ph ** 2).sum(1)), 1e-9)[:, None]
    S["phs"] = ph   # rotation speed falls to zero on the axis: v_phi x sin(theta)
    return S
def rv_sample(RAW, win=WIN, sgr=15.0, sats=True, clip=400.0, lists=("BHB", "KG", "RL"), rl_shift=0.0):
    out = []
    for name in lists:
        L = RAW[name]; g = geometry(L["ra"], L["dec"], L["d"]); vg = L["v"] + (np.einsum("ij,j->i", g["n"], VSUN) if L["helio"] else rl_shift * g["n"][:, 1])
        k = (g["r"] >= win[0]) & (g["r"] < win[1]) & (np.abs(g["bsgr"]) >= sgr) & (np.abs(vg) <= clip)
        if sats: k &= ~near_sats(g["ni"])
        S = pack(L, k, g); S.update(v=vg[k], ev=L["ev"][k], name=np.array([name] * int(k.sum()))); out.append(S)
    S = {q: np.concatenate([o[q] for o in out]) for q in out[0]}; T = cKDTree(S["ni"]); drop = set()   # one entry per star, first list wins
    for i, j in T.query_pairs(2 * math.sin(math.radians(2 / 3600) / 2)): drop.add(max(i, j))
    keep = np.array([i not in drop for i in range(len(S["v"]))]); S = {q: a[keep] for q, a in S.items()}; S["ndup"] = len(drop); return derive(S)
def pm_sample(RAW, win=WIN, sgr=15.0, ps1only=False, dscale=1.0):
    L = RAW["PM"]; g = geometry(L["ra"], L["dec"], L["d"] * dscale); k = (g["r"] >= win[0]) & (g["r"] < win[1]) & (np.abs(g["bsgr"]) >= sgr) & (np.abs(g["b"]) > 20) & ~near_sats(g["ni"])
    if ps1only: k &= L["src"] == 1
    S = pack(L, k, g, dscale); S.update(gmag=L["g"][k], src=L["src"][k]); return derive(S)
def load_all(which=("BHB", "KG", "RL", "PM")): return {k: dict(BHB=load_bhb, KG=load_kg, RL=load_rl, PM=load_rrl)[k]() for k in which}

# ---------------------------------------------------------------- the balance equation
FIELD = None
def field():
    global FIELD
    if FIELD is None: FIELD = json.load(open(os.path.join(HERE, "fhs1_field.json")))
    return FIELD
SG = np.logspace(math.log10(40.0), 4.0, 3600); LSG = np.log(SG); BG = np.concatenate([np.linspace(-4.0, -1.0, 31), np.linspace(-0.975, 0.95, 78), [1.0]]); _TAB = {}
def ln_g(model):
    F = field(); return np.interp(LSG, np.log(F["r_kpc"]), np.log(F["g"][model]))
def sr2_table(lng, alpha, brk=None):
    """ln sigma_r^2 [(km/s)^2] on (BG, SG) for star counts r^-alpha (steepening to brk[1] beyond brk[0] kpc)"""
    lnn = -alpha * LSG if brk is None else np.where(SG < brk[0], -alpha * LSG, -alpha * math.log(brk[0]) - brk[1] * (LSG - math.log(brk[0]))); T = np.empty((len(BG), len(SG)))
    for i, b in enumerate(BG):
        lw = lnn + 2 * b * LSG + lng + LSG; w = np.exp(lw - lw[0]); seg = 0.5 * (w[1:] + w[:-1]) * np.diff(LSG); cum = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
        T[i] = np.log(np.maximum(cum, 1e-300)) + lw[0] - lnn - 2 * b * LSG + math.log(KPC / 1e6)
    return T
def table(model, alpha=ALPHA, brk=None):
    k = (model, alpha, brk)
    if k not in _TAB: _TAB[k] = sr2_table(ln_g(model), alpha, brk)
    return _TAB[k]
def sr2(T, beta, lnr):
    i = int(np.clip(np.searchsorted(BG, beta) - 1, 0, len(BG) - 2)); t = (beta - BG[i]) / (BG[i + 1] - BG[i]); return np.exp(np.interp(lnr, LSG, (1 - t) * T[i] + t * T[i + 1]))
def vc(model, r):
    F = field(); return math.sqrt(math.exp(np.interp(math.log(r), np.log(F["r_kpc"]), np.log(F["g"][model]))) * r * KPC) / 1e3

# ---------------------------------------------------------------- likelihood
L2P = math.log(2 * math.pi)
def ln2(y, C):
    det = C[:, 0, 0] * C[:, 1, 1] - C[:, 0, 1] ** 2; q = (C[:, 1, 1] * y[:, 0] ** 2 - 2 * C[:, 0, 1] * y[:, 0] * y[:, 1] + C[:, 0, 0] * y[:, 1] ** 2) / det; return -0.5 * (q + np.log(det)) - L2P
class Fit:
    """RV: stars with a radial velocity (some also with proper motions), PM: proper-motion stars. con = (s, e, r): a published sigma_r instead of RV speeds."""
    NAMES = ("f", "beta", "Ux", "Uy", "Uz", "vr0", "vphi", "chi", "eq", "eb")
    LO = np.array([0.15, -4.0, -3.0, -3.0, -3.0, -2.0, -2.0, 0.5, 0.0, 0.0]); HI = np.array([3.5, 0.95, 3.0, 3.0, 3.0, 2.0, 2.0, 2.0, 0.15, 0.15])
    SC = np.array([1, 1, 50.0, 50.0, 50.0, 50.0, 50.0, 1, 1, 1])
    def __init__(s, RV, PM, T, chi0, schi, con=None, fix=None):
        s.T, s.chi0, s.schi, s.con, s.fix = T, chi0, schi, con, dict(fix or {}); s.A = s.B3 = s.Q = None; I = np.eye(2)
        if RV is not None and con is None:
            h = np.all(np.isfinite(RV["pm"]), 1); a = ~h
            if a.any(): s.A = dict(v=RV["v"][a], e2=RV["ev"][a] ** 2, n=RV["n"][a], cr=np.einsum("ni,ni->n", RV["n"][a], RV["rh"][a]), cp=np.einsum("ni,ni->n", RV["n"][a], RV["phs"][a]), lr=np.log(RV["r"][a]))
            if h.any():
                E = np.stack([RV["n"][h], RV["e"][h], RV["m"][h]], 1); s.B3 = dict(y=np.c_[RV["v"][h], RV["vt"][h]], E=E, a=np.einsum("nki,ni->nk", E, RV["rh"][h]), p=np.einsum("nki,ni->nk", E, RV["phs"][h]), lr=np.log(RV["r"][h]), e2=RV["ev"][h] ** 2, Cv=RV["Cv"][h], Dd=RV["Dd"][h])
        P = [PM] if PM is not None else []
        if RV is not None and con is not None:
            h = np.all(np.isfinite(RV["pm"]), 1)
            if h.any(): P.append({q: RV[q][h] for q in ("e", "m", "rh", "phs", "r", "vt", "Cv", "Dd", "vsunt")})
        if P:
            J = {q: np.concatenate([p[q] for p in P]) for q in ("e", "m", "rh", "phs", "r", "vt", "Cv", "Dd", "vsunt")}; E = np.stack([J["e"], J["m"]], 1); a = np.einsum("nki,ni->nk", E, J["rh"])
            s.Q = dict(y=J["vt"], E=E, a=a, aa=np.einsum("ni,nj->nij", a, a), p=np.einsum("nki,ni->nk", E, J["phs"]), lr=np.log(J["r"]), Cv=J["Cv"], Dd=J["Dd"], vs=J["vsunt"], I=I)
        s.free = [i for i, q in enumerate(s.NAMES) if q not in s.fix]
    def full(s, x):
        p = np.empty(10)
        for q, v in s.fix.items(): p[s.NAMES.index(q)] = v
        p[s.free] = x; return p
    def nll(s, x):
        p = s.full(x); f, be = p[0], p[1]; U = p[2:5] * 50.0; vr, vp, chi, eq, eb = p[5] * 50, p[6] * 50, p[7], p[8], p[9]; L = -0.5 * ((chi - s.chi0) / s.schi) ** 2
        if s.A:
            A = s.A; var = f * f * sr2(s.T, be, A["lr"]) * ((1 - be) + be * A["cr"] ** 2) + A["e2"]; y = A["v"] - np.einsum("ni,i->n", A["n"], U) - vr * A["cr"] - vp * A["cp"]; L += np.sum(-0.5 * (y * y / var + np.log(var)) - 0.5 * L2P)
        if s.B3:
            B = s.B3; S2 = f * f * sr2(s.T, be, B["lr"]); C = S2[:, None, None] * ((1 - be) * np.eye(3) + be * np.einsum("ni,nj->nij", B["a"], B["a"])); C[:, 0, 0] += B["e2"]; C[:, 1:, 1:] += chi * chi * B["Cv"] + B["Dd"]
            y = B["y"] - np.einsum("nki,i->nk", B["E"], U) - vr * B["a"] - vp * B["p"]; sg, ld = np.linalg.slogdet(C); L += np.sum(-0.5 * (np.einsum("ni,ni->n", y, np.linalg.solve(C, y[:, :, None])[:, :, 0]) + ld) - 1.5 * L2P)
        if s.Q:
            Q = s.Q; Ce = chi * chi * Q["Cv"]; Cd = Ce + Q["Dd"]; S2 = f * f * sr2(s.T, be, Q["lr"]); y = Q["y"] - np.einsum("nki,i->nk", Q["E"], U) - vr * Q["a"] - vp * Q["p"]
            h = ln2(y, S2[:, None, None] * ((1 - be) * Q["I"] + be * Q["aa"]) + Cd)
            if eq > 0 or eb > 0:
                t = [np.log(1 - eq - eb) + h]
                if eq > 0: t.append(math.log(eq) + ln2(Q["y"] - Q["vs"], Ce))
                if eb > 0: t.append(math.log(eb) + ln2(Q["y"], 160000.0 * Q["I"] + Cd))
                h = np.logaddexp.reduce(t, axis=0)
            L += np.sum(h)
        if s.con: L += -0.5 * ((f * math.sqrt(float(sr2(s.T, be, math.log(s.con[2])))) - s.con[0]) / s.con[1]) ** 2
        return -L if np.isfinite(L) else 1e10
    def opt(s, x0):
        lo, hi = s.LO[s.free], s.HI[s.free]; r = minimize(s.nll, np.clip(x0, lo + 1e-6, hi - 1e-6), method="L-BFGS-B", bounds=list(zip(lo, hi)), options=dict(maxiter=400, ftol=1e-10, gtol=1e-5, eps=1e-5)); return r.x, r.fun
    def best(s, starts=((1.0, 0.3), (0.85, -0.5), (1.1, 0.6), (0.7, 0.0))):
        b = None
        for f, be in starts:
            p = np.array([f, be, 0, 0, 0, 0, 0, s.chi0, 0.01, 0.01], float); x, v = s.opt(p[s.free])
            if b is None or v < b[1]: b = (x, v)
        x, v = s.opt(b[0]); return (x, v) if v < b[1] else b
    def prof(s, name, val, xb):
        g = Fit.__new__(Fit); g.__dict__.update(s.__dict__); g.fix = dict(s.fix); g.fix[name] = val; g.free = [i for i, q in enumerate(s.NAMES) if q not in g.fix]; x, v = g.opt(s.full(xb)[g.free]); return x, v, g
    def interval(s, name, xb, vb, step=0.03):
        i = s.NAMES.index(name); c = s.full(xb)[i]; out = []
        for sg in (-1, 1):
            a, x, h = 0.0, xb, step; da = 0.0; lim = (c - s.LO[i]) if sg < 0 else (s.HI[i] - c)
            for _ in range(40):
                t = min(a + h, lim); xx, v, g = s.prof(name, c + sg * t, x); dv = v - vb
                if dv < -0.01: s.low = g.full(xx)[s.free]
                if dv >= 0.5:
                    lo, hi, dl, dh = a, t, da, dv
                    for _ in range(12):
                        w = lo + (hi - lo) * (0.5 if _ % 3 == 2 else min(0.95, max(0.05, (math.sqrt(0.5) - math.sqrt(max(dl, 0))) / max(math.sqrt(dh) - math.sqrt(max(dl, 0)), 1e-9)))); xw, vw, _g = s.prof(name, c + sg * w, g.full(xx)[s.free]); dw = vw - vb
                        if abs(dw - 0.5) < 0.01: lo = hi = w; break
                        if dw < 0.5: lo, dl = w, dw
                        else: hi, dh = w, dw
                    a = 0.5 * (lo + hi); break
                a, da, x = t, dv, g.full(xx)[s.free]; h *= 1.4
                if t >= lim - 1e-9: break
            out.append(a)
        return out[0], out[1]
def par(F, x): p = F.full(x) * F.SC; return {q: float(v) for q, v in zip(F.NAMES, p)}

# ---------------------------------------------------------------- error scale from satellites
def satellites(PM, say):
    r = dict(systems={}); D = []
    ni = icrs_basis(PM["ra"], PM["dec"])[0]
    for nme, rad in CAL.items():
        k = sep_deg(ni, SATS[nme][0], SATS[nme][1]) < rad
        if k.sum() < 5: r["systems"][nme] = dict(n=int(k.sum()), used=False); continue
        med = np.median(PM["dm"][k]); k &= np.abs(PM["dm"] - med) < 0.35; dk = 10 ** ((med + 5) / 5) / 1000; D.append((nme, PM["pm"][k, :2], cpm(PM["pm"][k]), (10.0 / (K474 * dk)) ** 2, dk, PM["g"][k]))
    keep = [np.ones(len(d[1]), bool) for d in D]
    def nll(chi, want=False):
        L = 0.0; MU = []; Q = []
        for (nme, y, C, s2, dk, g), k in zip(D, keep):
            V = chi * chi * C + s2 * np.eye(2); W = np.linalg.inv(V); mu = np.linalg.solve(W[k].sum(0), np.einsum("nij,nj->i", W[k], y[k])); q = np.einsum("ni,nij,nj->n", y - mu, W, y - mu); MU.append(mu); Q.append(q)
            L += 0.5 * np.sum(q[k] + np.log(np.linalg.det(V[k])))
        return (L, MU, Q) if want else L
    from scipy.optimize import minimize_scalar, brentq
    for it in range(20):
        c = minimize_scalar(nll, bounds=(0.5, 3.0), method="bounded", options=dict(xatol=1e-6)).x; L0, MU, Q = nll(c, True); new = [q <= 16.0 for q in Q]
        if all(np.array_equal(a, b) for a, b in zip(new, keep)): break
        keep = new
    lo = brentq(lambda t: nll(t) - L0 - 0.5, 0.5, c); hi = brentq(lambda t: nll(t) - L0 - 0.5, c, 3.0); r.update(chi=float(c), err=float(0.5 * (hi - lo)), n_used=int(sum(k.sum() for k in keep)), n_clipped=int(sum((~k).sum() for k in keep)))
    for (nme, y, C, s2, dk, g), k, mu, q in zip(D, keep, MU, Q):
        one = math.sqrt(np.sum(q[k]) / (2 * k.sum() - 2)) * c; r["systems"][nme] = dict(n=int(len(k)), used=int(k.sum()), d_kpc=float(dk), g_median=float(np.median(g[k])), pm_mean=[float(t) for t in mu], chi_alone=float(one), pm_err_median=float(np.median(np.sqrt(C[k][:, 0, 0]))))
        say(f"  {nme:9s} {k.sum():4d} of {len(k):4d} stars, {dk:5.1f} kpc, G {np.median(g[k]):.2f}, mean proper motion ({mu[0]:+.3f}, {mu[1]:+.3f}) mas/yr, scatter / error {one:.3f}")
    return r

# ---------------------------------------------------------------- mocks
def mock(S, T, tr, rng):
    """replace the speeds in S by draws from the model tr at the real positions, distances and errors"""
    S = dict(S); n = len(S["r"]); dt = S["d"] * (1 + DFRAC * rng.standard_normal(n)); pos = P0 + dt[:, None] * S["n"]; r = np.sqrt((pos ** 2).sum(1)); rh = pos / r[:, None]; ph = np.c_[-rh[:, 1], rh[:, 0], np.zeros(n)]
    sr = tr["f"] * np.sqrt(sr2(T, tr["beta"], np.log(r))); g = rng.standard_normal((n, 3)); gr = np.einsum("ni,ni->n", g, rh)[:, None] * rh
    v = np.array([tr["Ux"], tr["Uy"], tr["Uz"]]) + tr["vr0"] * rh + tr["vphi"] * ph + sr[:, None] * (gr + math.sqrt(1 - tr["beta"]) * (g - gr))
    if "v" in S: S["v"] = np.einsum("ni,ni->n", v, S["n"]) + S["ev"] * rng.standard_normal(n)
    has = np.all(np.isfinite(S["pm"]), 1); vt = np.c_[np.einsum("ni,ni->n", v, S["e"]), np.einsum("ni,ni->n", v, S["m"])]
    if "v" not in S:
        w = rng.random(n); b = (w >= tr["eq"]) & (w < tr["eq"] + tr["eb"]); vt[b] = 400.0 * rng.standard_normal((int(b.sum()), 2))
    mu = (vt - S["vsunt"]) / (K474 * dt[:, None])
    if "v" not in S: mu[w < tr["eq"]] = 0.0
    pm = S["pm"].copy(); L = np.linalg.cholesky(cpm(pm[has])); pm[has, :2] = mu[has] + tr["chi"] * np.einsum("nij,nj->ni", L, rng.standard_normal((int(has.sum()), 2))); S["pm"] = pm; return derive(S)
TRUTH = dict(f=1.0, beta=0.3, Ux=0.0, Uy=-17.0, Uz=-31.0, vr0=-20.0, vphi=-10.0, chi=1.05, eq=0.01, eb=0.01)

# ---------------------------------------------------------------- modes
class Out:
    def __init__(s): s.L = []
    def __call__(s, t=""): print(t, flush=True); s.L.append(str(t))
    def save(s, name): open(os.path.join(HERE, name), "w").write("\n".join(s.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
def known():
    say = Out(); R = dict(lane="FHS1", part="known answers"); ok = True
    lng = math.log(1.0) + 2 * math.log(180e3) - LSG - math.log(KPC); T = sr2_table(lng, 4.4); dev = 0.0
    for b in (-1.0, 0.0, 0.3, 0.8):
        for r in (60.0, 90.0, 120.0): dev = max(dev, abs(math.sqrt(float(sr2(T, b, math.log(r)))) / (180.0 / math.sqrt(4.4 - 2 * b)) - 1))
    k = dev < 1e-3; ok &= k; say(f"K1 the integral against V / sqrt(alpha - 2 beta): largest difference {dev:.1e} -> {'PASS' if k else 'FAIL'}"); R["K1"] = dict(dev=dev, ok=bool(k))
    want = {"B_canonical": (174.9, 174.4, 174.0, 175.6, 175.4), "B_alt": (182.9, 182.3, 181.9, 181.9, 180.1), "H": (182.7, 180.0, 177.4, 172.3, 165.3)}
    dev = max(abs(vc(m, r) / w - 1) for m, ws in want.items() for r, w in zip((80, 90, 100, 120, 150), ws)); m80 = [vc(m, 80) ** 2 * 80 / G_AST / 1e11 for m in ("B_canonical", "B_alt")]; k = dev < 3e-3 and abs(m80[0] / 5.691 - 1) < 3e-3 and abs(m80[1] / 6.218 - 1) < 3e-3
    ok &= k; say(f"K2 the field against the criteria's numbers: largest difference {dev:.1e}; mass at 80 kpc {m80[0]:.3f} / {m80[1]:.3f}e11 -> {'PASS' if k else 'FAIL'}"); R["K2"] = dict(dev=dev, m80=m80, ok=bool(k))
    RAW = load_all(("BHB", "PM")); S = rv_sample(RAW, win=(55.0, 80.0), sats=False, lists=("BHB",)); v, e2 = S["v"], S["ev"] ** 2
    def nl(s):
        w = 1 / (s * s + e2); mu = np.sum(w * v) / np.sum(w); return 0.5 * np.sum(w * (v - mu) ** 2 - np.log(w))
    from scipy.optimize import minimize_scalar
    s = minimize_scalar(nl, bounds=(20, 300), method="bounded").x; k = len(v) == 125 and abs(s - 95.3) <= 0.5; ok &= k; say(f"K3 RAW1's DESI stars at 55 to 80 kpc: {len(v)} stars, {s:.2f} km/s (RAW1: 125 stars, 95.3) -> {'PASS' if k else 'FAIL'}"); R["K3"] = dict(n=len(v), sigma=float(s), ok=bool(k))
    say("error scale of the DR4 proper motions, from RR Lyrae inside satellites:"); R["chi"] = satellites(RAW["PM"], say); c = R["chi"]; k = 0.9 <= c["chi"] <= 1.3; ok &= k
    say(f"  all together: chi {c['chi']:.3f} +- {c['err']:.3f} from {c['n_used']} stars ({c['n_clipped']} clipped) -> {'inside' if k else 'OUTSIDE'} [0.9, 1.3]"); R["ok"] = bool(ok); say(f"known answers: {'PASS' if ok else 'FAIL'}"); json.dump(R, open(os.path.join(HERE, "fhs1_known.json"), "w"), indent=1); say.save("fhs1_known.out")
def prior():
    c = json.load(open(os.path.join(HERE, "fhs1_known.json"))); assert c["ok"]; return c["chi"]["chi"], math.hypot(c["chi"]["err"], 0.03)
def mocks(ftrue, n, seed):
    t0 = time.time(); RAW = load_all(); RV, PM = rv_sample(RAW), pm_sample(RAW); _, sc = prior(); T = table("B_canonical"); rng = np.random.default_rng(seed); rows = []; tr = dict(TRUTH, f=ftrue)
    for i in range(n):
        F = Fit(mock(RV, T, tr, rng), mock(PM, T, tr, rng), T, tr["chi"] + sc * rng.standard_normal(), sc); x, v = F.best(starts=((ftrue, 0.3), (0.9, -0.5))); p = par(F, x); _, vt, _g = F.prof("f", ftrue, x); rows.append([p["f"], p["beta"], p["Ux"], p["Uy"], p["Uz"], v, vt - v])
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True); json.dump(dict(f_true=ftrue, seed=seed, n_rv=len(RV["r"]), n_pm=len(PM["r"]), cols=["f", "beta", "Ux", "Uy", "Uz", "nll", "dnll_at_truth"], rows=rows), open(os.path.join(HERE, "runs", f"mocks_{ftrue:.2f}_{seed}.json"), "w"))
    a = np.array(rows); print(f"mocks f {ftrue} seed {seed}: {n} fits, mean f {a[:, 0].mean():.4f} +- {a[:, 0].std(ddof=1) / math.sqrt(n):.4f}, scatter {a[:, 0].std(ddof=1):.4f}, truth inside 68 per cent interval {np.mean(a[:, 6] <= 0.5):.2f}; {time.time() - t0:.0f} s")
def word(f, s):
    if s > 0.15: return "NO VERDICT"
    z = (f - 1) / s; side = "COLD" if z < 0 else "HOT"; return "PASSES" if abs(z) <= 2 else ("LEANS " if abs(z) <= 3 else "FAILS ") + side
def read_mocks():
    import glob; D = {}
    for fn in sorted(glob.glob(os.path.join(HERE, "runs", "mocks_*.json"))):
        d = json.load(open(fn)); D.setdefault(round(d["f_true"], 2), []).extend(d["rows"])
    return {k: np.array(v) for k, v in D.items()}
def one_fit(RV, PM, T, ch, con=None, fix=None, prof=False):
    F = Fit(RV, PM, T, ch[0], ch[1], con=con, fix=fix); x, v = F.best(); r = dict(par(F, x), nll=float(v))
    if prof:
        for _ in range(4):   # if a profile point beats the best fit, start again from there
            F.low = None; lo, hi = F.interval("f", x, v)
            if F.low is None: break
            x, v = F.opt(F.low); r = dict(par(F, x), nll=float(v))
        r.update(f_lo=float(lo), f_hi=float(hi), f_stat=float(0.5 * (lo + hi)))
    return r
def clipped(RV, PM, T, ch, nsig=3.0):
    """v3: drop radial velocities beyond nsig of the fit, refit, repeat until nothing changes"""
    keep = np.ones(len(RV["v"]), bool)
    for _ in range(12):
        S = {k: (a[keep] if isinstance(a, np.ndarray) else a) for k, a in RV.items()}; r = one_fit(S, PM, T, ch); U = np.array([r["Ux"], r["Uy"], r["Uz"]]); cr = np.einsum("ni,ni->n", RV["n"], RV["rh"])
        y = RV["v"] - np.einsum("ni,i->n", RV["n"], U) - r["vr0"] * cr - r["vphi"] * np.einsum("ni,ni->n", RV["n"], RV["phs"]); s = np.sqrt(r["f"] ** 2 * sr2(T, r["beta"], np.log(RV["r"])) * ((1 - r["beta"]) + r["beta"] * cr ** 2) + RV["ev"] ** 2)
        new = np.abs(y) <= nsig * s
        if np.array_equal(new, keep): break
        keep = new
    return r, int((~keep).sum())
def disp1(v, e2):
    """plain spread of a list of speeds about a free mean, errors removed"""
    from scipy.optimize import minimize_scalar
    def nl(s):
        w = 1 / (s * s + e2); mu = np.sum(w * v) / np.sum(w); return 0.5 * np.sum(w * (v - mu) ** 2 - np.log(w))
    s = float(minimize_scalar(nl, bounds=(1, 400), method="bounded").x); w = 1 / (s * s + e2); mu = float(np.sum(w * v) / np.sum(w)); return mu, s, s / math.sqrt(2 * len(v)) * float(np.mean(s * s / (s * s + e2))) ** -1
PUB = (("DESI K giants", 101.4, 6.1, 92.0), ("H3+ giants", 77.0, 4.5, 100.0), ("Keck RR Lyrae", 70.0, 7.0, 100.0))
RFX = dict(canonical=((21.11, 5.50), (28.33, 0.82)), alt=((21.71, 5.65), (26.92, 0.66)))
MODELS = ("B_canonical", "B_alt", "H", "N")
def lb_unit(l, b): l, b = math.radians(l), math.radians(b); return np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
def grade(model):
    """everything for one model; written to runs/stars_<model>.json so that the models can run side by side"""
    t0 = time.time(); RAW = load_all(); ch = prior(); RV, PM = rv_sample(RAW), pm_sample(RAW); T = table(model); ft = "canonical" if model in ("H", "N") else model[2:]; MK = read_mocks(); a = MK[1.0]; bias, sm = float(a[:, 0].mean()), float(a[:, 0].std(ddof=1))
    n0 = one_fit(RV, PM, T, ch, prof=True); f39 = one_fit(RV, PM, table(model, 3.9), ch)["f"]; f49 = one_fit(RV, PM, table(model, 4.9), ch)["f"]
    st = max(n0["f_stat"], sm); sa = 0.5 * abs(f49 - f39) / bias; f = n0["f"] / bias; sf = math.hypot(st, sa); w0 = word(f, sf); ok = abs(bias - 1) <= 0.05
    if not ok: w0 = "NO VERDICT"
    R = dict(model=model, n_rv=len(RV["r"]), n_pm=len(PM["r"]), fit=n0, f39=f39, f49=f49, bias=bias, mock_scatter=sm, f=f, s_stat=st, s_alpha=sa, s_f=sf, z=(f - 1) / sf, word=w0, V_model_90=vc(model, 90.0), V_90=f * vc(model, 90.0), V_90_err=sf * vc(model, 90.0))
    sr = n0["f"] * math.sqrt(float(sr2(T, n0["beta"], math.log(90.0)))); R.update(sigma_r_90=sr, sigma_t_90=sr * math.sqrt(1 - n0["beta"]), M_90=(f * vc(model, 90.0)) ** 2 * 90 / G_AST, M_90_err=2 * sf / f * (f * vc(model, 90.0)) ** 2 * 90 / G_AST, M_model_90=vc(model, 90.0) ** 2 * 90 / G_AST)
    if model in ("B_canonical", "B_alt"):
        V = {}; put = lambda k, r, **q: V.__setitem__(k, dict(f=r["f"] / bias, beta=r["beta"], word=word(r["f"] / bias, sf) if ok else "NO VERDICT", **q))
        put("v1 error scale 1", one_fit(RV, PM, T, ch, fix=dict(chi=1.0))); put("v2 no contamination parts", one_fit(RV, PM, T, ch, fix=dict(eq=0.0, eb=0.0))); r, k = clipped(RV, PM, T, ch); put("v3 radial speeds clipped at 3 sigma", r, dropped=k)
        put("v4 Sagittarius band 20 deg", one_fit(rv_sample(RAW, sgr=20.0), pm_sample(RAW, sgr=20.0), T, ch)); put("v5 no Rule 6", one_fit(RV, PM, table("law_" + ft), ch)); put("v6 counts steepen to r^-7.5 beyond 103 kpc", one_fit(RV, PM, table(model, ALPHA, (103.0, 7.5)), ch))
        put("v7 without the BHB", one_fit(rv_sample(RAW, lists=("KG", "RL")), PM, T, ch)); put("v8 without the K giants", one_fit(rv_sample(RAW, lists=("BHB", "RL")), PM, T, ch)); put("v9 without the RR Lyrae radial speeds", one_fit(rv_sample(RAW, lists=("BHB", "KG")), PM, T, ch))
        put("v10 window 80 to 100 kpc", one_fit(rv_sample(RAW, win=(80.0, 100.0)), pm_sample(RAW, win=(80.0, 100.0)), T, ch)); put("v11 PS1 stars only", one_fit(RV, pm_sample(RAW, ps1only=True), T, ch))
        put("v12a distances x 1.05", one_fit(RV, pm_sample(RAW, dscale=1.05), T, ch)); put("v12b distances x 0.95", one_fit(RV, pm_sample(RAW, dscale=0.95), T, ch)); put("v13 RR Lyrae frame +20 km/s", one_fit(rv_sample(RAW, rl_shift=20.0), PM, T, ch)); put("v13 RR Lyrae frame -20 km/s", one_fit(rv_sample(RAW, rl_shift=-20.0), PM, T, ch))
        R["variants"] = V; R["fragile"] = sorted(k for k, q in V.items() if q["word"] != w0); C = {}
        for nme, s, e, rr in PUB: r = one_fit(RV, PM, T, ch, con=(s, e, rr)); C[nme] = dict(f=r["f"] / bias, beta=r["beta"], word=word(r["f"] / bias, sf) if ok else "NO VERDICT")
        R["contested"] = sorted(k for k, q in C.items() if q["word"] != w0); shape = lambda q: math.sqrt(float(sr2(T, n0["beta"], math.log(90.0)) / sr2(T, n0["beta"], math.log(q))))
        own = Fit(RV, None, T, *ch, fix=dict(beta=n0["beta"], chi=ch[0], eq=0.0, eb=0.0)); xo, vo = own.best(starts=((1.0, 0.3), (0.8, 0.3))); lo, hi = own.interval("f", xo, vo); srb = math.sqrt(float(sr2(T, n0["beta"], math.log(90.0)))); so, eo = own.full(xo)[0] * srb, 0.5 * (lo + hi) * srb
        X = np.array([so] + [s * shape(rr) for _n, s, _e, rr in PUB]); E = np.array([eo] + [e * shape(rr) for _n, _s, e, rr in PUB]); w = E ** -2; m = np.sum(w * X) / w.sum(); Qh = np.sum(w * (X - m) ** 2); tau2 = max(0.0, (Qh - 3) / (w.sum() - np.sum(w * w) / w.sum())); w = 1 / (E ** 2 + tau2); m, em = float(np.sum(w * X) / w.sum()), float(w.sum() ** -0.5)
        r = one_fit(RV, PM, T, ch, con=(m, em, 90.0)); C["all four together"] = dict(f=r["f"] / bias, beta=r["beta"], word=word(r["f"] / bias, sf) if ok else "NO VERDICT", sigma_r=m, err=em, own_scatter=math.sqrt(tau2), chi2=float(Qh)); R["published"] = C; R["own_sigma_r_90"] = (float(so), float(eo))
        B_RV, B_PM = rv_sample(RAW, win=(60.0, 80.0)), pm_sample(RAW, win=(60.0, 80.0)); r = one_fit(B_RV, B_PM, T, ch, prof=True); g39 = one_fit(B_RV, B_PM, table(model, 3.9), ch)["f"]; g49 = one_fit(B_RV, B_PM, table(model, 4.9), ch)["f"]; R["bridge_60_80"] = dict(n_rv=len(B_RV["r"]), n_pm=len(B_PM["r"]), f=r["f"], beta=r["beta"], s_f=math.hypot(r["f_stat"], 0.5 * abs(g49 - g39)), fit=r)
        ap = lb_unit(74.4, -51.0); U = np.array([n0["Ux"], n0["Uy"], n0["Uz"]]); Tm = a[:, 2:5] @ -ap; v, ev = float(-U @ ap), float(Tm.std(ddof=1)); R["drift"] = dict(U=U.tolist(), U_err=a[:, 2:5].std(0, ddof=1).tolist(), travel_along=v, err=ev, z=[(v - b) / math.hypot(ev, sb) for b, sb in RFX[ft]])
    R["seconds"] = time.time() - t0; json.dump(R, open(os.path.join(HERE, "runs", f"stars_{model}.json"), "w"), indent=1); print(f"{model}: written, {R['seconds']:.0f} s")
def stars():
    """collect the four models and print the result"""
    say = Out(); G = {m: json.load(open(os.path.join(HERE, "runs", f"stars_{m}.json"))) for m in MODELS}; MK = read_mocks(); RAW = load_all(); RV, PM = rv_sample(RAW), pm_sample(RAW); ch = prior()
    a = MK[1.0]; cov = float(np.mean(a[:, 6] <= 0.5)); k4 = abs(a[:, 0].mean() - 1) <= 0.05 and 0.55 <= cov <= 0.80
    say(f"FHS1. Radial velocities {len(RV['r'])} stars (BHB {np.sum(RV['name'] == 'BHB')}, K giants {np.sum(RV['name'] == 'KG')}, RR Lyrae {np.sum(RV['name'] == 'RL')}; {RV['ndup']} repeats removed; {int(np.all(np.isfinite(RV['pm']), 1).sum())} BHB with DR4 proper motions), median r {np.median(RV['r']):.1f} kpc")
    say(f"Proper motions {len(PM['r'])} RR Lyrae (PS1 {np.sum(PM['src'] == 1)}, DES {np.sum(PM['src'] == 2)}), median r {np.median(PM['r']):.1f} kpc, median error {np.median(np.sqrt(0.5 * np.trace(PM['Cv'], axis1=1, axis2=2))):.0f} km/s per component; error scale prior {ch[0]:.3f} +- {ch[1]:.3f}")
    say(f"K4 mocks: {len(a)} at f = 1, mean f {a[:, 0].mean():.4f}, scatter {a[:, 0].std(ddof=1):.4f}, truth inside the 68 per cent interval {cov:.2f} -> {'PASS' if k4 else 'FAIL'}"); b, POW = float(a[:, 0].mean()), {}
    for nme in ("BHB", "KG", "RL"):
        k = RV["name"] == nme; mu, s, e = disp1(RV["v"][k], RV["ev"][k] ** 2); say(f"  plain spread of radial speeds, {nme}: {s:.1f} +- {e:.1f} km/s about {mu:+.1f} ({k.sum()} stars)"); POW.setdefault("spread", {})[nme] = (mu, s, e, int(k.sum()))
    for ft in FOOT:
        R = G["B_" + ft]; n = R["fit"]; w = R["word"] if k4 else "NO VERDICT"; tag = (" FRAGILE" if R["fragile"] else "") + (" CONTESTED" if R["contested"] else ""); R["final"] = w + tag
        pw = {f"{q:.2f}": float(np.mean([word(x / b, R["s_f"]) != "PASSES" for x in MK[q][:, 0]])) for q in sorted(MK) if q != 1.0}; R["power"] = pw; bad = {f"{q:.2f}": float(np.mean([word(x / b, R["s_f"]).startswith("FAILS") for x in MK[q][:, 0]])) for q in sorted(MK) if q != 1.0}; R["power_fails"] = bad
        say(f"\n[{ft}] {R['final']}: f = {R['f']:.3f} +- {R['s_f']:.3f} (stars {R['s_stat']:.3f}, counts {R['s_alpha']:.3f}), z = {R['z']:+.2f}; circular speed at 90 kpc {R['V_90']:.0f} +- {R['V_90_err']:.0f} km/s against form B's {R['V_model_90']:.1f}; mass inside 90 kpc {R['M_90'] / 1e11:.2f} +- {R['M_90_err'] / 1e11:.2f}e11 against {R['M_model_90'] / 1e11:.2f}e11")
        say(f"  beta {n['beta']:.2f}, sigma_r {R['sigma_r_90']:.1f}, sigma_t {R['sigma_t_90']:.1f} km/s at 90 kpc; drift ({n['Ux']:+.0f}, {n['Uy']:+.0f}, {n['Uz']:+.0f}), radial {n['vr0']:+.0f}, rotation {n['vphi']:+.0f}; error scale {n['chi']:.3f}, still objects {n['eq']:.3f}, broad {n['eb']:.3f}; raw f {n['f']:.3f} -{n['f_lo']:.3f} +{n['f_hi']:.3f}; at slopes 3.9 / 4.9: {R['f39']:.3f} / {R['f49']:.3f}")
        for k, q in R["variants"].items(): say(f"  {k:46s} f {q['f']:.3f} beta {q['beta']:+.2f} {q['word']}" + (f" ({q['dropped']} dropped)" if "dropped" in q else ""))
        for k, q in R["published"].items(): say(f"  radial speeds from {k:28s} f {q['f']:.3f} beta {q['beta']:+.2f} {q['word']}" + (f" (sigma_r {q['sigma_r']:.1f} +- {q['err']:.1f}, own scatter {q['own_scatter']:.1f}, chi2 {q['chi2']:.1f} for 3)" if "sigma_r" in q else ""))
        say(f"  FRAGILE through: {', '.join(R['fragile']) or 'nothing'}; CONTESTED by: {', '.join(R['contested']) or 'nothing'}"); say("  power, share of mocks that leave PASSES (that reach FAILS): " + "; ".join(f"true f {q}: {pw[q]:.2f} ({bad[q]:.2f})" for q in pw))
        q = R["bridge_60_80"]; say(f"  bridge 60 to 80 kpc ({q['n_rv']} + {q['n_pm']} stars): f {q['f']:.3f} +- {q['s_f']:.3f}, beta {q['beta']:.2f}"); d = R["drift"]; say(f"  drift of the Milky Way along RFX1's direction {d['travel_along']:.0f} +- {d['err']:.0f} km/s; against RFX1's two bounds z {d['z'][0]:+.2f} / {d['z'][1]:+.2f} (exceeds at 2)")
    for m in ("H", "N"): R = G[m]; say(f"\n[{m}, not graded] f = {R['f']:.3f} +- {R['s_f']:.3f}, z = {R['z']:+.2f}; needs {R['V_model_90']:.1f} km/s at 90 kpc, beta {R['fit']['beta']:.2f}")
    json.dump(dict(lane="FHS1", K4=bool(k4), coverage=cov, spreads=POW["spread"], models=G), open(os.path.join(HERE, "fhs1_stars.json"), "w"), indent=1); say.save("fhs1_stars.out")
def mutate():
    say = Out(); RAW = load_all(); ch = prior(); RV, PM = rv_sample(RAW), pm_sample(RAW); T = table("B_canonical"); G = json.load(open(os.path.join(HERE, "fhs1_stars.json")))["models"]["B_canonical"]; b, sf, f0 = G["bias"], G["s_f"], G["f"]; R = {}
    m1 = one_fit(derive(dict(RV), -1.0), derive(dict(PM), -1.0), T, ch)
    def swap(S): S = dict(S); S["pm"] = S["pm"][:, [1, 0, 3, 2, 4]]; return derive(S)
    m2 = one_fit(swap(RV), swap(PM), T, ch); m3 = one_fit(RV, None, T, ch, fix=dict(beta=1.0, chi=ch[0], eq=0.0, eb=0.0))
    for k, r in (("M1 the Sun's motion with its sign flipped", m1), ("M2 the two proper-motion components swapped", m2), ("M3 no sideways motion at all, radial speeds only", m3)):
        f = r["f"] / b; R[k] = dict(f=f, shift_in_sigma=(f - f0) / sf, fit=r); say(f"{k}: f {f:.3f} against {f0:.3f}, moved by {(f - f0) / sf:+.1f} sigma -> {'BITES' if abs(f - f0) > sf else 'does not bite'}; word {word(f, sf)}")
    json.dump(R, open(os.path.join(HERE, "fhs1_MUTATE.json"), "w"), indent=1); say.save("fhs1_MUTATE.out")
if __name__ == "__main__":
    np.seterr(all="ignore"); m = sys.argv[1]
    if m == "known": known()
    elif m == "mocks": mocks(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif m == "grade": grade(sys.argv[2])
    elif m == "stars": stars()
    elif m == "mutate": mutate()
