#!/usr/bin/env python3
"""SLS3 (2026-11-20): the neighbour test inside the GAMA fields with measured redshifts. Criteria FROZEN_CRITERIA.md
(+ AMENDMENT_*.md). Run from this folder:  python3 -I sls3.py  -> sls3.out, sls3.json
Reads the staged KiDS lensing arrays, KiDS-bright + LePhare, GAMA G3CGalv10 (north), GKV G23 (south), GKV G09 (cross-check),
parsed as plain numbers. Reuses SLS2's code (copied). No shear catalogue. kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json, math, time, hashlib, glob, csv, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
import numpy as np
from scipy.integrate import quad
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CH2
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
SLS1 = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search")
EXT_N = os.path.join(REPO, "..", "_external_data")
T0 = time.time(); OUT = []; RES = {}
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def T(): return f"[{time.time() - T0:.0f} s, max RSS {rss():.2f} GB]"
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
for f in ["FROZEN_CRITERIA.md"] + sorted(os.path.basename(x) for x in glob.glob(os.path.join(HERE, "AMENDMENT_*.md"))):
    P(f"{f} sha256 " + hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; kpc = Mpc / 1e3; c_SI = 2.998e8; H0_SI = 70e3 / Mpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt"); NPAT = 50
COLS = np.arange(1, 15); NB = 15; HART = (NPAT - len(COLS) - 2) / (NPAT - 1); SIGF = 1.25
BOX = {"G09": (129, 141, -2, 3), "G12": (174, 186, -3, 2), "G15": (211.5, 223.5, -2, 3), "G23": (339, 351, -35, -30)}
FN = list(BOX)
def mgal_of(lm): return 10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))
ZZ = np.linspace(0, 1.0, 4096); EZ = np.sqrt(0.3 * (1 + ZZ) ** 3 + 0.7)
CHIZ = np.concatenate([[0], np.cumsum(0.5 * (1 / EZ[1:] + 1 / EZ[:-1]) * np.diff(ZZ))]) * (c_SI / H0_SI) / Mpc
def DCs(z): return np.interp(z, ZZ, CHIZ)                              # for spec-z (the record's convention)
def DCp(z, n=2048):                                                    # hostscan's photo-z convention
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def field_of(ra, dec):
    f = np.full(len(ra), -1)
    for k, (a0, a1, d0, d1) in enumerate(BOX.values()):
        f[(ra >= a0) & (ra < a1) & (dec >= d0) & (dec < d1)] = k
    return f
def readcsv(path, cols):
    out = {c: [] for c in cols}
    with open(path, newline="") as fh:
        rd = csv.reader(fh); hdr = next(rd); ix = [hdr.index(c) for c in cols]
        for row in rd:
            for c, i in zip(cols, ix):
                v = row[i].strip('"')
                out[c].append(float(v) if v not in ("", "NA", "null") else np.nan)
    return {c: np.array(v) for c, v in out.items()}

# ------------------------------------------------------------------ lenses (all W10) and KiDS catalogue
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
PR = np.load(os.path.join(SLS1, "sls1_lensprops.npz"))
NL = len(ln["z"]); WG = PL["WG"]; WW = PL["WW"]; EDGES = PL["gbar_edges"]
spatch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
zl = ln["z"]; chil = ln["chi"]; typ = ln["typ"]; lMs = ln["logM"]; Mg = ln["Mgal"] * Msun; lMb = np.log10(ln["Mgal"])
ra_l, dec_l = ln["ra"], ln["dec"]; ur = PR["ur"]; catl = PR["cat_idx"]; NORTHK = dec_l > -15
hfP = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
DAl = chil / (1 + zl); RH = np.minimum(3.0, np.sqrt(G * Mg / 1e-15) / Mpc)
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b_ = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
r_ = np.array(b_["MAG_AUTO_CALIB"], "f8"); zp_ = np.array(b_["zphot_ANNz2"], "f8")
lM_ = np.array(Lp["MASS_MED"], "f8") + 0.15; ra_ = np.array(b_["RAJ2000"], "f8"); dec_ = np.array(b_["DECJ2000"], "f8")
del b_, Lp; HB.close(); HL.close()
NK = len(ra_); fK = field_of(ra_, dec_)
pool = (r_ < 20) & (zp_ >= 0.02) & (zp_ <= 0.8) & np.isfinite(lM_) & (lM_ > 7)
P(f"KiDS-bright {NK:,}; in boxes {int((fK >= 0).sum()):,}; pool in boxes {int((pool & (fK >= 0)).sum()):,}  {T()}")

# ------------------------------------------------------------------ GAMA, matched to KiDS-bright within 1 arcsec
gN = readcsv(os.path.join(EXT_N, "cfg519_work", "G3CGalv10.csv"), ["RA", "Dec", "Z", "Rpetro"])
gS = readcsv(os.path.join(REPO, "_external_data", "sls3_gama_g23_2026_11_20", "gkv_stellarmass_g23.csv"), ["RA", "DEC", "redshift", "logmstar"])
g9 = readcsv(os.path.join(EXT_N, "gama_dr4_gkv", "gkv_stellarmass_g09.csv"), ["RA", "DEC", "redshift", "logmstar"])
for nm, g, zc in (("G3C", gN, "Z"), ("GKV23", gS, "redshift"), ("GKV09", g9, "redshift")):
    P(f"  {nm}: {len(g[zc]):,} rows; 0 < z < 1: {int(((g[zc] > 0) & (g[zc] < 1)).sum()):,}")
selN = (gN["Z"] > 0.002) & (gN["Z"] < 1) & (field_of(gN["RA"], gN["Dec"]) >= 0) & (field_of(gN["RA"], gN["Dec"]) < 3)
selS = (gS["redshift"] > 0) & (gS["redshift"] < 1) & (field_of(gS["RA"], gS["DEC"]) == 3)
sel9 = (g9["redshift"] > 0) & (g9["redshift"] < 1) & (field_of(g9["RA"], g9["DEC"]) == 0)
inbox = np.where(fK >= 0)[0]; treeB = cKDTree(unitvec(ra_[inbox], dec_[inbox])); TOL = 2 * math.sin(math.radians(1 / 3600) / 2)
def match(ra, dec):
    d, j = treeB.query(unitvec(ra, dec), distance_upper_bound=TOL); ok = np.isfinite(d)
    k = np.full(len(ra), -1); k[ok] = inbox[j[ok]]; return k, d
zsK = np.full(NK, np.nan); gkvM = np.full(NK, np.nan)
for g, sel, zc, mc in ((gN, selN, "Z", None), (gS, selS, "redshift", "logmstar")):
    ii = np.where(sel)[0]; k, d = match(g["RA"][ii], g["Dec" if "Dec" in g else "DEC"][ii])
    o = np.argsort(-d)                                                 # nearest written last
    for a in o:
        if k[a] >= 0:
            zsK[k[a]] = g[zc][ii[a]]
            if mc: gkvM[k[a]] = g[mc][ii[a]]
k9, _ = match(g9["RA"][sel9], g9["DEC"][sel9]); m9 = k9 >= 0
gkv9z = np.full(NK, np.nan); gkv9z[k9[m9]] = g9["redshift"][sel9][m9]; gkvM[k9[m9]] = g9["logmstar"][sel9][m9]
P(f"  matched: north G3C {int(np.isfinite(zsK[fK < 3]).sum()):,}, south GKV {int(np.isfinite(zsK[fK == 3]).sum()):,}, GKV09 {int(m9.sum()):,}  {T()}")

# ------------------------------------------------------------------ KA0 and the PHOTO NULL (all W10, SLS2 statistic)
fL = field_of(ra_l, dec_l)
P("\n== KA0")
cnt = [int((fL == k).sum()) for k in range(4)]; he = [int(((fL == k) & ~hfP & (typ == 1)).sum()) for k in range(4)]
fe = [int(((fL == k) & hfP & (typ == 1)).sum()) for k in range(4)]
P(f"  per field W10 {cnt}; photo hosted early {he}; host-free early {fe}")
check("KA0 per-field counts", cnt == [11566, 11667, 11639, 8675] and he == [4043, 3830, 3957, 2676] and fe == [1825, 1849, 1926, 1422], "lead's numbers")

# law cells (ILC1 projection), chunked by lens
XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
def law_profile():
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x); Xs = np.logspace(-3, 3.5, 400); out = []
    for X in Xs:
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=400)[0]
        inner = (math.sqrt(1 + 4 * X * X) - 1) / 2
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(1 - X * X / (x * x))), X, np.inf, limit=400)[0]
        out.append(4 * ((1.0 + inner + outer) / (math.pi * X * X) - sig))
    return Xs, np.array(out)
LX, LF = law_profile()
def law_cells(a0, idx):
    out = np.zeros((len(idx), NB))
    for c0 in range(0, len(idx), 10000):
        ii = idx[c0:c0 + 10000]; M = Mg[ii]
        t_lo = G * M[:, None] / EDGES[None, 1:]; t_hi = np.minimum(G * M[:, None] / EDGES[None, :-1], R3); ok = t_hi > t_lo
        R = np.sqrt(np.where(ok[..., None], t_lo[..., None] + (t_hi - t_lo)[..., None] * (XG + 1) / 2, 1.0))
        f = a0 * np.exp(np.interp(np.log(R / np.sqrt(G * M / a0)[:, None, None]), np.log(LX), np.log(LF)))
        out[c0:c0 + len(ii)] = np.where(ok, (f * WGL).sum(-1) / 2, 0.0)
    return out
ALL = np.arange(NL)
LAWALL = {f: law_cells(A0[f], ALL) for f in FOOT}
P(f"law cells (all W10, chunked) {T()}")
def jks(x): x = np.asarray(x); return float(math.sqrt((len(x) - 1) / len(x) * ((x - x.mean()) ** 2).sum()))
def survey_fit(mask, cell):
    pm = spatch[mask]; ww = WW[mask][:, COLS]; wg = WG[mask][:, COLS]; wm = ww * cell[mask][:, COLS]
    bc = lambda a: np.stack([np.bincount(pm, weights=a[:, k], minlength=NPAT) for k in range(a.shape[1])], 1)
    Sg, Sw, Sm = bc(wg), bc(ww), bc(wm); tg, tw, tm = Sg.sum(0), Sw.sum(0), Sm.sum(0)
    D = 4 * G * tg / tw; M = tm / tw; Dl = 4 * G * (tg - Sg) / (tw - Sw)
    C = (NPAT - 1) / NPAT * (Dl - Dl.mean(0)).T @ (Dl - Dl.mean(0)); Ci = np.linalg.inv(C) * HART
    return float(M @ Ci @ D / (M @ Ci @ M)), float(1 / math.sqrt(M @ Ci @ M)) * SIGF, C, tw
P("\n== PHOTO NULL (all W10 by KiDS region, SLS2 statistic, canonical)")
lead = {("hosted", True): 1.569, ("hosted", False): 2.139, ("free", True): 2.001, ("free", False): 1.611}
okn = True
for cls, cm in (("hosted", ~hfP), ("free", hfP)):
    for reg in (True, False):
        A, s, _, _ = survey_fit(cm & (typ == 1) & (NORTHK == reg), LAWALL["canonical"])
        okn &= abs(A - lead[(cls, reg)]) < 0.05
        P(f"  early {cls:6s} {'KiDS-N' if reg else 'KiDS-S'}: A_L {A:.3f} +- {s:.3f} (lead {lead[(cls, reg)]})")
check("PHOTO NULL reproduces the lead's region amplitudes (0.05)", okn, "")
CFULL = {}; WFULL = {}
for t in (0, 1):
    _, _, C, tw = survey_fit(typ == t, LAWALL["canonical"]); CFULL[t] = C; WFULL[t] = tw

# ------------------------------------------------------------------ in-box lens sample, edge rule, spec lenses
theta = np.degrees(RH / DAl)
edge_ok = np.zeros(NL, bool)
for k, (a0, a1, d0, d1) in enumerate(BOX.values()):
    m = fL == k; cd = np.cos(np.radians(dec_l[m]))
    edge_ok[m] = ((ra_l[m] - theta[m] / cd) >= a0) & ((ra_l[m] + theta[m] / cd) < a1) & ((dec_l[m] - theta[m]) >= d0) & ((dec_l[m] + theta[m]) < d1)
zsl = zsK[catl]
INB = (fL >= 0) & edge_ok
SPEC = INB & np.isfinite(zsl) & (zsl > 0.002)
P(f"\nin-box {int((fL >= 0).sum()):,}; non-edge {int(INB.sum()):,}; spec lenses {int(SPEC.sum()):,} " +
  " ".join(f"{FN[k]} {int((SPEC & (fL == k)).sum()):,}/{int((INB & (fL == k)).sum()):,}" for k in range(4)))
strip = np.where(fL >= 0, fL * 12 + np.clip(np.floor(ra_l - np.array([v[0] for v in BOX.values()])[np.maximum(fL, 0)]).astype(int), 0, 11), -1)

# ------------------------------------------------------------------ STAGE 0
P(f"\n== STAGE 0: SORTING AUDIT  {T()}")
REG = {"G09": [0], "G12": [1], "G15": [2], "G23": [3], "N": [0, 1, 2], "S": [3], "all": [0, 1, 2, 3]}
def inreg(fv, reg): return np.isin(fv, REG[reg])
def pz(dz):
    if len(dz) == 0: return (np.nan, np.nan, np.nan, 0)
    med = np.median(dz); return (float(med), float(1.4826 * np.median(np.abs(dz - med))), float(np.mean(np.abs(dz) > 0.05)), len(dz))
S0 = {}
poolspec = pool & np.isfinite(zsK) & (fK >= 0)
for reg in REG:
    lm = SPEC & inreg(fL, reg); dzl = (zl[lm] - zsl[lm]) / (1 + zsl[lm])
    nm = poolspec & inreg(fK, reg); dzn = (zp_[nm] - zsK[nm]) / (1 + zsK[nm])
    S0[(reg, "pz_lens")] = pz(dzl); S0[(reg, "pz_nb")] = pz(dzn)
    P(f"  {reg:4s} photo-z  lenses bias {S0[(reg, 'pz_lens')][0]:+.4f} scatter {S0[(reg, 'pz_lens')][1]:.4f} outl {S0[(reg, 'pz_lens')][2]:.4f} (N {len(dzl):,}) | "
      f"neighbours bias {S0[(reg, 'pz_nb')][0]:+.4f} scatter {S0[(reg, 'pz_nb')][1]:.4f} outl {S0[(reg, 'pz_nb')][2]:.4f} (N {len(dzn):,})")
RB = [(-1, 17), (17, 18), (18, 19), (19, 19.5), (19.5, 19.8), (19.8, 20)]
for reg in ("N", "S") + tuple(FN):
    pm = pool & inreg(fK, reg)
    P(f"  {reg:4s} spec completeness of pool by r: " + ", ".join(f"<{b:.1f}: {np.mean(np.isfinite(zsK[pm & (r_ >= a) & (r_ < b)])):.3f}" for a, b in RB))
    S0[(reg, "compl")] = [float(np.mean(np.isfinite(zsK[pm & (r_ >= a) & (r_ < b)]))) for a, b in RB]
# G09 cross-check G3C vs GKV
g3c9 = np.isfinite(zsK) & (fK == 0); gk9 = np.isfinite(gkv9z) & (fK == 0)
P("  G09 G3C vs GKV (KiDS-matched): " + ", ".join(f"r<{b:.1f}: G3C in GKV {np.mean(gk9[g3c9 & (r_ >= a) & (r_ < b)]):.3f}, GKV in G3C {np.mean(g3c9[gk9 & (r_ >= a) & (r_ < b)]):.3f}" for a, b in RB))
both = g3c9 & gk9; dzg = gkv9z[both] - zsK[both]
P(f"  G09 both: {int(both.sum()):,}; median dz (GKV - G3C) {np.median(dzg):+.5f}; |dz| > 0.01: {np.mean(np.abs(dzg) > 0.01):.4f}")
S0["g09xc"] = (float(np.median(dzg)), float(np.mean(np.abs(dzg) > 0.01)))

# trees for pair scans
ipool = np.where(pool)[0]; xP = unitvec(ra_[ipool], dec_[ipool]); treeP = cKDTree(xP); chiPp = DCp(zp_[ipool]); lMP = lM_[ipool]
isp = np.where(poolspec)[0]; xS = unitvec(ra_[isp], dec_[isp]); treeS = cKDTree(xS); chiS = DCs(zsK[isp]); lMS = lM_[isp]; rS = r_[isp]
xL = unitvec(ra_l, dec_l); chisl = np.where(np.isfinite(zsl), DCs(np.nan_to_num(zsl)), np.nan); DAs = chisl / (1 + np.nan_to_num(zsl))
IS = np.where(SPEC)[0]; nS = len(IS)
def scan(tree, Xc, lens_idx, chord, rmax=None):
    lists = tree.query_ball_point(Xc, r=chord)
    c = np.fromiter((len(x) for x in lists), np.int64, len(lists)); tot = int(c.sum())
    li = np.repeat(np.arange(len(c)), c); j = np.fromiter((jj for x in lists for jj in x), np.int64, tot)
    return li, j
# photo hosts of spec lenses (SLS2 rule, photo distances) and pair purity
chordP = 2 * np.sin(RH[IS] / DAl[IS] / 2)
li, j = scan(treeP, xL[IS], IS, chordP)
gpool = ipool[j]; m = (gpool != catl[IS][li]) & (lMP[j] >= lMs[IS][li] + 0.3) & (np.abs(chiPp[j] - chil[IS][li]) < 230)
li, gpool = li[m], gpool[m]
photo_h = np.bincount(li, minlength=nS) > 0
check("photo hosts on spec lenses = hostscan flags", np.array_equal(photo_h, ~hfP[IS]), f"{int((photo_h != ~hfP[IS]).sum())} differ")
hz = zsK[gpool]; hasz = np.isfinite(hz); dch = np.abs(DCs(np.nan_to_num(hz)) - chisl[IS][li])
for reg in ("N", "S") + tuple(FN):
    for tn, t in (("early", 1), ("late", 0)):
        mm = hasz & inreg(fL[IS][li], reg) & (typ[IS][li] == t)
        S0[(reg, tn, "purity")] = [float(np.mean(dch[mm] < W)) for W in (8, 15, 30)] + [int(mm.sum()), float(np.mean(hasz[inreg(fL[IS][li], reg) & (typ[IS][li] == t)]))]
        P(f"  {reg:4s} {tn:5s} photo-host pairs with both z: {int(mm.sum()):,} (host spec fraction {S0[(reg, tn, 'purity')][4]:.3f}); "
          f"purity |dchi| < 8 / 15 / 30: " + " / ".join(f"{x:.3f}" for x in S0[(reg, tn, 'purity')][:3]))
# spec sorting
chordS = 2 * np.sin(RH[IS] / np.where(DAs[IS] > 0, DAs[IS], DAl[IS]) / 2)
li, j = scan(treeS, xL[IS], IS, chordS)
gs = isp[j]; m = (gs != catl[IS][li]) & (lMS[j] >= lMs[IS][li] + 0.3)
li, j, gs = li[m], j[m], gs[m]; dchs = np.abs(chiS[j] - chisl[IS][li])
SPH = {W: np.bincount(li[dchs < W], minlength=nS) > 0 for W in (8, 15, 30)}
SPH19 = np.bincount(li[(dchs < 15) & (rS[j] < 19.0)], minlength=nS) > 0
for reg in ("N", "S") + tuple(FN):
    for tn, t in (("early", 1), ("late", 0)):
        mm = inreg(fL[IS], reg) & (typ[IS] == t)
        row = []
        for W in (8, 15, 30):
            pH = np.mean(SPH[W][mm & photo_h]); cF = np.mean(SPH[W][mm & ~photo_h]); row += [pH, cF]
        pH19 = np.mean(SPH19[mm & photo_h]); cF19 = np.mean(SPH19[mm & ~photo_h])
        S0[(reg, tn, "sort")] = [float(x) for x in row] + [int((mm & photo_h).sum()), int((mm & ~photo_h).sum()), float(pH19), float(cF19)]
        P(f"  {reg:4s} {tn:5s} photo-hosted {int((mm & photo_h).sum()):,}, photo-free {int((mm & ~photo_h).sum()):,}: p_H / c_F at W 8: {row[0]:.3f}/{row[1]:.3f}, "
          f"15: {row[2]:.3f}/{row[3]:.3f}, 30: {row[4]:.3f}/{row[5]:.3f}; hosts r < 19.0 (W 15): {pH19:.3f}/{cF19:.3f}")
def binsig(p, n): return math.sqrt(max(p * (1 - p), 1e-12) / max(n, 1))
e = {r: S0[(r, "early", "sort")] for r in ("N", "S")}
dc = e["N"][3] - e["S"][3]; dcs = math.hypot(binsig(e["N"][3], e["N"][7]), binsig(e["S"][3], e["S"][7]))
dp = e["N"][2] - e["S"][2]; dps = math.hypot(binsig(e["N"][2], e["N"][6]), binsig(e["S"][2], e["S"][6]))
explains = dc > 0 and dp < 0 and dc > 3 * dcs and -dp > 3 * dps and dc >= 0.10 and -dp >= 0.10
P(f"  LINE (early, W 15): c_F(N) - c_F(S) {dc:+.3f} +- {dcs:.3f}; p_H(N) - p_H(S) {dp:+.3f} +- {dps:.3f} -> "
  f"{'EXPLAINS' if explains else 'DOES NOT EXPLAIN'} by the frozen line")
RES["stage0"] = {"|".join(map(str, k)) if isinstance(k, tuple) else k: v for k, v in S0.items()}
RES["stage0_line"] = dict(dc=dc, dcs=dcs, dp=dp, dps=dps, explains=explains)

# ------------------------------------------------------------------ in-field stacks (scaled covariance, strip jackknife)
class SStack:
    def __init__(self, mask, WGx=None):
        WGx = WG if WGx is None else WGx
        t = int(np.bincount(typ[mask]).argmax()) if mask.any() else 0
        self.mask = mask; self.st = strip[mask]; self.ww = WW[mask][:, COLS]
        bc = lambda a: np.stack([np.bincount(self.st, weights=a[:, k], minlength=48) for k in range(a.shape[1])], 1)
        self.bc = bc; self.Sw = bc(self.ww); self.tw = self.Sw.sum(0)
        Sg = bc(WGx[mask][:, COLS]); tg = Sg.sum(0); self.D = 4 * G * tg / self.tw
        self.present = np.where(self.Sw.sum(1) > 0)[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            self.Dl = 4 * G * (tg - Sg) / (self.tw - self.Sw)
        sc = np.sqrt(np.outer(WFULL[t], WFULL[t]) / np.outer(self.tw, self.tw))
        self.C = CFULL[t] * sc; self.Ci = np.linalg.inv(self.C) * HART; self.N = int(mask.sum())
    def model(self, cell):
        Sm = self.bc(self.ww * cell[self.mask][:, COLS]); tm = Sm.sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return tm / self.tw, (tm - Sm) / (self.tw - self.Sw)
    def fit(self, cell):
        M, Ml = self.model(cell); Ci = self.Ci; A = float(M @ Ci @ self.D / (M @ Ci @ M)); r = self.D - A * M
        pr = self.present
        Al = np.full(48, np.nan)
        Al[pr] = np.einsum("pk,kj,pj->p", Ml[pr], Ci, self.Dl[pr]) / np.einsum("pk,kj,pj->p", Ml[pr], Ci, Ml[pr])
        san = float(1 / math.sqrt(M @ Ci @ M)); sjk = jks(Al[pr]) if len(pr) > 2 else np.inf
        return dict(A=A, s=max(san, sjk) * SIGF, san=san, sjk=sjk, chi2=float(r @ Ci @ r), Al=Al, M=M, N=self.N)
    def chi2_fixed(self, cell, A):
        M, _ = self.model(cell); r = self.D - A * M; return float(r @ self.Ci @ r)
def pval(c2, dof): return float(CH2.sf(c2 / SIGF ** 2, dof))

# ------------------------------------------------------------------ STAGE 1
P(f"\n== STAGE 1: RE-SORT AND RE-STACK (lens-only L)  {T()}")
photo_hosted = np.zeros(NL, bool); photo_hosted[IS] = photo_h
spec_hosted = {W: np.zeros(NL, bool) for W in (8, 15, 30)}
for W in (8, 15, 30): spec_hosted[W][IS] = SPH[W]
S1 = {}
for f in FOOT:
    for srt, H in (("photo", photo_hosted), ("spec15", spec_hosted[15]), ("spec8", spec_hosted[8]), ("spec30", spec_hosted[30])):
        for reg in ("G09", "G12", "G15", "G23", "N", "S", "all"):
            for tn, t in (("early", 1), ("late", 0)):
                for cls, cm in (("hosted", H), ("free", ~H)):
                    m = SPEC & inreg(fL, reg) & (typ == t) & cm
                    if m.sum() < 30: continue
                    r = SStack(m).fit(LAWALL[f]); S1[(f, srt, reg, tn, cls)] = (r["A"], r["s"], r["chi2"], r["N"])
        if f == "canonical" or srt in ("photo", "spec15"):
            for tn in ("early", "late"):
                P(f"  {f} {srt:6s} {tn:5s} " + " | ".join(
                    f"{reg} H {S1[(f, srt, reg, tn, 'hosted')][0]:.2f}+-{S1[(f, srt, reg, tn, 'hosted')][1]:.2f} ({S1[(f, srt, reg, tn, 'hosted')][3]}) "
                    f"F {S1[(f, srt, reg, tn, 'free')][0]:.2f}+-{S1[(f, srt, reg, tn, 'free')][1]:.2f} ({S1[(f, srt, reg, tn, 'free')][3]})"
                    for reg in ("G09", "G12", "G15", "G23", "N", "S", "all") if (f, srt, reg, tn, "hosted") in S1 and (f, srt, reg, tn, "free") in S1))
VER = {}
for f in FOOT:
    def nsd(srt, cls, tn="early"):
        a, b = S1[(f, srt, "N", tn, cls)], S1[(f, srt, "S", tn, cls)]; return a[0] - b[0], math.hypot(a[1], b[1])
    hb, fb = nsd("photo", "hosted"), nsd("photo", "free")
    pre = (hb[0] * fb[0] < 0) and abs(hb[0]) >= 2 * hb[1] and abs(fb[0]) >= 2 * fb[1]
    ha, fa = nsd("spec15", "hosted"), nsd("spec15", "free")
    meet = [abs(a[0]) < 2 * a[1] and abs(a[0]) <= 0.5 * abs(b[0]) for a, b in ((ha, hb), (fa, fb))]
    w = "NO POWER" if not pre else ("SORTING ARTEFACT CONFIRMED" if all(meet) else "PARTLY" if any(meet) else "NOT CONFIRMED")
    VER[(f, "sorting")] = w
    P(f"  {f}: early N - S, photo sorting: hosted {hb[0]:+.3f} +- {hb[1]:.3f}, free {fb[0]:+.3f} +- {fb[1]:.3f} (pattern {'present' if pre else 'ABSENT'}); "
      f"spec sorting W15: hosted {ha[0]:+.3f} +- {ha[1]:.3f}, free {fa[0]:+.3f} +- {fa[1]:.3f} -> {w}")
    for srt in ("spec8", "spec30"):
        a1, a2 = nsd(srt, "hosted"), nsd(srt, "free")
        P(f"     bracket {srt}: hosted {a1[0]:+.3f} +- {a1[1]:.3f}, free {a2[0]:+.3f} +- {a2[1]:.3f}")
    for tn in ("late",):
        P(f"     late (reported): photo hosted {nsd('photo', 'hosted', 'late')[0]:+.3f} +- {nsd('photo', 'hosted', 'late')[1]:.3f}, free {nsd('photo', 'free', 'late')[0]:+.3f} +- {nsd('photo', 'free', 'late')[1]:.3f}; "
          f"spec hosted {nsd('spec15', 'hosted', 'late')[0]:+.3f} +- {nsd('spec15', 'hosted', 'late')[1]:.3f}, free {nsd('spec15', 'free', 'late')[0]:+.3f} +- {nsd('spec15', 'free', 'late')[1]:.3f}")
RES["stage1"] = {"|".join(k): v for k, v in S1.items()}

# ------------------------------------------------------------------ STAGE 2: offset tables (SLS2 code), neighbour terms
P(f"\n== STAGE 2: s WITH 3D NEIGHBOURS  {T()}")
def Munit(x): return (1 + np.sqrt(1 + 4 * x * x)) / 2
def proj_cyl(rgrid, Mr, rho):
    lr = np.log(rgrid); dM = np.gradient(Mr, lr); out = np.empty(len(rho))
    for i, p in enumerate(rho):
        m = rgrid > p
        rr = np.concatenate([[p], rgrid[m]]); dd = np.concatenate([[np.interp(np.log(p), lr, dM)], dM[m]])
        out[i] = np.interp(np.log(p), lr, Mr) + np.trapz(dd * (1 - np.sqrt(np.maximum(0, 1 - (p / rr) ** 2))), np.log(rr))
    return out
XX = np.logspace(-5, 8, 5200); Xq = np.logspace(-4, 6.5, 1500)
mu_unit = proj_cyl(XX, Munit(XX), Xq); hX = mu_unit - 1.0; dhX = np.gradient(hX, Xq)
UG, WUG = np.polynomial.legendre.leggauss(96)
def h_of(X): return np.where(X < Xq[0], hX[0] * (X / Xq[0]) ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(hX))))
def hp_of(X): return np.where(X < Xq[0], 2 * hX[0] * X / Xq[0] ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(dhX))))
def mu_halo(rho_hat, s_hat):
    lo = np.abs(rho_hat - s_hat); hi = rho_hat + s_hat
    X = lo[:, None] + (hi - lo)[:, None] * (UG[None, :] + 1) / 2
    a = (X ** 2 + s_hat[:, None] ** 2 - rho_hat[:, None] ** 2) / (2 * X * s_hat[:, None])
    fr = np.arccos(np.clip(a, -1, 1)) / math.pi
    return np.where(rho_hat > s_hat, h_of(lo), 0.0) + ((hi - lo) / 2) * (fr * hp_of(X) * WUG[None, :]).sum(1)
GU = np.linspace(-14.0, 18.0, 4097); DGU = GU[1] - GU[0]
GS = np.linspace(math.log(1e-4), math.log(1e6), 2400); DGS = GS[1] - GS[0]
MUH = np.zeros((len(GU), len(GS)))
for k0 in range(0, len(GU), 64):
    uu, ss = np.meshgrid(GU[k0:k0 + 64], GS, indexing="ij")
    MUH[k0:k0 + 64] = mu_halo(np.exp(uu + ss).ravel(), np.exp(ss).ravel()).reshape(uu.shape)
del uu, ss
P(f"  offset table done {T()}")
def interp2(Tb, x, y):
    fx = (x - y - GU[0]) / DGU; ix = np.clip(np.floor(fx).astype(np.int64), 0, Tb.shape[0] - 2); tx = np.clip(fx - ix, 0, 1)
    fy = (y - GS[0]) / DGS; iy = np.clip(np.floor(fy).astype(np.int64), 0, Tb.shape[1] - 2); ty = np.clip(fy - iy, 0, 1)
    return (Tb[ix, iy] * (1 - tx) * (1 - ty) + Tb[ix + 1, iy] * tx * (1 - ty) + Tb[ix, iy + 1] * (1 - tx) * ty + Tb[ix + 1, iy + 1] * tx * ty)
RE = np.minimum(np.sqrt(G * Mg[IS][:, None] / EDGES[None, :]), 3 * Mpc); LRE = np.log(RE)
R1 = RE[:, 1:]; R2 = RE[:, :-1]; OKB = R2 > R1; AREA = math.pi * (R2 ** 2 - R1 ** 2)
UG6, WG6 = np.polynomial.legendre.leggauss(6)
LNODE = LRE[:, 1:, None] + (LRE[:, :-1] - LRE[:, 1:])[:, :, None] * (UG6[None, None, :] + 1) / 2
def pair_cells(li, Mj, s, a0):
    lrM = 0.5 * np.log(G * Mj / a0); ys = np.log(s) - lrM
    mue = interp2(MUH, LRE[li] - lrM[:, None], ys[:, None] * np.ones((1, 16)))
    mun = interp2(MUH, LNODE[li] - lrM[:, None, None], ys[:, None, None] * np.ones((1, 15, 6)))
    v = mue[:, 1:] - mue[:, :-1] + 2 * 0.5 * (LRE[li][:, :-1] - LRE[li][:, 1:]) * (mun * WG6).sum(-1)
    lr = LRE[li] - np.log(s)[:, None]; mp = (lr > 0).astype(float); Qp = np.maximum(lr, 0)
    v = v + mp[:, 1:] - mp[:, :-1] + 2 * (Qp[:, :-1] - Qp[:, 1:])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(OKB[li], 4 * G * Mj[:, None] * v / AREA[li], 0.0)
# KA1
rng = np.random.default_rng(11); errs = []
for _ in range(600):
    i = rng.integers(nS); Mj = 10 ** rng.uniform(8.5, 11.5) * Msun; sv = 10 ** rng.uniform(math.log10(5), math.log10(RH[IS][i] * 1e3)) * kpc
    tab = pair_cells(np.array([i]), np.array([Mj]), np.array([sv]), A0["canonical"])[0]
    rM = math.sqrt(G * Mj / A0["canonical"]); rho = np.exp(np.linspace(math.log(5 * kpc), math.log(3.1 * Mpc), 3000))
    mu = Mj * mu_halo(rho / rM, np.full(len(rho), sv / rM)); Ic = np.concatenate([[0], np.cumsum(0.5 * (mu[1:] + mu[:-1]) * np.diff(np.log(rho)))])
    L1, L2 = np.log(R1[i]), np.log(R2[i])
    m1 = np.interp(L1, np.log(rho), mu) + Mj * (R1[i] > sv); m2 = np.interp(L2, np.log(rho), mu) + Mj * (R2[i] > sv)
    i1 = np.interp(L1, np.log(rho), Ic) + Mj * np.maximum(np.log(R1[i] / sv), 0); i2 = np.interp(L2, np.log(rho), Ic) + Mj * np.maximum(np.log(R2[i] / sv), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(OKB[i], 4 * G * (m1 - m2 + 2 * (i2 - i1)) / AREA[i], 0)
    errs.append(np.max(np.abs(tab - d)) / max(np.max(np.abs(d)), 1e-30))
check("KA1 table vs direct", np.median(errs) < 1e-3 and np.percentile(errs, 99) < 1e-2, f"median {np.median(errs):.1e}, 99th {np.percentile(errs, 99):.1e}")

# partners: spec lenses of the same type and field; spec background |dchi_s| > 100, photo background |dchi_p| > 500
rgp = np.random.default_rng(20261120); partS = np.zeros((2, nS), np.int64); partP = np.zeros((2, nS), np.int64)
for k in range(4):
    for t in (0, 1):
        it = np.where((fL[IS] == k) & (typ[IS] == t))[0]
        if len(it) == 0: continue
        for arr, chi_, lim in ((partS, chisl[IS], 100.0), (partP, chil[IS], 500.0)):
            for d in range(2):
                cand = it[rgp.integers(len(it), size=len(it))]; bad = np.abs(chi_[cand] - chi_[it]) <= lim; tries = 0
                while bad.any() and tries < 200:
                    cand[bad] = it[rgp.integers(len(it), size=int(bad.sum()))]; bad = np.abs(chi_[cand] - chi_[it]) <= lim; tries += 1
                arr[d, it] = cand
DAsS = np.where(DAs[IS] > 0, DAs[IS], DAl[IS]); xLS = xL[IS]; chisS = chisl[IS]; chipS = chil[IS]; catS = catl[IS]
VARS = [(f, W, mass) for f in FOOT for W in (8.0, 15.0, 30.0) for mass in ("kids",)] + [(f, 15.0, "gkv") for f in FOOT]
ACC = {v: np.zeros((nS, NB)) for v in VARS}; ACCK = {f: np.zeros((nS, NB)) for f in FOOT}
RHO = np.logspace(np.log10(2.0), np.log10(3000.0), 90) * kpc; LRH = np.log(RHO); SE = np.concatenate([[0.0], RHO])
hS = spec_hosted[15][IS].astype(int)
gkey = ((((typ[IS] * 2 + hS) * 4 + fL[IS]) * 11 + np.clip(np.floor((lMb[IS] - 9.0) / 0.2).astype(int), 0, 10)) * 4
        + np.clip(np.floor((zsl[IS] - 0.1) / 0.1).astype(int), 0, 3))
NG = 2 * 2 * 4 * 11 * 4; Ng = np.bincount(gkey, minlength=NG)
HPT = {W: np.zeros((NG, len(RHO))) for W in (8.0, 15.0, 30.0, "K")}
MbS = mgal_of(lMS) * Msun; gkvS = gkvM[isp]; MbSg = np.where(np.isfinite(gkvS), mgal_of(np.nan_to_num(gkvS, nan=9.0)) * Msun, MbS)
nospec = pool & ~np.isfinite(zsK)
ipn = np.where(nospec)[0]; treeNS = cKDTree(unitvec(ra_[ipn], dec_[ipn])); chiNS = DCp(zp_[ipn]) if len(ipn) else None
chiNS = np.interp(zp_[ipn], np.linspace(0, zp_[ipool].max(), 2048), DCp(np.linspace(0, zp_[ipool].max(), 2048)))
MbNS = mgal_of(lM_[ipn]) * Msun
CH = 400
for sname, pos_idx, wsign in (("real", None, 1.0), ("bg1", 0, -0.5), ("bg2", 1, -0.5)):
    for i0 in range(0, nS, CH):
        i1 = min(i0 + CH, nS); rows = np.arange(i0, i1)
        # spec neighbours
        Xc = xLS[rows] if pos_idx is None else xLS[partS[pos_idx, rows]]
        li, j = scan(treeS, Xc, None, 2 * np.sin(RH[IS][rows] / DAsS[rows] / 2)); li = li + i0
        keep = isp[j] != catS[li] if pos_idx is None else np.ones(len(j), bool)
        li, j = li[keep], j[keep]
        dc = np.abs(chiS[j] - chisS[li])
        sv = 2 * np.arcsin(np.minimum(np.linalg.norm(xS[j] - Xc[li - i0], axis=1) / 2, 1.0)) * DAsS[li] * Mpc
        for v in VARS:
            f, W, mass = v; m = dc < W
            c = pair_cells(li[m], (MbS if mass == "kids" else MbSg)[j[m]], sv[m], A0[f]) * wsign
            for kk in range(NB): ACC[v][:, kk] += np.bincount(li[m], weights=c[:, kk], minlength=nS)
        for W in (8.0, 15.0, 30.0):
            m = dc < W; sb = np.clip(np.searchsorted(SE, sv[m], side="right") - 1, 0, len(RHO) - 1)
            HPT[W] += wsign * np.bincount(gkey[li[m]] * len(RHO) + sb, weights=MbS[j[m]], minlength=NG * len(RHO)).reshape(NG, len(RHO))
        # photo-only neighbours (bracket K)
        Xc = xLS[rows] if pos_idx is None else xLS[partP[pos_idx, rows]]
        li, j = scan(treeNS, Xc, None, 2 * np.sin(RH[IS][rows] / DAl[IS][rows] / 2)); li = li + i0
        keep = ipn[j] != catS[li]; li, j = li[keep], j[keep]
        m = np.abs(chiNS[j] - chipS[li]) < 230; li, j = li[m], j[m]
        sv = 2 * np.arcsin(np.minimum(np.linalg.norm(unitvec(ra_[ipn[j]], dec_[ipn[j]]) - Xc[li - i0], axis=1) / 2, 1.0)) * DAl[IS][li] * Mpc
        for f in FOOT:
            c = pair_cells(li, MbNS[j], sv, A0[f]) * wsign
            for kk in range(NB): ACCK[f][:, kk] += np.bincount(li, weights=c[:, kk], minlength=nS)
        sb = np.clip(np.searchsorted(SE, sv, side="right") - 1, 0, len(RHO) - 1)
        HPT["K"] += wsign * np.bincount(gkey[li] * len(RHO) + sb, weights=MbNS[j], minlength=NG * len(RHO)).reshape(NG, len(RHO))
    P(f"  neighbour sums {sname} {T()}")
# bracket (b) per group
RR = np.logspace(np.log10(1e-2 * kpc), np.log10(1e7 * kpc), 3000)
def law_dyn(Mb_r, a0):
    gN_ = G * Mb_r / RR ** 2; ag = np.abs(gN_); return np.sign(gN_) * (ag + np.sqrt(ag * ag + 4 * ag * a0)) / 2 * RR ** 2 / G
RHOF = np.exp(np.linspace(LRH[0], LRH[-1], 16 * (len(RHO) - 1) + 1)); LRF = np.log(RHOF)
def cells_from_mu(mu, which):
    mu = CubicSpline(LRH, mu, axis=1)(LRF)
    Icum = np.concatenate([np.zeros((mu.shape[0], 1)), np.cumsum(0.5 * (mu[:, 1:] + mu[:, :-1]) * np.diff(LRF)[None, :], 1)], 1)
    out = np.zeros((nS, NB))
    for g in np.unique(which):
        ii = np.where(which == g)[0]
        a1, a2 = np.log(np.clip(R1[ii], RHO[0], RHO[-1])), np.log(np.clip(R2[ii], RHO[0], RHO[-1]))
        m1, m2 = np.interp(a1, LRF, mu[g]), np.interp(a2, LRF, mu[g]); i1, i2 = np.interp(a1, LRF, Icum[g]), np.interp(a2, LRF, Icum[g])
        with np.errstate(divide="ignore", invalid="ignore"):
            out[ii] = np.where(OKB[ii], 4 * G * (m1 - m2 + 2 * (i2 - i1)) / AREA[ii], 0.0)
    return out
Mmed = np.array([np.median(Mg[IS][gkey == g]) if Ng[g] else 0 for g in range(NG)])
BC = {}
for f in FOOT:
    lone = {}
    for W in (8.0, 15.0, 30.0, "K"):
        pt = np.cumsum(HPT[W] + (HPT[15.0] if W == "K" else 0), 1) / np.maximum(Ng, 1)[:, None]
        mub = np.zeros((NG, len(RHO)))
        for g in np.where(Ng > 0)[0]:
            Mnb = 0.544 * np.interp(np.log(RR), LRH, pt[g]); Mnb[RR < RHO[0]] *= (RR[RR < RHO[0]] / RHO[0]) ** 2
            if g not in lone: lone[g] = proj_cyl(RR, law_dyn(np.full(len(RR), Mmed[g]), A0[f]), RHO)
            mub[g] = proj_cyl(RR, law_dyn(Mmed[g] + Mnb, A0[f]), RHO) - lone[g]
        BC[(f, W)] = cells_from_mu(mub, gkey)
P(f"  bracket (b) done {T()}")

# expand per-spec-lens arrays to full-length (NL) cells for the stacks
def full(arr):
    out = np.zeros((NL, NB)); out[IS] = arr; return out
def models(f, W=15.0, mass="kids", K=False, acc=None):
    a = ACC[(f, W, mass)] if acc is None else acc
    if K: a = a + ACCK[f]
    b = BC[(f, "K" if K else W)]
    L = LAWALL[f]; A_ = full(a); B_ = full(b)
    return dict(L=L, G=L + A_, T=L + B_ - 0.20 * (A_ - B_), a=A_, b=B_)
SH = spec_hosted[15]
def sfit(st, mod, Aref, Aref_l):
    m0, m0l = st.model(mod["L"] + mod["b"]); dm, dml = st.model(mod["a"] - mod["b"]); Ci = st.Ci
    s = float(dm @ Ci @ (st.D - Aref * m0) / (Aref * dm @ Ci @ dm)); pr = st.present
    sl = np.einsum("pk,kj,pj->p", dml[pr], Ci, st.Dl[pr] - Aref_l[pr][:, None] * m0l[pr]) / (Aref_l[pr] * np.einsum("pk,kj,pj->p", dml[pr], Ci, dml[pr]))
    sjk = jks(sl[np.isfinite(sl)]) if np.isfinite(sl).sum() > 2 else np.inf
    san = float(1 / math.sqrt(Aref ** 2 * dm @ Ci @ dm))
    return s, max(san, sjk) * SIGF
def stage2(f, label, verbose=True, **kw):
    mod = models(f, **kw); out = {}
    for reg in ("G09", "G12", "G15", "G23", "N", "S", "all"):
        sv, sw = [], []
        for tn, t in (("late", 0), ("early", 1)):
            hf = SStack(SPEC & inreg(fL, reg) & (typ == t) & ~SH); ho = SStack(SPEC & inreg(fL, reg) & (typ == t) & SH)
            ref = {X: hf.fit(mod[X]) for X in ("L", "G", "T")}; res = {X: ho.fit(mod[X]) for X in ("L", "G", "T")}
            s, ss = sfit(ho, mod, ref["G"]["A"], ref["G"]["Al"])
            cf = {X: ho.chi2_fixed(mod[X], ref[X]["A"]) for X in ("L", "G", "T")}
            out[(reg, tn)] = dict(N=ho.N, Nref=hf.N, A={X: (res[X]["A"], res[X]["s"], res[X]["chi2"]) for X in res},
                                  ref={X: (ref[X]["A"], ref[X]["s"]) for X in ref}, s=(s, ss), chi2fix=cf)
            sv.append(s); sw.append(1 / ss ** 2)
            if verbose:
                P(f"  [{label}] {f} {reg:4s} {tn:5s} hosted N {ho.N:5d} (ref {hf.N:5d}): " +
                  "  ".join(f"A_{X} {res[X]['A']:.2f}+-{res[X]['s']:.2f} c2 {res[X]['chi2']:.0f}" for X in ("L", "G", "T")) +
                  f" | s {s:+.2f}+-{ss:.2f} | chi2 fix L {cf['L']:.1f} G {cf['G']:.1f} T {cf['T']:.1f}")
        sw = np.array(sw); sm = float((sw * np.array(sv)).sum() / sw.sum()); sms = float(1 / math.sqrt(sw.sum()))
        out[(reg, "s")] = (sm, sms)
        if verbose:
            P(f"  [{label}] {f} {reg:4s} weighted-mean s {sm:+.3f} +- {sms:.3f} (vs 1 {(sm - 1) / sms:+.2f}, vs -0.2 {(sm + 0.2) / sms:+.2f}, vs 0 {sm / sms:+.2f} sigma)")
    return out
# POWER GATE: noise plant on the all region
P(f"\n  POWER GATE  {T()}")
GATE = {}
for f in FOOT:
    mod = models(f); rg = np.random.default_rng(77); draws = []
    sts = {}
    for t in (0, 1):
        hf = SStack(SPEC & (typ == t) & ~SH); ho = SStack(SPEC & (typ == t) & SH)
        mG_hf, _ = hf.model(mod["G"]); m0, _ = ho.model(mod["L"] + mod["b"]); dm, _ = ho.model(mod["a"] - mod["b"])
        Aref = hf.fit(mod["G"])["A"]; mp = m0 + 0.5 * dm
        sts[t] = (hf, ho, mG_hf, m0, dm, Aref, mp)
    for _ in range(300):
        sv, sw = [], []
        for t in (0, 1):
            hf, ho, mG_hf, m0, dm, Aref, mp = sts[t]
            Dh = Aref * mG_hf + rg.multivariate_normal(np.zeros(14), hf.C * SIGF ** 2)
            Ar = float(mG_hf @ hf.Ci @ Dh / (mG_hf @ hf.Ci @ mG_hf))
            Do = Aref * mp + rg.multivariate_normal(np.zeros(14), ho.C * SIGF ** 2)
            s = float(dm @ ho.Ci @ (Do - Ar * m0) / (Ar * dm @ ho.Ci @ dm))
            sv.append(s); sw.append(Ar ** 2 * dm @ ho.Ci @ dm)
        sw = np.array(sw); draws.append(float((sw * np.array(sv)).sum() / sw.sum()))
    draws = np.array(draws); GATE[f] = (float(draws.mean()), float(draws.std()))
    P(f"  {f}: noise-plant weighted-mean s: mean {draws.mean():+.3f}, scatter {draws.std():.3f} (gate 0.5)")
POWER = {f: GATE[f][1] <= 0.5 for f in FOOT}
S2 = {}
P(f"\n  STAGE 2 TABLES  {T()}")
for f in FOOT:
    S2[(f, "primary")] = stage2(f, "D W15")
for f in FOOT:
    for lab, kw in (("K (photo-only kept)", dict(K=True)), ("W8", dict(W=8.0)), ("W30", dict(W=30.0)), ("GKV masses", dict(mass="gkv"))):
        o = stage2(f, lab, verbose=False, **kw); S2[(f, lab)] = o
        P(f"  [{lab}] {f}: weighted-mean s  " + "  ".join(f"{reg} {o[(reg, 's')][0]:+.2f}+-{o[(reg, 's')][1]:.2f}" for reg in ("N", "S", "all")))
    o = S2[(f, "primary")]
    P(f"  [D W15] {f} G09+G23 vs GKV masses (side row): " + "  ".join(f"{reg} {S2[(f, 'GKV masses')][(reg, 's')][0]:+.2f}" for reg in ("G09", "G23")))

# ------------------------------------------------------------------ mutations
P(f"\n== MUTATIONS  {T()}")
MKEY = (np.clip(np.floor((lMb - 9.0) / 0.2).astype(int), 0, 12) * 20 + np.clip(np.floor((zl - 0.1) / 0.05).astype(int), 0, 19)) * 12 + np.clip(np.floor((ur - 0.8) / 0.3).astype(int), 0, 11)
for f in FOOT:
    def delta(acc):
        mod = models(f, acc=acc); d = 0
        for t in (0, 1):
            hf = SStack(SPEC & (typ == t) & ~SH); ho = SStack(SPEC & (typ == t) & SH)
            d += ho.chi2_fixed(mod["G"], hf.fit(mod["G"])["A"]) - ho.chi2_fixed(mod["L"], hf.fit(mod["L"])["A"])
        return d
    real = delta(None); sw = []
    key = (typ[IS] * 10 ** 6 + MKEY[IS])
    for sd in range(10):
        rg = np.random.default_rng(500 + sd); perm = np.arange(nS); perm[np.argsort(key, kind="stable")] = np.lexsort((rg.random(nS), key))
        sw.append(delta(ACC[(f, 15.0, "kids")][perm]))
    sw = np.array(sw)
    if real < 0: check(f"MU-SWAP {f}", real < sw.min(), f"real {real:+.1f}, swaps {sw.min():+.1f} to {sw.max():+.1f}")
    else: P(f"  MU-SWAP {f}: NOT APPLICABLE (real {real:+.1f} >= 0); swaps {sw.min():+.1f} to {sw.max():+.1f}")
    RES[f"swap_{f}"] = dict(real=real, swaps=sw.tolist())
    mod = models(f)
    for tn, t in (("late", 0), ("early", 1)):
        hfm = SPEC & (typ == t) & ~SH; hom = SPEC & (typ == t) & SH
        hf = SStack(hfm); ref = hf.fit(mod["G"]); ho = SStack(hom); s0, _ = sfit(ho, mod, ref["A"], ref["Al"])
        base = mod["L"] + mod["b"] + s0 * (mod["a"] - mod["b"]); plant = mod["L"] + mod["b"] + 0.5 * (mod["a"] - mod["b"])
        WGq = WG.copy(); WGq[hom] = WG[hom] - WW[hom] * ref["A"] * base[hom] / (4 * G) + WW[hom] * ref["A"] * plant[hom] / (4 * G)
        sq, sqs = sfit(SStack(hom, WGx=WGq), mod, ref["A"], ref["Al"])
        check(f"MU-PLANT {f} {tn} (residual about the s fit)", abs(sq - 0.5) < 2 * sqs, f"{sq:+.4f} +- {sqs:.3f}")
    check(f"MU-PLANT {f} noise plant mean", abs(GATE[f][0] - 0.5) < 0.5 * GATE[f][1], f"{GATE[f][0]:+.3f} (scatter {GATE[f][1]:.3f})")

# ------------------------------------------------------------------ verdicts
P("\n== VERDICTS")
for f in FOOT:
    ok1 = all(v for k, v in CHK.items() if k.startswith(("KA0", "PHOTO", "photo hosts")))
    w1 = VER[(f, "sorting")] if ok1 else "NO VERDICT"
    ok2 = ok1 and all(v for k, v in CHK.items() if k.startswith(("KA1", "MU")) and (f in k or k.startswith("KA1")))
    sm, sms = S2[(f, "primary")][("all", "s")]
    if not ok2: w2 = "NO VERDICT"
    elif not POWER[f]: w2 = "NO POWER"
    elif abs(sm - 1) < 2 * sms and abs(sm + 0.2) > 3 * sms: w2 = "OBJECT BY OBJECT"
    elif abs(sm + 0.2) < 2 * sms and abs(sm - 1) > 3 * sms: w2 = "TOTAL FIELD"
    else: w2 = "NOT SEPARATED"
    P(f"  {f}: regional split: {w1};  s: {w2} (all {sm:+.3f} +- {sms:.3f}; gate scatter {GATE[f][1]:.3f})")
    RES[f"verdict_{f}"] = dict(sorting=w1, s=w2, s_all=(sm, sms), gate=GATE[f])
RES["stage2"] = {f"{k[0]}|{k[1]}": {"|".join(map(str, kk)): vv for kk, vv in v.items()} for k, v in S2.items()}
RES["checks"] = CHK
P(f"\nall checks pass: {all(CHK.values())}   {T()}")
json.dump(RES, open(os.path.join(HERE, "sls3.json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
open(os.path.join(HERE, "sls3.out"), "w").write("\n".join(OUT) + "\n")
