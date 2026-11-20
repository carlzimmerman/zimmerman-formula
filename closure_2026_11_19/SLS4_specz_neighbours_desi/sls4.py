#!/usr/bin/env python3
"""SLS4 (2026-11-20): measured-redshift neighbours over the northern KiDS strip (DESI DR1 + GAMA G3C). Criteria
FROZEN_CRITERIA.md (+ AMENDMENT_*.md). Run from this folder:  python3 -I sls4.py  -> sls4.out, sls4.json
Reads the staged KiDS lensing arrays, KiDS-bright + LePhare, DESI DR1 CSVs (hash-checked) and G3CGalv10, parsed as plain
numbers. Reuses SLS2 / SLS3 code (copied). No shear catalogue. kappa = 1/2 FITTED. Adopts nothing."""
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

BOX = {"B1": (128.5, 141.5, -4, 3), "B2": (155, 237.5, -4, 3)}; FN = list(BOX)
DESI = os.path.join(REPO, "_external_data", "sls4_desi_dr1_kidsn_2026_11_20")
# KA-HASH
sums = dict(reversed(l.split()) for l in open(os.path.join(DESI, "SHA256SUMS.txt")) if l.strip())
files = sorted(glob.glob(os.path.join(DESI, "desi_dr1_zpix_kidsn_ra*.csv")))
okh = len(files) == 39 and all(hashlib.sha256(open(p, "rb").read()).hexdigest() == sums.get(os.path.basename(p)) for p in files)
check("KA-HASH 39 DESI files match SHA256SUMS.txt", okh, f"{len(files)} files")
if not okh: sys.exit("hash mismatch")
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

# ------------------------------------------------------------------ redshifts: DESI and GAMA, matched to KiDS-bright (1 arcsec)
dra, ddec, dz = [], [], []
for p in files:
    a = np.loadtxt(p, delimiter=",", skiprows=1, usecols=(1, 2, 3)); dra.append(a[:, 0]); ddec.append(a[:, 1]); dz.append(a[:, 2])
dra, ddec, dz = np.concatenate(dra), np.concatenate(ddec), np.concatenate(dz)
gN = readcsv(os.path.join(EXT_N, "cfg519_work", "G3CGalv10.csv"), ["RA", "Dec", "Z"])
selG = (gN["Z"] > 0.002) & (gN["Z"] < 1) & (field_of(gN["RA"], gN["Dec"]) >= 0)
P(f"DESI rows {len(dz):,}; G3C rows in strip {int(selG.sum()):,}  {T()}")
inbox = np.where(fK >= 0)[0]; treeB = cKDTree(unitvec(ra_[inbox], dec_[inbox])); TOL = 2 * math.sin(math.radians(1 / 3600) / 2)
def match_to(ra, dec, z):
    d, j = treeB.query(unitvec(ra, dec), distance_upper_bound=TOL); ok = np.isfinite(d)
    out = np.full(NK, np.nan); o = np.where(ok)[0]; o = o[np.argsort(-d[o])]          # nearest written last
    out[inbox[j[o]]] = z[o]; return out, int(ok.sum())
zD, nD = match_to(dra, ddec, dz); zGm, nG = match_to(gN["RA"][selG], gN["Dec"][selG], gN["Z"][selG])
del dra, ddec, dz
both = np.isfinite(zD) & np.isfinite(zGm); dd = (zD[both] - zGm[both]) / (1 + zGm[both])
cat3 = np.abs(dd) > 0.003
zsK = np.where(np.isfinite(zGm), zGm, zD); bad = np.zeros(NK, bool); bad[np.where(both)[0][cat3]] = True; zsK[bad] = np.nan
src = np.where(np.isfinite(zGm) & ~bad, 1, np.where(np.isfinite(zD) & ~bad, 2, 0))       # 1 GAMA, 2 DESI only
P(f"  matched to KiDS: DESI {nD:,}, GAMA {nG:,}; both {int(both.sum()):,}: median dz/(1+z) {np.median(dd):+.5f}, "
  f"scatter {1.4826 * np.median(np.abs(dd - np.median(dd))):.5f}, > 0.003: {np.mean(cat3):.4f}, > 0.01: {np.mean(np.abs(dd) > 0.01):.4f}")
RES["merge"] = dict(nD=nD, nG=nG, both=int(both.sum()), med=float(np.median(dd)), scat=float(1.4826 * np.median(np.abs(dd - np.median(dd)))),
                    cat3=float(np.mean(cat3)), cat10=float(np.mean(np.abs(dd) > 0.01)))

# ------------------------------------------------------------------ PHOTO NULL a, law cells, full covariances
fL = field_of(ra_l, dec_l)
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
class SStack:
    def __init__(self, mask, WGx=None, w=None):
        WGx = WG if WGx is None else WGx; w = np.ones(NL) if w is None else w
        t = int(np.bincount(typ[mask]).argmax()) if mask.any() else 0
        self.mask = mask; self.st = strip[mask]; self.ww = (w[:, None] * WW)[mask][:, COLS]
        bc = lambda a: np.stack([np.bincount(self.st, weights=a[:, k], minlength=NSTRIP) for k in range(a.shape[1])], 1)
        self.bc = bc; self.Sw = bc(self.ww); self.tw = self.Sw.sum(0)
        Sg = bc((w[:, None] * WGx)[mask][:, COLS]); tg = Sg.sum(0); self.D = 4 * G * tg / self.tw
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
        pr = self.present; Al = np.full(NSTRIP, np.nan)
        Al[pr] = np.einsum("pk,kj,pj->p", Ml[pr], Ci, self.Dl[pr]) / np.einsum("pk,kj,pj->p", Ml[pr], Ci, Ml[pr])
        san = float(1 / math.sqrt(M @ Ci @ M)); sjk = jks(Al[pr]) if len(pr) > 2 else np.inf
        return dict(A=A, s=max(san, sjk) * SIGF, chi2=float(r @ Ci @ r), Al=Al, M=M, N=self.N)
    def chi2_fixed(self, cell, A):
        M, _ = self.model(cell); r = self.D - A * M; return float(r @ self.Ci @ r)
def pval(c2, dof): return float(CH2.sf(c2 / SIGF ** 2, dof))
P("\n== PHOTO NULL a (all KiDS-N W10, SLS2 statistic, canonical)")
okn = True
for cls, cm, ld in (("hosted", ~hfP, 1.569), ("free", hfP, 2.001)):
    A, s, _, _ = survey_fit(cm & (typ == 1) & NORTHK, LAWALL["canonical"]); okn &= abs(A - ld) < 0.05
    P(f"  early {cls:6s} KiDS-N: A_L {A:.3f} +- {s:.3f} (lead {ld})")
check("PHOTO NULL a: lead's KiDS-N early amplitudes (0.05)", okn, "")
CFULL = {}; WFULL = {}
for t in (0, 1):
    _, _, C, tw = survey_fit(typ == t, LAWALL["canonical"]); CFULL[t] = C; WFULL[t] = tw

# ------------------------------------------------------------------ lens samples, edge rule, local completeness
theta = np.degrees(RH / DAl); edge_ok = np.zeros(NL, bool)
for k, (a0_, a1_, d0_, d1_) in enumerate(BOX.values()):
    m = fL == k; cd = np.cos(np.radians(dec_l[m]))
    edge_ok[m] = ((ra_l[m] - theta[m] / cd) >= a0_) & ((ra_l[m] + theta[m] / cd) < a1_) & ((dec_l[m] - theta[m]) >= d0_) & ((dec_l[m] + theta[m]) < d1_)
zsl = zsK[catl]; INB = (fL >= 0) & edge_ok
SPEC0 = INB & np.isfinite(zsl) & (zsl > 0.002)
ipool = np.where(pool)[0]; xP = unitvec(ra_[ipool], dec_[ipool]); treeP = cKDTree(xP); chiPp = DCp(zp_[ipool]); lMP = lM_[ipool]
hasz = np.isfinite(zsK[ipool]); rP = r_[ipool]; MbP = mgal_of(lMP) * Msun
xL = unitvec(ra_l, dec_l)
def scan(tree, Xc, chord):
    lists = tree.query_ball_point(Xc, r=chord)
    c = np.fromiter((len(x) for x in lists), np.int64, len(lists)); tot = int(c.sum())
    return np.repeat(np.arange(len(c)), c), np.fromiter((jj for x in lists for jj in x), np.int64, tot)
I0 = np.where(SPEC0)[0]; cn = np.zeros(len(I0)); ca = np.zeros(len(I0)); cb = np.zeros(len(I0))
photo_h0 = np.zeros(len(I0), bool)
for c0 in range(0, len(I0), 2000):
    ii = I0[c0:c0 + 2000]; li, j = scan(treeP, xL[ii], 2 * np.sin(RH[ii] / DAl[ii] / 2))
    m = (ipool[j] != catl[ii][li]) & (np.abs(chiPp[j] - chil[ii][li]) < 230); li, j = li[m], j[m]
    n19 = np.bincount(li, weights=(rP[j] < 19.5), minlength=len(ii)); z19 = np.bincount(li, weights=(rP[j] < 19.5) & hasz[j], minlength=len(ii))
    cn[c0:c0 + len(ii)] = np.where(n19 > 0, z19 / np.maximum(n19, 1), 1.0)
    sa = np.bincount(li, weights=np.sqrt(MbP[j]), minlength=len(ii)); za = np.bincount(li, weights=np.sqrt(MbP[j]) * hasz[j], minlength=len(ii))
    sb_ = np.bincount(li, weights=MbP[j], minlength=len(ii)); zb_ = np.bincount(li, weights=MbP[j] * hasz[j], minlength=len(ii))
    ca[c0:c0 + len(ii)] = np.where(sa > 0, za / np.maximum(sa, 1e-300), 1.0); cb[c0:c0 + len(ii)] = np.where(sb_ > 0, zb_ / np.maximum(sb_, 1e-300), 1.0)
    hm = lMP[j] >= lMs[ii][li] + 0.3; photo_h0[c0:c0 + len(ii)] = np.bincount(li[hm], minlength=len(ii)) > 0
check("photo hosts on spec lenses = hostscan flags", np.array_equal(photo_h0, ~hfP[I0]), f"{int((photo_h0 != ~hfP[I0]).sum())} differ")
keep = cn >= 0.5
SPEC = np.zeros(NL, bool); SPEC[I0[keep]] = True
CA = np.ones(NL); CB = np.ones(NL); CA[I0] = np.maximum(ca, 0.05); CB[I0] = np.maximum(cb, 0.05)
P(f"\nstrip W10 lenses {int((fL >= 0).sum()):,}; non-edge {int(INB.sum()):,}; with measured z {int(SPEC0.sum()):,}; "
  f"dropped for c_n < 0.5: {int((~keep).sum()):,}; spec lenses {int(SPEC.sum()):,} (early {int((SPEC & (typ == 1)).sum()):,}); "
  f"median c_n {np.median(cn[keep]):.3f}, c_a {np.median(ca[keep]):.3f}, c_b {np.median(cb[keep]):.3f}  {T()}")
RA0 = np.array([v[0] for v in BOX.values()])
strip = np.where(fL >= 0, np.where(fL == 0, 0, 13) + np.clip(np.floor(ra_l - RA0[np.maximum(fL, 0)]).astype(int), 0, 82), -1)
NSTRIP = 96
rs_ = np.sort(ra_l[SPEC]); TB = [rs_[len(rs_) // 3], rs_[2 * len(rs_) // 3]]
third = np.where(SPEC, np.digitize(ra_l, TB), -1)
P(f"  RA thirds split at {TB[0]:.2f}, {TB[1]:.2f}")
REG = {"T1": [0], "T2": [1], "T3": [2], "all": [0, 1, 2]}
def inreg(reg): return np.isin(third, REG[reg])

# ------------------------------------------------------------------ STAGE 0
P(f"\n== STAGE 0  {T()}")
def pz(dz_):
    med = np.median(dz_); return (float(med), float(1.4826 * np.median(np.abs(dz_ - med))), float(np.mean(np.abs(dz_) > 0.05)), len(dz_))
lm = SPEC; dzl = (zl[lm] - zsl[lm]) / (1 + zsl[lm]); ps = pool & np.isfinite(zsK) & (fK >= 0); dzn = (zp_[ps] - zsK[ps]) / (1 + zsK[ps])
P(f"  photo-z: lenses bias/scatter/outl {pz(dzl)}; neighbours {pz(dzn)}")
RB = [(-1, 17), (17, 18), (18, 19), (19, 19.5), (19.5, 19.8), (19.8, 20)]
pm = pool & (fK >= 0)
for nm, cond in (("any", np.isfinite(zsK)), ("GAMA", src == 1), ("DESI only", src == 2)):
    P(f"  pool completeness by r ({nm}): " + ", ".join(f"<{b:.1f}: {np.mean(cond[pm & (r_ >= a) & (r_ < b)]):.3f}" for a, b in RB))
lm_in = INB
P("  lens completeness by r: " + ", ".join(f"<{b:.1f}: {np.mean(np.isfinite(zsl[lm_in & (r_[catl] >= a) & (r_[catl] < b)])):.3f}" for a, b in RB))
rab = np.concatenate([np.arange(128.5, 141.6, 2.5), np.arange(155, 237.6, 2.5)])
row = []
for a in rab[:-1]:
    if 141.5 <= a < 155: continue
    m = pm & (ra_ >= a) & (ra_ < a + 2.5) & (r_ < 19.5)
    if m.sum(): row.append(f"{a:.1f}:{np.mean(np.isfinite(zsK[m])):.2f}/{np.mean(src[m] == 1):.2f}")
P("  completeness r < 19.5 by RA bin (any / GAMA): " + " ".join(row))
RES["compl_ra"] = row
# sorting rates on spec lenses
IS = np.where(SPEC)[0]; nS = len(IS)
isp = np.where(pool & np.isfinite(zsK))[0]; xS = unitvec(ra_[isp], dec_[isp]); treeS = cKDTree(xS); chiS = DCs(zsK[isp]); lMS = lM_[isp]
chisl = np.where(np.isfinite(zsl), DCs(np.nan_to_num(zsl)), np.nan); DAs = chisl / (1 + np.nan_to_num(zsl))
photo_h = ~hfP[IS]
li, j = scan(treeS, xL[IS], 2 * np.sin(RH[IS] / DAs[IS] / 2))
m = (isp[j] != catl[IS][li]) & (lMS[j] >= lMs[IS][li] + 0.3); li, j = li[m], j[m]; dchs = np.abs(chiS[j] - chisl[IS][li])
SPH = {W: np.bincount(li[dchs < W], minlength=nS) > 0 for W in (8, 15, 30)}
S0 = {}
for reg in ("all", "T1", "T2", "T3"):
    for tn, t in (("early", 1), ("late", 0)):
        mm = inreg(reg)[IS] & (typ[IS] == t); rr_ = []
        for W in (8, 15, 30): rr_ += [float(np.mean(SPH[W][mm & photo_h])), float(np.mean(SPH[W][mm & ~photo_h]))]
        S0[(reg, tn)] = rr_ + [int((mm & photo_h).sum()), int((mm & ~photo_h).sum())]
        P(f"  {reg:4s} {tn:5s} photo-hosted {int((mm & photo_h).sum()):,} / photo-free {int((mm & ~photo_h).sum()):,}: p_H/c_F at 8: {rr_[0]:.3f}/{rr_[1]:.3f}, 15: {rr_[2]:.3f}/{rr_[3]:.3f}, 30: {rr_[4]:.3f}/{rr_[5]:.3f}")
RES["stage0"] = {"|".join(k): v for k, v in S0.items()}

# ------------------------------------------------------------------ STAGE 1
P(f"\n== STAGE 1  {T()}")
photo_hosted = np.zeros(NL, bool); photo_hosted[IS] = photo_h
spec_hosted = {W: np.zeros(NL, bool) for W in (8, 15, 30)}
for W in (8, 15, 30): spec_hosted[W][IS] = SPH[W]
S1 = {}
for f in FOOT:
    for srt, H in (("photo", photo_hosted), ("spec15", spec_hosted[15]), ("spec8", spec_hosted[8]), ("spec30", spec_hosted[30])):
        for reg in ("all", "T1", "T2", "T3"):
            for tn, t in (("early", 1), ("late", 0)):
                for cls, cm in (("hosted", H), ("free", ~H)):
                    m = SPEC & inreg(reg) & (typ == t) & cm
                    r = SStack(m).fit(LAWALL[f]); S1[(f, srt, reg, tn, cls)] = (r["A"], r["s"], r["chi2"], r["N"])
        for tn in ("early", "late"):
            P(f"  {f} {srt:6s} {tn:5s} " + " | ".join(f"{reg} H {S1[(f, srt, reg, tn, 'hosted')][0]:.2f}+-{S1[(f, srt, reg, tn, 'hosted')][1]:.2f} ({S1[(f, srt, reg, tn, 'hosted')][3]}) "
                                                    f"F {S1[(f, srt, reg, tn, 'free')][0]:.2f}+-{S1[(f, srt, reg, tn, 'free')][1]:.2f} ({S1[(f, srt, reg, tn, 'free')][3]})" for reg in ("all", "T1", "T2", "T3")))
RES["stage1"] = {"|".join(k): v for k, v in S1.items()}

# ------------------------------------------------------------------ STAGE 2: offset tables (SLS2 code)
P(f"\n== STAGE 2 setup  {T()}")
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

# partners in the same 5-degree RA bin, same type
rabin = np.floor((ra_l - 128.5) / 5).astype(int)
rgp = np.random.default_rng(20261120); partS = np.zeros((2, nS), np.int64); partP = np.zeros((2, nS), np.int64)
for key in np.unique(rabin[IS] * 2 + typ[IS]):
    it = np.where(rabin[IS] * 2 + typ[IS] == key)[0]
    for arr, chi_, lim in ((partS, chisl[IS], 100.0), (partP, chil[IS], 500.0)):
        for d in range(2):
            cand = it[rgp.integers(len(it), size=len(it))]; bad = np.abs(chi_[cand] - chi_[it]) <= lim; tries = 0
            while bad.any() and tries < 300:
                cand[bad] = it[rgp.integers(len(it), size=int(bad.sum()))]; bad = np.abs(chi_[cand] - chi_[it]) <= lim; tries += 1
            arr[d, it] = cand
DAsS = DAs[IS]; xLS = xL[IS]; chisS = chisl[IS]; chipS = chil[IS]; catS = catl[IS]
RHO = np.logspace(np.log10(2.0), np.log10(3000.0), 90) * kpc; LRH = np.log(RHO); SE = np.concatenate([[0.0], RHO])
hS = spec_hosted[15][IS].astype(int); hP = photo_h.astype(int)
def gk(h, zz): return ((((typ[IS] * 2 + h) * 3 + third[IS]) * 11 + np.clip(np.floor((lMb[IS] - 9.0) / 0.2).astype(int), 0, 10)) * 4 + np.clip(np.floor((zz - 0.1) / 0.1).astype(int), 0, 3))
gkey = gk(hS, zsl[IS]); gkeyP = gk(hP, zl[IS]); NG = 2 * 2 * 3 * 11 * 4
Ng = np.bincount(gkey, minlength=NG); NgP = np.bincount(gkeyP, minlength=NG)
ACC = {(f, W): np.zeros((nS, NB)) for f in FOOT for W in (8.0, 15.0, 30.0)}
ACCK = {f: np.zeros((nS, NB)) for f in FOOT}; ACCP = {f: np.zeros((nS, NB)) for f in FOOT}
HPT = {W: np.zeros((NG, len(RHO))) for W in (8.0, 15.0, 30.0, "C", "K", "P")}
MbS = mgal_of(lMS) * Msun
ipn = np.where(pool & ~np.isfinite(zsK) & (fK >= 0))[0]
def hist(key, sv, w, minl): 
    sb = np.clip(np.searchsorted(SE, sv, side="right") - 1, 0, len(RHO) - 1)
    return np.bincount(key * len(RHO) + sb, weights=w, minlength=minl * len(RHO)).reshape(minl, len(RHO))
CH = 100
for sname, pidx, wsign in (("real", None, 1.0), ("bg1", 0, -0.5), ("bg2", 1, -0.5)):
    for i0 in range(0, nS, CH):
        rows = np.arange(i0, min(i0 + CH, nS))
        # measured-z neighbours
        Xc = xLS[rows] if pidx is None else xLS[partS[pidx, rows]]
        li, j = scan(treeS, Xc, 2 * np.sin(RH[IS][rows] / DAsS[rows] / 2)); li = li + i0
        if pidx is None: k_ = isp[j] != catS[li]; li, j = li[k_], j[k_]
        dc = np.abs(chiS[j] - chisS[li])
        sv = 2 * np.arcsin(np.minimum(np.linalg.norm(xS[j] - Xc[li - i0], axis=1) / 2, 1.0)) * DAsS[li] * Mpc
        for f in FOOT:
            for W in (8.0, 15.0, 30.0):
                m = dc < W; c = pair_cells(li[m], MbS[j[m]], sv[m], A0[f]) * wsign
                for kk in range(NB): ACC[(f, W)][:, kk] += np.bincount(li[m], weights=c[:, kk], minlength=nS)
        for W in (8.0, 15.0, 30.0):
            m = dc < W; HPT[W] += wsign * hist(gkey[li[m]], sv[m], MbS[j[m]], NG)
        m = dc < 15.0; HPT["C"] += wsign * hist(gkey[li[m]], sv[m], MbS[j[m]] / CB[IS][li[m]], NG)
        # photo-z neighbours: without measured z (treatment iii) and all pool objects (photo null b)
        Xc = xLS[rows] if pidx is None else xLS[partP[pidx, rows]]
        li, j = scan(treeP, Xc, 2 * np.sin(RH[IS][rows] / DAl[IS][rows] / 2)); li = li + i0
        k_ = (ipool[j] != catS[li]) & (np.abs(chiPp[j] - chipS[li]) < 230); li, j = li[k_], j[k_]
        sv = 2 * np.arcsin(np.minimum(np.linalg.norm(xP[j] - Xc[li - i0], axis=1) / 2, 1.0)) * DAl[IS][li] * Mpc
        nz = ~hasz[j]
        for f in FOOT:
            c = pair_cells(li, MbP[j], sv, A0[f]) * wsign
            for kk in range(NB):
                ACCP[f][:, kk] += np.bincount(li, weights=c[:, kk], minlength=nS)
                ACCK[f][:, kk] += np.bincount(li[nz], weights=c[nz, kk], minlength=nS)
        HPT["K"] += wsign * hist(gkey[li[nz]], sv[nz], MbP[j[nz]], NG)
        HPT["P"] += wsign * hist(gkeyP[li], sv, MbP[j], NG)
    P(f"  neighbour sums {sname} {T()}")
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
# bracket (b) per group
def bcells(f, Hsum, keyarr, Ngarr):
    Mm = np.array([np.median(Mg[IS][keyarr == g]) if Ngarr[g] else 0 for g in range(NG)])
    pt = np.cumsum(Hsum, 1) / np.maximum(Ngarr, 1)[:, None]; mub = np.zeros((NG, len(RHO)))
    for g in np.where(Ngarr > 0)[0]:
        Mnb = 0.544 * np.interp(np.log(RR), LRH, pt[g]); Mnb[RR < RHO[0]] *= (RR[RR < RHO[0]] / RHO[0]) ** 2
        mub[g] = proj_cyl(RR, law_dyn(Mm[g] + Mnb, A0[f]), RHO) - proj_cyl(RR, law_dyn(np.full(len(RR), Mm[g]), A0[f]), RHO)
    return cells_from_mu(mub, keyarr)
BC = {}
for f in FOOT:
    for nm, Hs, ka, na in (("i", HPT[15.0], gkey, Ng), ("ii", HPT["C"], gkey, Ng), ("iii", HPT[15.0] + HPT["K"], gkey, Ng),
                           ("W8", HPT[8.0], gkey, Ng), ("W30", HPT[30.0], gkey, Ng), ("P", HPT["P"], gkeyP, NgP)):
        BC[(f, nm)] = bcells(f, Hs, ka, na)
    P(f"  bracket (b) {f} done {T()}")
def full(arr):
    out = np.zeros((NL, NB)); out[IS] = arr; return out
def amat(f, trt):
    return {"i": ACC[(f, 15.0)], "ii": ACC[(f, 15.0)] / CA[IS][:, None], "iii": ACC[(f, 15.0)] + ACCK[f],
            "W8": ACC[(f, 8.0)], "W30": ACC[(f, 30.0)], "P": ACCP[f]}[trt]
def models(f, trt="ii", acc=None):
    a = amat(f, trt) if acc is None else acc; A_ = full(a); B_ = full(BC[(f, trt)]); L = LAWALL[f]
    return dict(L=L, G=L + A_, T=L + B_ - 0.20 * (A_ - B_), a=A_, b=B_)
def sfit(st, mod, Aref, Aref_l):
    m0, m0l = st.model(mod["L"] + mod["b"]); dm, dml = st.model(mod["a"] - mod["b"]); Ci = st.Ci
    s = float(dm @ Ci @ (st.D - Aref * m0) / (Aref * dm @ Ci @ dm)); pr = st.present
    sl = np.einsum("pk,kj,pj->p", dml[pr], Ci, st.Dl[pr] - Aref_l[pr][:, None] * m0l[pr]) / (Aref_l[pr] * np.einsum("pk,kj,pj->p", dml[pr], Ci, dml[pr]))
    ok = np.isfinite(sl); sjk = jks(sl[ok]) if ok.sum() > 2 else np.inf
    return s, max(float(1 / math.sqrt(Aref ** 2 * dm @ Ci @ dm)), sjk) * SIGF
MKEY = (np.clip(np.floor((lMb - 9.0) / 0.2).astype(int), 0, 12) * 20 + np.clip(np.floor((zl - 0.1) / 0.05).astype(int), 0, 19)) * 12 + np.clip(np.floor((ur - 0.8) / 0.3).astype(int), 0, 11)
def reweight(sub, parent):
    K = int(MKEY.max()) + 1; w = np.zeros(NL)
    ht = np.bincount(MKEY[parent], minlength=K).astype(float); hs = np.bincount(MKEY[sub], minlength=K).astype(float)
    r = np.where(hs > 0, ht / np.maximum(hs, 1) * hs.sum() / ht.sum(), 0); w[sub] = r[MKEY[sub]]; return w
SH = spec_hosted[15]
def stage2(f, trt, regs=("all", "T1", "T2", "T3"), verbose=True, rw=False, acc=None):
    mod = models(f, trt, acc); out = {}
    for reg in regs:
        sv, sw = [], []
        for tn, t in (("late", 0), ("early", 1)):
            hfm = SPEC & inreg(reg) & (typ == t) & ~SH; hom = SPEC & inreg(reg) & (typ == t) & SH
            hf = SStack(hfm); ho = SStack(hom, w=reweight(hom, hfm) if rw else None)
            ref = {X: hf.fit(mod[X]) for X in ("L", "G", "T")}; res = {X: ho.fit(mod[X]) for X in ("L", "G", "T")}
            s, ss = sfit(ho, mod, ref["G"]["A"], ref["G"]["Al"]); cf = {X: ho.chi2_fixed(mod[X], ref[X]["A"]) for X in ("L", "G", "T")}
            out[(reg, tn)] = dict(N=ho.N, Nref=hf.N, A={X: (res[X]["A"], res[X]["s"], res[X]["chi2"]) for X in res},
                                  ref={X: (ref[X]["A"], ref[X]["s"]) for X in ref}, s=(s, ss), chi2fix=cf)
            sv.append(s); sw.append(1 / ss ** 2)
            if verbose:
                P(f"  [{trt}{' rw' if rw else ''}] {f} {reg:4s} {tn:5s} hosted N {ho.N:6d} (ref {hf.N:6d}): " +
                  "  ".join(f"A_{X} {res[X]['A']:.3f}+-{res[X]['s']:.3f} c2 {res[X]['chi2']:.1f}" for X in ("L", "G", "T")) +
                  f" | s {s:+.3f}+-{ss:.3f} | chi2 fix L {cf['L']:.1f} G {cf['G']:.1f} T {cf['T']:.1f}")
        sw = np.array(sw); sm = float((sw * np.array(sv)).sum() / sw.sum()); out[(reg, "s")] = (sm, float(1 / math.sqrt(sw.sum())))
        if verbose:
            P(f"  [{trt}{' rw' if rw else ''}] {f} {reg:4s} weighted-mean s {sm:+.3f} +- {out[(reg, 's')][1]:.3f} "
              f"(vs 1 {(sm - 1) / out[(reg, 's')][1]:+.2f}, vs -0.2 {(sm + 0.2) / out[(reg, 's')][1]:+.2f}, vs 0 {sm / out[(reg, 's')][1]:+.2f} sigma)")
    return out
# ------------------------------------------------------------------ POWER GATE (primary ii)
P(f"\n== POWER GATE  {T()}")
GATE = {}
for f in FOOT:
    mod = models(f, "ii"); rg = np.random.default_rng(77); sts = {}
    for t in (0, 1):
        hf = SStack(SPEC & (typ == t) & ~SH); ho = SStack(SPEC & (typ == t) & SH)
        mG_hf, _ = hf.model(mod["G"]); m0, _ = ho.model(mod["L"] + mod["b"]); dm, _ = ho.model(mod["a"] - mod["b"])
        Aref = hf.fit(mod["G"])["A"]; sts[t] = (hf, ho, mG_hf, m0, dm, Aref, m0 + 0.5 * dm)
    draws = []
    for _ in range(300):
        sv, sw = [], []
        for t in (0, 1):
            hf, ho, mG_hf, m0, dm, Aref, mp = sts[t]
            Dh = Aref * mG_hf + rg.multivariate_normal(np.zeros(14), hf.C * SIGF ** 2); Ar = float(mG_hf @ hf.Ci @ Dh / (mG_hf @ hf.Ci @ mG_hf))
            Do = Aref * mp + rg.multivariate_normal(np.zeros(14), ho.C * SIGF ** 2)
            sv.append(float(dm @ ho.Ci @ (Do - Ar * m0) / (Ar * dm @ ho.Ci @ dm))); sw.append(Ar ** 2 * dm @ ho.Ci @ dm)
        sw = np.array(sw); draws.append(float((sw * np.array(sv)).sum() / sw.sum()))
    draws = np.array(draws); GATE[f] = (float(draws.mean()), float(draws.std()))
    P(f"  {f}: noise-plant weighted-mean s mean {draws.mean():+.3f}, scatter {draws.std():.3f} (gate 0.5)")
# ------------------------------------------------------------------ STAGE 2 tables
P(f"\n== STAGE 2  {T()}")
S2 = {}
for f in FOOT:
    for trt in ("ii", "i", "iii"):
        S2[(f, trt)] = stage2(f, trt, verbose=(trt == "ii") or True)
    S2[(f, "rw")] = stage2(f, "ii", regs=("all",), rw=True)
    for trt in ("W8", "W30"):
        S2[(f, trt)] = stage2(f, trt, regs=("all",), verbose=False); P(f"  [{trt}] {f} all s {S2[(f, trt)][('all', 's')][0]:+.3f} +- {S2[(f, trt)][('all', 's')][1]:.3f}")
# ------------------------------------------------------------------ PHOTO NULL b
P(f"\n== PHOTO NULL b  {T()}")
SLS2N = {"canonical": -0.465, "alt": -0.462}; AREF2 = {"canonical": 1.514, "alt": 1.380}
for f in FOOT:
    mod = models(f, "P"); ho = SStack(SPEC & (typ == 1) & photo_hosted)
    s, ss = sfit(ho, mod, AREF2[f], np.full(NSTRIP, AREF2[f])); tol = 2 * math.hypot(ss, 0.140)
    check(f"PHOTO NULL b {f}: photo-sorted, photo-neighbour hosted-early s vs SLS2 KiDS-N", abs(s - SLS2N[f]) < tol,
          f"{s:+.3f} +- {ss:.3f} vs {SLS2N[f]:+.3f} +- 0.140 (N {ho.N:,})")
# ------------------------------------------------------------------ mutations
P(f"\n== MUTATIONS  {T()}")
for f in FOOT:
    def delta(acc):
        mod = models(f, "ii", acc); d = 0
        for t in (0, 1):
            hf = SStack(SPEC & (typ == t) & ~SH); ho = SStack(SPEC & (typ == t) & SH)
            d += ho.chi2_fixed(mod["G"], hf.fit(mod["G"])["A"]) - ho.chi2_fixed(mod["L"], hf.fit(mod["L"])["A"])
        return d
    real = delta(None); sw = []; key = typ[IS] * 10 ** 6 + MKEY[IS]; base = amat(f, "ii")
    for sd in range(10):
        rg = np.random.default_rng(500 + sd); perm = np.arange(nS); perm[np.argsort(key, kind="stable")] = np.lexsort((rg.random(nS), key))
        sw.append(delta(base[perm]))
    sw = np.array(sw)
    if real < 0: check(f"MU-SWAP {f}", real < sw.min(), f"real {real:+.1f}, swaps {sw.min():+.1f} to {sw.max():+.1f}")
    else: P(f"  MU-SWAP {f}: NOT APPLICABLE (real {real:+.1f}); swaps {sw.min():+.1f} to {sw.max():+.1f}")
    RES[f"swap_{f}"] = dict(real=real, swaps=sw.tolist())
    mod = models(f, "ii")
    for tn, t in (("late", 0), ("early", 1)):
        hfm = SPEC & (typ == t) & ~SH; hom = SPEC & (typ == t) & SH
        ref = SStack(hfm).fit(mod["G"]); ho = SStack(hom); s0, _ = sfit(ho, mod, ref["A"], ref["Al"])
        basec = mod["L"] + mod["b"] + s0 * (mod["a"] - mod["b"]); plant = mod["L"] + mod["b"] + 0.5 * (mod["a"] - mod["b"])
        WGq = WG.copy(); WGq[hom] = WG[hom] - WW[hom] * ref["A"] * basec[hom] / (4 * G) + WW[hom] * ref["A"] * plant[hom] / (4 * G)
        sq, sqs = sfit(SStack(hom, WGx=WGq), mod, ref["A"], ref["Al"])
        check(f"MU-PLANT {f} {tn} (residual about the s fit)", abs(sq - 0.5) < 2 * sqs, f"{sq:+.4f} +- {sqs:.3f}")
    check(f"MU-PLANT {f} noise plant mean", abs(GATE[f][0] - 0.5) < 0.5 * GATE[f][1], f"{GATE[f][0]:+.3f} (scatter {GATE[f][1]:.3f})")
# ------------------------------------------------------------------ verdicts
P("\n== VERDICTS")
for f in FOOT:
    ok2 = all(v for k, v in CHK.items() if not k.startswith("MU") or f in k) and all(v for k, v in CHK.items() if k.startswith(("KA", "PHOTO", "photo")) and (f in k or "PHOTO NULL b" not in k))
    sm, sms = S2[(f, "ii")][("all", "s")]
    if not ok2: w = "NO VERDICT"
    elif GATE[f][1] > 0.5: w = "NO POWER"
    elif abs(sm - 1) < 2 * sms and abs(sm + 0.2) > 3 * sms: w = "OBJECT BY OBJECT"
    elif abs(sm + 0.2) < 2 * sms and abs(sm - 1) > 3 * sms: w = "TOTAL FIELD"
    else: w = "NOT SEPARATED"
    fails = []
    for trt in ("i", "iii"):
        if abs(S2[(f, trt)][("all", "s")][0] - sm) >= 2 * sms: fails.append(f"treatment ({trt}) {S2[(f, trt)][('all', 's')][0]:+.3f}")
    th = np.array([S2[(f, "ii")][(r, "s")] for r in ("T1", "T2", "T3")]); wt = 1 / th[:, 1] ** 2; mth = (wt * th[:, 0]).sum() / wt.sum()
    c2 = float((wt * (th[:, 0] - mth) ** 2).sum()); pth = float(CH2.sf(c2, 2))
    if pth < 0.05: fails.append(f"RA thirds chi2 {c2:.2f} (p {pth:.3f})")
    srw = S2[(f, "rw")][("all", "s")][0]
    if abs(srw - sm) > sms: fails.append(f"mass-matched reweighting {srw:+.3f}")
    rob = "ROBUST" if not fails else "NOT ROBUST (" + "; ".join(fails) + ")"
    P(f"  {f}: {w}; {rob}  (s {sm:+.3f} +- {sms:.3f}; gate {GATE[f][1]:.3f}; thirds " + ", ".join(f"{x:+.2f}+-{y:.2f}" for x, y in th) + f"; chi2 {c2:.2f}, p {pth:.3f})")
    RES[f"verdict_{f}"] = dict(s=w, robust=rob, s_all=(sm, sms), gate=GATE[f], thirds=th.tolist(), thirds_chi2=(c2, pth), rw=srw)
RES["stage2"] = {f"{k[0]}|{k[1]}": {"|".join(map(str, kk)): vv for kk, vv in v.items()} for k, v in S2.items()}
RES["checks"] = CHK
P(f"\nall checks pass: {all(CHK.values())}   {T()}")
json.dump(RES, open(os.path.join(HERE, "sls4.json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
open(os.path.join(HERE, "sls4.out"), "w").write("\n".join(OUT) + "\n")
