#!/usr/bin/env python3
"""GAP1 staging (FROZEN_CRITERIA.md, 525055b1b5): lenses, randoms, and per-lens shear sums with KSY1's estimator. python3 -B gap1_stage.py -> _external_data/gap1/gap1_sums.npz (outside git), gap1_stage.out.
No verdict here. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, time, json; sys.dont_write_bytecode = True
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, ctypes, subprocess
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE); from gap1_lib import *
EXT = os.path.join(REPO, "_external_data"); W = os.path.join(EXT, "gap1"); LR = os.path.join(REPO, "real_research", "data", "lensing_rar"); T0 = time.time(); LOG = []
def say(s): s = f"[{time.time() - T0:6.1f} s] {s}"; print(s, flush=True); LOG.append(s)
c = 2.998e8; G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; H0 = 70 * 1e3 / Mpc; KG2SUN = (3.0857e16) ** 2 / Msun; PREF = 4 * np.pi * G / c ** 2; CH = (c / H0) / Mpc      # KSY1's constants
def DC(z, n=2048):
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7); return np.interp(z, zz, np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * CH)
def uv(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
# ---- sources, KiDS-N, sorted by declination strip for a fast neighbour walk
SC = os.path.join(W, "src_north.npy")
if not os.path.exists(SC):
    s = fits.open(os.path.join(LR, "KiDS_DR4.1_SOM_gold_WL_cat.fits"), memmap=True)[1].data; de = np.array(s["DECJ2000"], "f8"); k = np.flatnonzero(de > -15); np.save(SC, np.array([np.array(s[n], "f8")[k] for n in ("RAJ2000", "DECJ2000", "e1", "e2", "weight", "Z_B")])); say("source cache written")
src = np.load(SC); CELL = 0.1; ra0, de0 = src[0].min() - .01, src[1].min() - .01; nx = int((src[0].max() - ra0) / CELL) + 2; ny = int((src[1].max() - de0) / CELL) + 2
cid = ((src[1] - de0) / CELL).astype(int) * nx + ((src[0] - ra0) / CELL).astype(int); o = np.argsort(cid, kind="stable"); src = src[:, o].copy(); cid = cid[o]; START = np.searchsorted(cid, np.arange(nx * ny + 1)); say(f"sources north {src.shape[1]:,}")
so = os.path.join(W, "gap1_loop.so"); subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", so, os.path.join(HERE, "gap1_loop.c"), "-lm"], check=True); LIB = ctypes.CDLL(so); P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double; src = np.ascontiguousarray(src); START = START.astype(np.int64)
def run(ra, de, zl, ch, ED, plR=np.array([0., 1.]), plT=None, NT=5):
    n, nk = len(ra), len(ED) - 1; npl = 0 if plT is None else plT.shape[1]; O = np.zeros((n, 5 + npl, nk)); T_ = np.zeros(1) if plT is None else np.ascontiguousarray(plT); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, zl, ch, ED)]; ct = np.linspace(0, n, 8 * NT + 1).astype(int)
    f = lambda x: LIB.loop(l_(int(x[0])), l_(int(x[1])), P_(a[0]), P_(a[1]), P_(a[2]), P_(a[3]), P_(src), l_(src.shape[1]), P_(START), l_(nx), l_(ny), d_(ra0), d_(de0), d_(CELL), P_(a[4]), l_(nk), d_(PREF * Mpc), d_(CH), d_(plR[0]), d_(plR[1] - plR[0]), l_(len(plR)), l_(npl), P_(T_), P_(O))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f, zip(ct[:-1], ct[1:])))
    return O
# ---- KA1: KSY1's stored sums
ln = np.load(os.path.join(LR, "lr_lenses.npz")); K = np.load(os.path.join(LR, "ksy1_perlens_R.npz")); pk = np.flatnonzero(ln["dec"] > -15); pk = pk[np.random.default_rng(1).permutation(len(pk))[:300]]
O = run(ln["ra"][pk], ln["dec"][pk], ln["z"][pk], ln["chi"][pk], K["R_edges"]); dv = {k: float(np.max(np.abs(O[:, i] - K[k][pk])) / np.max(np.abs(K[k][pk]))) for i, k in enumerate(("WGt", "WGx", "WW", "NN", "WR"))}
ka1 = max(dv.values()) <= 1e-9; say(f"KA1 300 of KSY1's lenses, largest difference over largest value {dv} -> {'PASS' if ka1 else 'FAIL'}")
# ---- lenses
b = os.path.join(EXT, "lam1_kids_bright_2026_11_03"); A = fits.open(os.path.join(b, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(b, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
kf = lambda T, n: np.array(T[n], "f8"); un = np.array(A["masked"]) == 0; gK = np.flatnonzero(un & (kf(A, "DECJ2000") > -15)); rk, dk = kf(A, "RAJ2000")[gK], kf(A, "DECJ2000")[gK]; mk = kf(L, "MASS_MED")[gK] + 0.15; ur = (kf(L, "MAG_ABS_u") - kf(L, "MAG_ABS_r"))[gK]
D = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de = np.array(D["RA"]), np.array(D["DEC"]); n = np.flatnonzero((ra > 127) & (ra < 240) & (de > -5) & (de < 5))
g = lambda q: np.array(D[q])[n].astype("f8"); ra, de, z, lgal, lmD, fl, app = ra[n], de[n], g("Z"), g("L_GAL"), g("LOGMSTAR"), g("Z_ASSIGNED_FLAG"), g("APP_MAG_R")
dd, ii = cKDTree(uv(rk, dk)).query(uv(ra, de), distance_upper_bound=np.radians(1 / 3600)); ok = np.isfinite(dd) & (fl == 0) & (z > .05) & (z < .45) & np.isfinite(lmD); ii = np.where(ok, ii, 0); mid = 0.5 * (lmD + mk[ii]); ok &= (mk[ii] > 5.15) & (mid >= MB[0]) & (mid < MB[-1]) & np.isfinite(ur[ii]); c0 = np.flatnonzero(ok); say(f"matched lens candidates in the mass range {len(c0):,}")
good = np.isfinite(z) & (z > .01) & (z < .6); gi = np.flatnonzero(good); tr = cKDTree(uv(ra[gi], de[gi])); chi = DC(np.where(good, z, .1)); cen = np.zeros(len(c0), bool); alone = np.zeros(len(c0), bool); u0 = uv(ra[c0], de[c0])
for a in range(0, len(c0), 5000):
    s_ = slice(a, a + 5000); rad_ = 1.0 * (1 + z[c0[s_]]) / chi[c0[s_]]
    for j, nn in enumerate(tr.query_ball_point(u0[s_], 2 * np.sin(rad_ / 2))):
        i = c0[a + j]; q = gi[np.asarray(nn, int)]; q = q[(q != i) & (np.abs(z[q] - z[i]) * 299792.458 / (1 + z[i]) < 1000)]; cen[a + j] = not np.any(lgal[q] > lgal[i]); alone[a + j] = not np.any(lgal[q] > 0.3 * lgal[i])
S = c0[cen]; al = alone[cen]; say(f"own-rule centrals {len(S):,} of {len(c0):,}; alone {al.mean():.2f}")
# ---- ten uniform randoms per lens inside the shear footprint
rng = np.random.default_rng(20261221); tS = cKDTree(np.c_[src[0] * np.cos(np.radians(src[1])), src[1]]); NR = 10; need = NR * len(S); X = np.empty((0, 2)); bx = (ra[S].min(), ra[S].max(), np.sin(np.radians(de[S].min())), np.sin(np.radians(de[S].max())))
while len(X) < need:
    t = np.c_[rng.uniform(bx[0], bx[1], need), np.degrees(np.arcsin(rng.uniform(bx[2], bx[3], need)))]; cnt = tS.query_ball_point(np.c_[t[:, 0] * np.cos(np.radians(t[:, 1])), t[:, 1]], 1 / 60, return_length=True, workers=4); X = np.r_[X, t[cnt >= 12]]
X = X[:need]; say(f"randoms {need:,}")
# ---- planted profiles (canonical law): N = 1, N = 6, twin 1 (step at 11.3), twin 2 (red 12, blue 1)
LRg = np.linspace(np.log(50), np.log(1050), 90); TT = table(np.exp(LRg), A0["canonical"]); m = mid[S]; urS = ur[ii[S]]; hi = m >= 11.3; red = urS > np.where(hi, np.median(urS[hi]), 2.2); Np = np.c_[np.ones(len(S)), np.full(len(S), 6.), np.where(m < 11.3, 1., 12.), np.where(red, 12., 1.)]
def prof(lm): y = (lm - LMG[0]) / 0.05; a = np.clip(y.astype(int), 0, len(LMG) - 2); f = (y - a)[..., None]; return TT[a] * (1 - f) + TT[a + 1] * f
ED = R_SUB / 1e3; zl, ch = z[S], chi[S]; ch = np.array(DC(np.r_[zl, .6])[:-1]); O = run(ra[S], de[S], zl, ch, ED, LRg, prof(m[:, None] + np.log10(Np))); say("lens sums done")
Or = np.zeros((len(S), 5, NS))
for k in range(NR): Or += run(X[k * len(S):(k + 1) * len(S), 0], X[k * len(S):(k + 1) * len(S), 1], zl, ch, ED)[:, :5]
say("random sums done"); O[:, :2] *= KG2SUN; Or[:, :2] *= KG2SUN; qq = np.quantile(ra[S], np.linspace(0, 1, 41)); patch = np.clip(np.searchsorted(qq, ra[S], side="right") - 1, 0, 39)
np.savez(os.path.join(W, "gap1_sums.npz"), O=O, Or=Or, NR=NR, mid=m, mD=lmD[S], mK=mk[ii[S]], z=zl, ur=urS, red=red, alone=al, app=app[S], patch=patch, Np=Np, KG2SUN=KG2SUN)
json.dump(dict(KA1=dict(dev=dv, pass_=bool(ka1)), lenses=len(S), per_bin=[int(((m >= a) & (m < b_)).sum()) for a, b_ in zip(MB[:-1], MB[1:])]), open(os.path.join(HERE, "gap1_stage.json"), "w"), indent=1); say(f"lenses per bin {[int(((m >= a) & (m < b_)).sum()) for a, b_ in zip(MB[:-1], MB[1:])]}"); open(os.path.join(HERE, "gap1_stage.out"), "w").write("\n".join(LOG) + "\n")
