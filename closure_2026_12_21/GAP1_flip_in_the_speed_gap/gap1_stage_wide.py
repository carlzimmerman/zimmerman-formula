#!/usr/bin/env python3
"""GAP1 staging (FROZEN_CRITERIA.md, 525055b1b5; ADDENDUM_A1): the WIDE lens sample, KiDS bright galaxies north and south. python3 -B gap1_stage_wide.py -> _external_data/gap1/gap1_sums_wide.npz (outside git), gap1_stage_wide.out.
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
# ---- sources, both skies; the southern right ascension is turned by 180 degrees so that it does not wrap
def grid(path, south):
    if not os.path.exists(path):
        s = fits.open(os.path.join(LR, "KiDS_DR4.1_SOM_gold_WL_cat.fits"), memmap=True)[1].data; d = np.array(s["DECJ2000"], "f8"); k = np.flatnonzero((d <= -15) if south else (d > -15)); np.save(path, np.array([np.array(s[n], "f8")[k] for n in ("RAJ2000", "DECJ2000", "e1", "e2", "weight", "Z_B")])); say(f"cache {os.path.basename(path)}")
    x = np.load(path); x[0] = (x[0] + 180) % 360 if south else x[0]; r0, d0 = x[0].min() - .01, x[1].min() - .01; nx = int((x[0].max() - r0) / CELL) + 2; ny = int((x[1].max() - d0) / CELL) + 2
    c_ = ((x[1] - d0) / CELL).astype(int) * nx + ((x[0] - r0) / CELL).astype(int); o = np.argsort(c_, kind="stable"); return np.ascontiguousarray(x[:, o]), np.searchsorted(c_[o], np.arange(nx * ny + 1)).astype(np.int64), nx, ny, r0, d0
CELL = 0.1; SKY = [grid(os.path.join(W, "src_north.npy"), False), grid(os.path.join(W, "src_south.npy"), True)]; say(f"sources north / south {SKY[0][0].shape[1]:,} / {SKY[1][0].shape[1]:,}")
so = os.path.join(W, "gap1_loop.so"); subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", so, os.path.join(HERE, "gap1_loop.c"), "-lm"], check=True); LIB = ctypes.CDLL(so); P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double
def run(G_, ra, de, zl, ch, ED, plR=np.array([0., 1.]), plT=None, NT=5):
    n, nk = len(ra), len(ED) - 1; npl = 0 if plT is None else plT.shape[1]; O = np.zeros((n, 5 + npl, nk)); T_ = np.zeros(1) if plT is None else np.ascontiguousarray(plT); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, zl, ch, ED)]; ct = np.linspace(0, n, 8 * NT + 1).astype(int)
    f = lambda x: LIB.loop(l_(int(x[0])), l_(int(x[1])), P_(a[0]), P_(a[1]), P_(a[2]), P_(a[3]), P_(G_[0]), l_(G_[0].shape[1]), P_(G_[1]), l_(G_[2]), l_(G_[3]), d_(G_[4]), d_(G_[5]), d_(CELL), P_(a[4]), l_(nk), d_(PREF * Mpc), d_(CH), d_(plR[0]), d_(plR[1] - plR[0]), l_(len(plR)), l_(npl), P_(T_), P_(O))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f, zip(ct[:-1], ct[1:])))
    return O
# ---- KA1 on both skies
ln = np.load(os.path.join(LR, "lr_lenses.npz")); K = np.load(os.path.join(LR, "ksy1_perlens_R.npz")); dv = {}
for sk in (0, 1):
    pk = np.flatnonzero(((ln["dec"] <= -15) & (np.minimum(ln["ra"], 360 - ln["ra"]) > np.degrees(3 * (1 + ln["z"]) / ln["chi"]))) if sk else (ln["dec"] > -15)); pk = pk[np.random.default_rng(1).permutation(len(pk))[:300]]; O = run(SKY[sk], (ln["ra"][pk] + 180 * sk) % 360, ln["dec"][pk], ln["z"][pk], ln["chi"][pk], K["R_edges"]); dv.update({f"{k}_{'NS'[sk]}": float(np.max(np.abs(O[:, i] - K[k][pk])) / np.max(np.abs(K[k][pk]))) for i, k in enumerate(("WGt", "WGx", "WW", "NN", "WR"))})
ka1 = max(dv.values()) <= 1e-9; say(f"KA1 300 + 300 of KSY1's lenses, largest difference {max(dv.values()):.1e} -> {'PASS' if ka1 else 'FAIL'}")
# ---- lenses
b = os.path.join(EXT, "lam1_kids_bright_2026_11_03"); A = fits.open(os.path.join(b, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(b, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data; kf = lambda T, n: np.array(T[n], "f8")
ra, de, z, un = kf(A, "RAJ2000"), kf(A, "DECJ2000"), kf(A, "zphot_ANNz2"), np.array(A["masked"]) == 0; app = kf(A, "MAG_AUTO_CALIB"); mK = kf(L, "MASS_MED") + .15; mB = kf(L, "MASS_BEST") + .15; FILL = "filled" in sys.argv; TG = "filled" if FILL else "wide"; lost = (mK < 5.15) & (mB > 5.15); q_ = un & (z > .1) & (z < .5)
for a_, b__ in zip(MB[:-1], MB[1:]): t_ = q_ & (mB >= a_) & (mB < b__); say(f"MASS_BEST {a_}-{b__}: {t_.sum():,} galaxies, MASS_MED blank for {np.mean(lost[t_]):.2f}")
if FILL: mK = np.where(lost & (mB < 11.5), mB, mK)      # post hoc: put the blank ones back up to 11.5
Mr = kf(L, "MAG_ABS_r"); ur = kf(L, "MAG_ABS_u") - Mr
D = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; r_, d_e = np.array(D["RA"]), np.array(D["DEC"]); n = np.flatnonzero((r_ > 127) & (r_ < 240) & (np.abs(d_e) < 5) & (np.array(D["Z_ASSIGNED_FLAG"]) == 0)); base = un & (z > .1) & (z < .5) & (mK > 5.15) & np.isfinite(ur) & (np.abs(Mr) < 40); g = np.flatnonzero(base)
dd, ii = cKDTree(uv(ra[g], de[g])).query(uv(r_[n], d_e[n]), distance_upper_bound=np.radians(1 / 3600)); q = np.isfinite(dd); jx = g[ii[q]]; lD = np.array(D["LOGMSTAR"], "f8")[n][q]; kp = np.isfinite(lD) & (np.abs(np.array(D["Z"], "f8")[n][q] - z[jx]) < .05); x, h = mK[jx][kp], (lD - mK[jx])[kp] / 2
e = np.array([10.4, 10.6, 10.8, 11.0, 11.2, 11.35, 11.5, 11.8]); off = [float(np.median(h[(x >= a) & (x < b_)])) for a, b_ in zip(e[:-1], e[1:])]; mid = mK + np.interp(mK, (e[:-1] + e[1:]) / 2, off); say(f"half offset to DESI per KiDS mass bin {np.round(off, 3).tolist()}")
rng = np.random.default_rng(20261221); c0 = []
for a, b_, cap in zip(MB[:-1], MB[1:], ((10 ** 9,) * 6 if FILL else (20000, 20000) + (10 ** 9,) * 4)): t = np.flatnonzero(base & (mid >= a) & (mid < b_)); c0.append(np.sort(rng.permutation(t)[:cap]))
c0 = np.concatenate(c0); gi = np.flatnonzero((z > .02) & (z < .65) & (np.abs(Mr) < 40)); tr = cKDTree(uv(ra[gi], de[gi])); chi = DC(np.r_[np.clip(z, .01, .7), .7])[:-1]; cen = np.zeros(len(c0), bool); alone = np.zeros(len(c0), bool); u0 = uv(ra[c0], de[c0])
for a in range(0, len(c0), 5000):
    s_ = slice(a, a + 5000); rad_ = (1 + z[c0[s_]]) / chi[c0[s_]]
    for j, nn in enumerate(tr.query_ball_point(u0[s_], 2 * np.sin(rad_ / 2), workers=4)):
        i = c0[a + j]; q = gi[np.asarray(nn, int)]; q = q[(q != i) & (np.abs(z[q] - z[i]) < .04 * (1 + z[i]))]; cen[a + j] = not np.any(Mr[q] < Mr[i]); alone[a + j] = not np.any(Mr[q] < Mr[i] + 2.5 * np.log10(1 / .3))
S = c0[cen]; al = alone[cen]; south = de[S] <= -15; raR = (ra[S] + 180 * south) % 360; say(f"own-rule centrals {len(S):,} of {len(c0):,}; alone {al.mean():.2f}; south {south.mean():.2f}")
# ---- planted profiles (canonical law): N = 1, N = 6, twin 1 (step at 11.3), twin 2 (red 12, blue 1)
LRg = np.linspace(np.log(50), np.log(1050), 90); TT = table(np.exp(LRg), A0["canonical"]); m = mid[S]; urS = ur[S]; hi = m >= 11.3; red = urS > np.where(hi, np.median(urS[hi]), 2.2); Np = np.c_[np.ones(len(S)), np.full(len(S), 6.), np.where(m < 11.3, 1., 12.), np.where(red, 12., 1.)]
def prof(lm): y = (lm - LMG[0]) / 0.05; a = np.clip(y.astype(int), 0, len(LMG) - 2); f = (y - a)[..., None]; return TT[a] * (1 - f) + TT[a + 1] * f
ED = R_SUB / 1e3; NR = 3 if FILL else 5; O = np.zeros((len(S), 9, NS)); Or = np.zeros((len(S), 5, NS)); patch = np.zeros(len(S), int)
for sk in (0, 1):
    t = np.flatnonzero(south == bool(sk)); G_ = SKY[sk]; x = G_[0]; O[t] = run(G_, raR[t], de[S][t], z[S][t], chi[S][t], ED, LRg, prof(m[t][:, None] + np.log10(Np[t]))); tS = cKDTree(np.c_[x[0] * np.cos(np.radians(x[1])), x[1]]); need = NR * len(t); X = np.empty((0, 2)); bx = (raR[t].min(), raR[t].max(), np.sin(np.radians(de[S][t].min())), np.sin(np.radians(de[S][t].max())))
    while len(X) < need:
        y = np.c_[rng.uniform(bx[0], bx[1], need), np.degrees(np.arcsin(rng.uniform(bx[2], bx[3], need)))]; cnt = tS.query_ball_point(np.c_[y[:, 0] * np.cos(np.radians(y[:, 1])), y[:, 1]], 1 / 60, return_length=True, workers=4); X = np.r_[X, y[cnt >= 12]]
    for k in range(NR): Or[t] += run(G_, X[k * len(t):(k + 1) * len(t), 0], X[k * len(t):(k + 1) * len(t), 1], z[S][t], chi[S][t], ED)[:, :5]
    qq = np.quantile(raR[t], np.linspace(0, 1, 21)); patch[t] = 20 * sk + np.clip(np.searchsorted(qq, raR[t], side="right") - 1, 0, 19); say(f"sky {'NS'[sk]} done, lenses {len(t):,}")
O[:, :2] *= KG2SUN; Or[:, :2] *= KG2SUN; np.savez(os.path.join(W, f"gap1_sums_{TG}.npz"), O=O, Or=Or, NR=NR, mid=m, mD=m + .15, mK=m - .15, z=z[S], ur=urS, red=red, alone=al, app=app[S], patch=patch, Np=Np, KG2SUN=KG2SUN)
pb = [int(((m >= a) & (m < b_)).sum()) for a, b_ in zip(MB[:-1], MB[1:])]; json.dump(dict(KA1=dict(dev=dv, pass_=bool(ka1)), lenses=len(S), per_bin=pb, half_offset=off), open(os.path.join(HERE, f"gap1_stage_{TG}.json"), "w"), indent=1); say(f"lenses per bin {pb}"); open(os.path.join(HERE, f"gap1_stage_{TG}.out"), "w").write("\n".join(LOG) + "\n")
