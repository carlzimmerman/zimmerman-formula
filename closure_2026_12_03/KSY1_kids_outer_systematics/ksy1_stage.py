#!/usr/bin/env python3
"""KSY1 staging (FROZEN_CRITERIA.md, origin 2905432260): CFG116's per-lens loop of the June KiDS estimator, verbatim in its
sources, background cut, weights and e_t / e_x conventions, binned in B21's 15 physical R bins (0.03-3 Mpc), over the
181,477 lenses of lr_lenses.npz and one random per lens (a source position, seed 20261203, carrying the lens's z and chi).
Checks K1 (first 2,000 lenses: CFG110's g_bar sums reproduced), K2 (planted 1/R profile recovered), K3 (patches = CFG96).
Checkpointed every 20,000 objects; SIGTERM saves and exits; rerun resumes.
  nice -n 17 python3 -I -B ksy1_stage.py   -> real_research/data/lensing_rar/ksy1_perlens_R.npz (git-ignored), ksy1_stage.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, time, signal, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D = os.path.join(REPO, "real_research", "data", "lensing_rar")
OUTF = os.path.join(D, "ksy1_perlens_R.npz"); CKPT = os.path.join(D, "ksy1_stage_ckpt.npz")
c = 2.998e8; G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; H0 = 70 * 1e3 / Mpc
T0 = time.time(); LOG = []
def say(s):
    s = f"[{time.time() - T0:7.1f} s] {s}"; print(s, flush=True); LOG.append(s)
def DC(z, n=2048):                     # agentK verbatim (as CFG110 / CFG116)
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c / H0) / Mpc
    return np.interp(z, zz, chi)
def patch_edges(ra, dec, npatch=50):   # agentK assign_patches, verbatim, also returning its edges
    south = dec < -15.0; ra_u = np.where(south, (ra + 180.0) % 360.0, ra); patch = np.zeros(len(ra), dtype=np.int64); off = 0; Q = []
    for m in (~south, south):
        npr = npatch // 2
        q = np.quantile(ra_u[m], np.linspace(0, 1, npr + 1)); q[0] -= 1e-6; q[-1] += 1e-6
        patch[m] = off + np.clip(np.searchsorted(q, ra_u[m], side='right') - 1, 0, npr - 1); Q.append(q); off += npr
    return patch, Q
def apply_edges(ra, dec, Q, npatch=50):
    south = dec < -15.0; ra_u = np.where(south, (ra + 180.0) % 360.0, ra); patch = np.zeros(len(ra), dtype=np.int64); off = 0
    for m, q in zip((~south, south), Q):
        npr = npatch // 2; patch[m] = off + np.clip(np.searchsorted(q, ra_u[m], side='right') - 1, 0, npr - 1); off += npr
    return patch

ln = np.load(os.path.join(D, 'lr_lenses.npz'))
F = os.path.join(D, 'KiDS_DR4.1_SOM_gold_WL_cat.fits')
h = fits.open(F, memmap=True); s = h[1].data
cols = {cc.name.upper(): cc.name for cc in h[1].columns}
def col(*names):
    for n in names:
        if n.upper() in cols: return np.array(s[cols[n.upper()]], dtype='f8')
    raise KeyError(names)
raS = col('RAJ2000', 'ALPHA_J2000', 'RA'); decS = col('DECJ2000', 'DELTA_J2000', 'DEC')
e1 = col('e1', 'BIAS_CORRECTED_E1'); e2 = col('e2', 'BIAS_CORRECTED_E2')
w = col('weight', 'RECAL_WEIGHT', 'LFWEIGHT'); zB = col('Z_B', 'ZB', 'Z_B_BPZ')
say(f"sources: {len(raS):,}")
treeS = cKDTree(np.c_[np.radians(raS), np.radians(decS)]); say("source tree built")
NL = len(ln['z']); NK = 2000
R_edges = np.logspace(np.log10(0.03), np.log10(3.0), 16)
gbar_edges = np.logspace(np.log10(1e-15), np.log10(5e-12), 16)
rng = np.random.default_rng(20261203); ridx = rng.integers(0, len(raS), NL)
OBJ_ra = np.concatenate([np.asarray(ln['ra'], 'f8'), raS[ridx]]); OBJ_dec = np.concatenate([np.asarray(ln['dec'], 'f8'), decS[ridx]])
OBJ_z = np.concatenate([ln['z'], ln['z']]); OBJ_chi = np.concatenate([ln['chi'], ln['chi']]); OBJ_M = np.concatenate([ln['Mgal'], ln['Mgal']])
NO = 2 * NL
KEYS = ("WGt", "WGx", "WW", "NN", "WR")
if os.path.exists(CKPT):
    ck = np.load(CKPT); A = {k: ck[k].copy() for k in KEYS}; K = {k: ck[k].copy() for k in ("WGg", "WWg", "NNg", "WGp", "WRp")}; start = int(ck["next"])
    assert np.array_equal(ck["ridx"], ridx); say(f"resumed at object {start:,}")
else:
    A = {k: np.zeros((NO, 15)) for k in KEYS}; K = {k: np.zeros((NK, 15)) for k in ("WGg", "WWg", "NNg", "WGp", "WRp")}; start = 0
def save_ckpt(nxt):
    np.savez(CKPT, next=nxt, ridx=ridx, **A, **K); say(f"checkpoint at object {nxt:,}")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
KG2SUN = (3.0857e16) ** 2 / Msun                                   # kg m^-2 -> Msun pc^-2 (478.8)
with np.errstate(divide="ignore", invalid="ignore"):
    gi = start
    while gi < NO:
        if STOP["flag"]: save_ckpt(gi); say("SIGTERM: stopped; rerun to resume"); sys.exit(3)
        rl, dl, zl_, chil_, Mg = OBJ_ra[gi], OBJ_dec[gi], OBJ_z[gi], OBJ_chi[gi], OBJ_M[gi]
        theta_max = 3.0 * (1 + zl_) / chil_
        ii = np.array(treeS.query_ball_point([np.radians(rl), np.radians(dl)], theta_max), dtype=int)
        if ii.size >= 5:
            ii = ii[zB[ii] > zl_ + 0.2]
        if ii.size >= 5:
            dra = (np.radians(raS[ii]) - np.radians(rl)) * np.cos(np.radians(dl)); dde = np.radians(decS[ii]) - np.radians(dl)
            R = np.hypot(dra, dde) * chil_ / (1 + zl_); phi = np.arctan2(dde, dra)
            et = -(e1[ii] * np.cos(2 * phi) - e2[ii] * np.sin(2 * phi)); ex = e1[ii] * np.sin(2 * phi) + e2[ii] * np.cos(2 * phi)
            chis = DC(zB[ii]); Dls = (chis - chil_) / (1 + zB[ii]); Dl = chil_ / (1 + zl_); Ds = chis / (1 + zB[ii])
            inv_sc = np.clip(4 * np.pi * G / (c ** 2) * (Dl * Mpc) * (Dls / Ds), 0, None)
            ww = w[ii] * inv_sc ** 2; den = np.where(inv_sc > 0, inv_sc, 1)
            k = np.digitize(R, R_edges) - 1; ok = (k >= 0) & (k < 15) & (inv_sc > 0); kk = k[ok]
            np.add.at(A["WGt"][gi], kk, (ww * et / den)[ok]); np.add.at(A["WGx"][gi], kk, (ww * ex / den)[ok])
            np.add.at(A["WW"][gi], kk, ww[ok]); np.add.at(A["NN"][gi], kk, 1); np.add.at(A["WR"][gi], kk, (ww * R)[ok])
            if gi < NK:                                             # K1: CFG110's g_bar sums; K2: planted 1/R profile
                gbar = G * Mg * Msun / (R * Mpc) ** 2; kg = np.digitize(gbar, gbar_edges) - 1; okg = (kg >= 0) & (kg < 15) & (inv_sc > 0)
                np.add.at(K["WGg"][gi], kg[okg], (ww * et / den)[okg]); np.add.at(K["WWg"][gi], kg[okg], ww[okg]); np.add.at(K["NNg"][gi], kg[okg], 1)
                dsp = (1.0 / R) / KG2SUN                            # 1 Msun/pc^2 x (R / 1 Mpc)^-1, in kg m^-2
                np.add.at(K["WGp"][gi], kk, (ww * (et + dsp * inv_sc) / den)[ok]); np.add.at(K["WRp"][gi], kk, (ww * (1.0 / R))[ok])
        gi += 1
        if gi % 20000 == 0:
            say(f"  objects {gi:,}/{NO:,}"); save_ckpt(gi)
say(f"  objects {NO:,}/{NO:,}")
patch, Q = patch_edges(np.asarray(ln['ra'], 'f8'), np.asarray(ln['dec'], 'f8')); rpatch = apply_edges(raS[ridx], decS[ridx], Q)
L = {k: A[k][:NL] for k in KEYS}; Rr = {"R" + k: A[k][NL:] for k in KEYS}
np.savez(OUTF, R_edges=R_edges, patch=patch, rpatch=rpatch, ridx=ridx, KG2SUN=KG2SUN, **L, **Rr, **K)
say(f"wrote {os.path.basename(OUTF)}")
# ---------------- checks K1-K3
res = {}
C110 = np.load(os.path.join(D, "cfg110_perlens.npz"))
d1 = max(float(np.max(np.abs(K[a] - C110[b][:NK]) / np.maximum(np.abs(C110[b][:NK]), 1e-300) * (np.abs(C110[b][:NK]) > 0))) for a, b in (("WGg", "WG"), ("WWg", "WW"), ("NNg", "NN")))
z1 = all(np.array_equal(K[a] == 0, C110[b][:NK] == 0) for a, b in (("WGg", "WG"), ("WWg", "WW"), ("NNg", "NN")))
res["K1"] = dict(max_rel=d1, zero_pattern_equal=bool(z1), pass_=bool(d1 <= 1e-10 and z1))
say(f"K1 first {NK:,} lenses: g_bar sums vs cfg110_perlens max rel {d1:.1e}, zero pattern equal {z1} -> {'PASS' if res['K1']['pass_'] else 'FAIL'}")
Wk = L["WW"][:NK]; m = Wk > 0
rec = (K["WGp"] - L["WGt"][:NK])[m] / Wk[m]; avg = K["WRp"][m] / Wk[m] / KG2SUN; mr = L["WR"][:NK][m] / Wk[m]
d2a = float(np.max(np.abs(rec / avg - 1))); d2b = float(np.max(np.abs(rec * KG2SUN / (1.0 / mr) - 1)))
res["K2"] = dict(exact_max_rel=d2a, vs_meanR_max_rel=d2b, pass_=bool(d2a <= 1e-8 and d2b <= 0.02))
say(f"K2 plant: recovered vs weight-averaged planted profile max rel {d2a:.1e}; vs profile at weighted mean R {d2b:.1e} -> {'PASS' if res['K2']['pass_'] else 'FAIL'}")
p96 = np.load(os.path.join(D, "cfg96_stack.npz"))["patch"]; e3 = bool(np.array_equal(p96, patch))
res["K3"] = dict(pass_=e3); say(f"K3 lens patches equal cfg96_stack['patch']: {e3} -> {'PASS' if e3 else 'FAIL'}")
nl_used = int((L["WW"].sum(1) > 0).sum()); nr_used = int((Rr["RWW"].sum(1) > 0).sum())
res["counts"] = dict(lenses=NL, lenses_with_pairs=nl_used, randoms_with_pairs=nr_used, sources=int(len(raS)))
say(f"objects with pairs: lenses {nl_used:,}, randoms {nr_used:,}")
json.dump(res, open(os.path.join(HERE, "ksy1_stage.json"), "w"), indent=1)
open(os.path.join(HERE, "ksy1_stage.out"), "w").write("\n".join(LOG) + "\n")
if os.path.exists(CKPT): os.remove(CKPT)
