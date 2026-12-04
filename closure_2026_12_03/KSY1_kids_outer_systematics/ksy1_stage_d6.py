#!/usr/bin/env python3
"""KSY1 DEPARTURES D6 (randoms on uniform sky points). Copy of ksy1_stage.py for randoms only (FROZEN_CRITERIA.md, origin 2905432260): CFG116's per-lens loop of the June KiDS estimator, verbatim in its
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
OUTF = os.path.join(D, "ksy1_randoms_uniform_R.npz"); CKPT = os.path.join(D, "ksy1_stage_d6_ckpt.npz")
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
NL = len(ln['z'])
# D6: uniform points on the sphere over each KiDS region's lens extent (RA unwrapped for KiDS-S, as the patches do),
# kept if a source lies within 1 arcmin (inside the source footprint and outside masked holes); the first NL accepted,
# in draw order, take lens i's z and chi by index. Uncorrelated with galaxy positions by construction.
R_edges = np.logspace(np.log10(0.03), np.log10(3.0), 16)
lra = np.asarray(ln['ra'], 'f8'); ldec = np.asarray(ln['dec'], 'f8'); south = ldec < -15.0; lra_u = np.where(south, (lra + 180.0) % 360.0, lra)
rng = np.random.default_rng(20261204); acc_ra, acc_dec = [], []; frac_s = south.mean(); tries = 0
while sum(len(a) for a in acc_ra) < NL:
    n = 400000; tries += n; reg_s = rng.random(n) < frac_s; ra = np.empty(n); dec = np.empty(n)
    for m, sel in ((reg_s, south), (~reg_s, ~south)):
        k = int(m.sum()); r0, r1 = lra_u[sel].min(), lra_u[sel].max(); d0, d1 = ldec[sel].min(), ldec[sel].max()
        u = rng.uniform(np.sin(np.radians(d0)), np.sin(np.radians(d1)), k); dec[m] = np.degrees(np.arcsin(u)); ra_u = rng.uniform(r0, r1, k)
        ra[m] = (ra_u - 180.0) % 360.0 if sel is south else ra_u
    d, _ = treeS.query(np.c_[np.radians(ra), np.radians(dec)], k=1, distance_upper_bound=np.radians(1.0 / 60.0))
    ok = np.isfinite(d); acc_ra.append(ra[ok]); acc_dec.append(dec[ok])
RRA = np.concatenate(acc_ra)[:NL]; RDE = np.concatenate(acc_dec)[:NL]
say(f"uniform randoms: drew {tries:,}, accepted {sum(len(a) for a in acc_ra):,}; kept {NL:,}")
KEYS = ("WGt", "WGx", "WW", "NN", "WR")
if os.path.exists(CKPT):
    ck = np.load(CKPT); A = {k: ck[k].copy() for k in KEYS}; start = int(ck["next"]); assert np.array_equal(ck["RRA"], RRA); say(f"resumed at {start:,}")
else:
    A = {k: np.zeros((NL, 15)) for k in KEYS}; start = 0
def save_ckpt(nxt):
    tmp = CKPT + ".tmp.npz"; np.savez(tmp, next=nxt, RRA=RRA, **A); os.replace(tmp, CKPT); say(f"checkpoint at {nxt:,}")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
KG2SUN = (3.0857e16) ** 2 / Msun
with np.errstate(divide="ignore", invalid="ignore"):
    gi = start
    while gi < NL:
        if STOP["flag"]: save_ckpt(gi); say("SIGTERM: stopped; rerun to resume"); sys.exit(3)
        rl, dl, zl_, chil_ = RRA[gi], RDE[gi], ln['z'][gi], ln['chi'][gi]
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
        gi += 1
        if gi % 20000 == 0: say(f"  randoms {gi:,}/{NL:,}"); save_ckpt(gi)
patch, Q = patch_edges(lra, ldec); upatch = apply_edges(RRA, RDE, Q)
np.savez(OUTF, R_edges=R_edges, upatch=upatch, RRA=RRA, RDE=RDE, KG2SUN=KG2SUN, **{"U" + k: A[k] for k in KEYS})
say(f"wrote {os.path.basename(OUTF)}; randoms with pairs {int((A['WW'].sum(1) > 0).sum()):,}")
open(os.path.join(HERE, "ksy1_stage_d6.out"), "w").write("\n".join(LOG) + "\n")
if os.path.exists(CKPT): os.remove(CKPT)
