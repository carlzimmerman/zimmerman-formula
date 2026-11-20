#!/usr/bin/env python3
"""SLS1 prep (no lensing statistic): per-lens catalogue properties for the 181,477 W10 lenses, matched by exact (ra, dec)
to KiDS DR4 bright + LePhare; SDSS spectroscopic-match count for the H3 feasibility gate.
Run from this folder: python3 sls1_prep.py -> sls1_lensprops.npz, sls1_prep.out"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
ln = np.load(os.path.join(DATA, "lr_lenses.npz"))
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); L = HL[1].data
ra = np.array(b["RAJ2000"], "f8"); dec = np.array(b["DECJ2000"], "f8")
key = {(a, d): i for i, (a, d) in enumerate(zip(ra, dec))}
idx = np.array([key[(a, d)] for a, d in zip(ln["ra"], ln["dec"])])
P(f"matched {len(idx):,} lenses, unique {len(np.unique(idx)):,}")
ur = np.array(L["MAG_ABS_u"] - L["MAG_ABS_r"], "f8")[idx]
gr = np.array(L["MAG_ABS_g"] - L["MAG_ABS_r"], "f8")[idx]
rK = np.array(L["MAG_ABS_r"] - L["MAG_ABS_Ks"], "f8")[idx]
Mr = np.array(L["MAG_ABS_r"], "f8")[idx]
mmed = np.array(L["MASS_MED"], "f8")[idx]; mbest = np.array(L["MASS_BEST"], "f8")[idx]
sfr = np.array(L["SFR_BEST"], "f8")[idx]
rmag = np.array(b["MAG_AUTO_CALIB"], "f8")[idx]
P(f"logM check (MASS_MED + 0.15 vs lr_lenses logM): max |diff| {np.nanmax(np.abs(mmed + 0.15 - ln['logM'])):.2e}")
P(f"typ vs (u-r > 2.0): agreement {np.mean((ur > 2.0).astype(int) == ln['typ']):.6f}")
P(f"sSFR finite fraction {np.mean(np.isfinite(sfr - mbest)):.4f}; SFR_BEST sentinel (<-90) fraction {np.mean(sfr < -90):.4f}")
# SDSS spectroscopic objects in the KiDS-N area (positions and z only; no dispersion column on disk)
sd = np.genfromtxt(os.path.join(REPO, "_external_data", "lam1_sdss_specobj_2026_11_03", "kidsn.csv"), delimiter=",", skip_header=2)
def uv(r, d):
    r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
t = cKDTree(uv(sd[:, 1], sd[:, 2])); dd, j = t.query(uv(ln["ra"], ln["dec"]), distance_upper_bound=np.radians(1 / 3600))
m = np.isfinite(dd)
hf = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
P(f"SDSS specObj within 1 arcsec: W10 {int(m.sum()):,}; host-free {int((m & hf).sum()):,} "
  f"(early {int((m & hf & (ln['typ'] == 1)).sum()):,}, late {int((m & hf & (ln['typ'] == 0)).sum()):,})")
np.savez(os.path.join(HERE, "sls1_lensprops.npz"), cat_idx=idx, ur=ur, gr=gr, rK=rK, Mr=Mr, sfr=sfr, mbest=mbest, rmag=rmag, sdss=m)
open(os.path.join(HERE, "sls1_prep.out"), "w").write("\n".join(OUT) + "\n")
