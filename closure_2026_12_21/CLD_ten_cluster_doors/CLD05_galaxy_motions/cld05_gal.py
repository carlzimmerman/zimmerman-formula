#!/usr/bin/env python3
"""CLD05 step 2: one redshift list from DESI DR1 (group table, measured redshifts only: flag 0, and flag -1 = SDSS main sample) and SDSS DR17 (SpecObj, class GALAXY, zWarning 0; z < 0.2,
and z < 0.6 inside the KiDS boxes). Pairs within 1.5 arcsec are one galaxy: DESI flag 0 first, then SDSS DR17, then flag -1. Counts only, no velocity width.
    python3 -I cld05_gal.py SCRATCHDIR   -> SCRATCHDIR/gal.npz (not in the repository), cld05_gal.out"""
import glob, os, sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = HERE.split("/closure_2026_12_21")[0]; SC = sys.argv[1]; LOG = []; TOL = np.radians(1.5 / 3600)
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def xyz(ra, de): a, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
g = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
D = {k: np.asarray(g[n], float) for k, n in (("ra", "RA"), ("dec", "DEC"), ("z", "Z"), ("mag", "APP_MAG_R"), ("Mr", "ABS_MAG_R"), ("gr", "G_R"), ("lm", "LOGMSTAR"))}; D["fl"] = np.asarray(g["Z_ASSIGNED_FLAG"]).astype(int); D["q"] = np.asarray(g["QUIESCENT"]).astype(float)
S = []
for f in sorted(glob.glob(os.path.join(REPO, "_external_data", "lam1_sdss_specobj_2026_11_03", "*.csv"))): a = np.loadtxt(f, delimiter=",", skiprows=2, usecols=(1, 2, 3), ndmin=2); S.append(np.c_[a, np.full(len(a), "kidsn" in f)])
S = np.vstack(S); S = S[S[:, 2] > 0.005]; t = cKDTree(xyz(S[:, 0], S[:, 1])); pr = t.query_pairs(TOL, output_type="ndarray"); keep = np.ones(len(S), bool); keep[np.maximum(pr[:, 0], pr[:, 1])] = False; P("SDSS rows", len(S), "after removing repeats", keep.sum()); S = S[keep]
sp0, spm = D["fl"] == 0, D["fl"] == -1; X0 = xyz(D["ra"], D["dec"]); ts = cKDTree(xyz(S[:, 0], S[:, 1]))
d0, i0 = ts.query(X0[sp0], distance_upper_bound=TOL); dup = np.zeros(len(S), bool); dup[i0[np.isfinite(d0)]] = True          # SDSS rows that DESI measured itself
dm, im = ts.query(X0[spm], distance_upper_bound=TOL); hasS = np.isfinite(dm); P("DESI flag 0", sp0.sum(), "| flag -1", spm.sum(), "of which in SDSS DR17", hasS.sum(), "| SDSS rows measured by DESI too", dup.sum())
ix = {}; prop = np.full((len(S), 5), np.nan); jm = np.where(spm)[0][hasS]; prop[im[hasS]] = np.c_[D["mag"], D["Mr"], D["gr"], D["lm"], D["q"]][jm]          # photometry for SDSS rows that sit in the DESI table as flag -1
oth = (~sp0) & (~spm); do, io = ts.query(X0[oth], distance_upper_bound=TOL); ho = np.isfinite(do); jo = np.where(oth)[0][ho]; prop[io[ho]] = np.c_[D["mag"], D["Mr"], D["gr"], D["lm"], D["q"]][jo]; bad = np.zeros(len(S), bool); bad[io[ho]] = np.abs(D["z"][jo] - S[io[ho], 2]) > 0.003
prop[bad, 1] = np.nan; prop[bad, 3:] = np.nan          # luminosity and mass were computed at a wrong (assigned) redshift
a = np.where(sp0)[0]; b = np.where(spm)[0][~hasS]; s = np.where(~dup)[0]
out = dict(ra=np.r_[D["ra"][a], D["ra"][b], S[s, 0]], dec=np.r_[D["dec"][a], D["dec"][b], S[s, 1]], z=np.r_[D["z"][a], D["z"][b], S[s, 2]], src=np.r_[np.zeros(len(a)), np.full(len(b), 1), np.where(S[s, 3] == 1, 3, 2)].astype(int))
for k, j in (("mag", 0), ("Mr", 1), ("gr", 2), ("lm", 3), ("q", 4)): out[k] = np.r_[D[k][a], D[k][b], prop[s, j]]
P("merged list", len(out["z"]), {n: int((out["src"] == i).sum()) for i, n in enumerate(("DESI", "flag -1 only", "SDSS z<0.2", "SDSS KiDS boxes"))}, "with DESI photometry", int(np.isfinite(out["mag"]).sum()))
np.savez(os.path.join(SC, "gal.npz"), **out); np.savez(os.path.join(SC, "targets.npz"), ra=D["ra"], dec=D["dec"], fl=D["fl"], z=D["z"], mag=D["mag"]); open(os.path.join(HERE, "cld05_gal.out"), "w").write("\n".join(LOG) + "\n")
