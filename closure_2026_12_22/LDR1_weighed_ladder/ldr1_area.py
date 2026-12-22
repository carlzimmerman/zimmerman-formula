#!/usr/bin/env python3
"""LDR1/LDR2: the sky area of the DESI DR1 BGS group catalogue, measured four ways (counts and places only, no speed). WFI2's library, used for the simulated halos here, takes 3833 square degrees. python3 -W ignore -B ldr1_area.py -> ldr1_area.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; sys.dont_write_bytecode = True
import numpy as np; from scipy.spatial import cKDTree; from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); O = []; P = lambda s: (print(s, flush=True), O.append(s))
D = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de, z, ap, fl = [np.array(D[k]).astype(float) for k in ("RA", "DEC", "Z", "APP_MAG_R", "Z_ASSIGNED_FLAG")]
unit = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]; FULL = 129600 / np.pi; P(__doc__.split("python3")[0]); P(f"galaxies {len(ra):,}, faintest r {np.percentile(ap, 99.9):.2f}, columns " + " ".join(D.columns.names))
T = cKDTree(unit(ra, de)); rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 314); s = rng.uniform(np.sin(np.radians(de.min() - .3)), np.sin(np.radians(min(de.max() + .3, 90))), 300000); band = FULL * (s.max() - s.min()) / 2; p = unit(rng.uniform(0, 360, len(s)), np.degrees(np.arcsin(s)))
for r in (4., 6., 10., 15.):
    a = np.pi * (r / 60) ** 2; n = T.query_ball_point(p, 2 * np.sin(np.radians(r / 60) / 2), return_length=True); any_ = (n > 0).mean() * band
    full = np.median(T.query_ball_point(unit(ra, de)[rng.integers(0, len(ra), 20000)], 2 * np.sin(np.radians(30. / 60) / 2), return_length=True)) / (np.pi * .25)      # typical density within half a degree of a galaxy
    P(f"1. random points, {r:.0f} arcmin: any galaxy {any_:.0f}, at least 0.2 / 0.5 of the typical density {(n > .2 * full * a).mean() * band:.0f} / {(n > .5 * full * a).mean() * band:.0f}; smoothed area sum(min(n / typical, 1)) {np.minimum(n / (full * a), 1).mean() * band:.0f}")
q = rng.integers(0, len(ra), 20000); n = T.query_ball_point(unit(ra[q], de[q]), 2 * np.sin(np.radians(.5) / 2), return_length=True) / (np.pi * .25); P(f"2. all galaxies over the typical density round a galaxy: {len(ra) / np.median(n):.0f} (median {np.median(n):.0f} per square degree), over the upper quarter's {len(ra) / np.percentile(n, 75):.0f} ({np.percentile(n, 75):.0f})")
P(f"3. all galaxies with r below 19.5 over the published target density of the bright survey, about 860 per square degree (Hahn et al. 2023): {(ap < 19.5).sum() / 860:.0f}")
for k in ("VMAX", "V_MAX", "Vmax"):
    if k in D.columns.names: v = np.array(D[k]).astype(float); v = v[np.isfinite(v) & (v > 0)]; P(f"4. VMAX: largest {v.max():.4g}, 99.9 per cent {np.percentile(v, 99.9):.4g}, median {np.median(v):.4g}")
open(os.path.join(HERE, "ldr1_area.out"), "w").write("\n".join(O) + "\n")
