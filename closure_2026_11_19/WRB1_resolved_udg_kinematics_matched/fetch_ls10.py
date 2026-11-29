#!/usr/bin/env python3
"""WRB1 A1.1 fetcher: for WALLABY PDR2 kinematic models without an SGA-2020 counterpart, download the Legacy Surveys DR10
south Tractor brick that contains the kinematic centre, keep the sources within 60 arcsec (small CSV), delete the brick.
Output: _external_data/wrb1/ls10/ls10_counterparts.csv.  Resumable."""
import os, csv, math, subprocess, sys
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
EXT = os.path.join(REPO, "_external_data", "wrb1"); L10 = os.path.join(EXT, "ls10")
BR = fits.open(os.path.join(L10, "survey-bricks-dr10-south.fits.gz"))[1].data
EL = fits.open(os.path.join(EXT, "sga", "SGA-2020.fits"), memmap=True)["ELLIPSE"].data
sra = np.asarray(EL["RA"], float); sdec = np.asarray(EL["DEC"], float)
def sep(ra1, d1, ra2, d2):
    return np.degrees(np.arccos(np.clip(np.sin(np.radians(d1)) * np.sin(np.radians(d2)) + np.cos(np.radians(d1)) * np.cos(np.radians(d2)) * np.cos(np.radians(ra2 - ra1)), -1, 1))) * 3600
OUTF = os.path.join(L10, "ls10_counterparts.csv")
done = set()
if os.path.exists(OUTF):
    for r in csv.DictReader(open(OUTF)): done.add(r["wname"])
cols = ["RA", "DEC", "TYPE", "FLUX_G", "FLUX_R", "FLUX_Z", "MW_TRANSMISSION_G", "MW_TRANSMISSION_R", "SHAPE_R", "SHAPE_E1", "SHAPE_E2", "SERSIC", "FRACFLUX_R", "BRICK_PRIMARY"]
new = not os.path.exists(OUTF)
fh = open(OUTF, "a", newline=""); w = csv.writer(fh)
if new: w.writerow(["wname", "brick", "sep_arcsec"] + cols)
KIN = list(csv.DictReader(open(os.path.join(EXT, "AS102.wallaby_pdr2_kinematic_models_v01.csv"))))
for k in KIN:
    ra, dec = float(k["ra_model"]), float(k["dec_model"])
    if k["name"] in done: continue
    m = np.abs(sdec - dec) < 0.02
    if m.any() and sep(ra, dec, sra[m], sdec[m]).min() <= 30: continue
    ib = np.where((BR["ra1"] <= ra) & (BR["ra2"] > ra) & (BR["dec1"] <= dec) & (BR["dec2"] > dec))[0]
    if len(ib) == 0:
        w.writerow([k["name"], "NONE", ""] + [""] * len(cols)); fh.flush(); print(k["name"], "no brick", flush=True); continue
    bn = BR["brickname"][ib[0]]; bn = bn.decode() if isinstance(bn, bytes) else bn
    url = f"https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/{bn[:3]}/tractor-{bn}.fits"
    tmp = os.path.join(L10, f"tmp_{bn}.fits")
    rc = subprocess.run(["curl", "-s", "-f", "-m", "600", "-o", tmp, url]).returncode
    if rc != 0 or not os.path.exists(tmp):
        w.writerow([k["name"], bn, "FAIL"] + [""] * len(cols)); fh.flush(); print(k["name"], bn, "download fail", flush=True); continue
    t = fits.open(tmp)[1].data
    s = sep(ra, dec, np.asarray(t["ra"], float), np.asarray(t["dec"], float))
    ix = np.where(s <= 60)[0]
    for j in ix:
        w.writerow([k["name"], bn, f"{s[j]:.2f}"] + [(t[c.lower()][j].decode() if isinstance(t[c.lower()][j], bytes) else t[c.lower()][j]) for c in cols])
    if len(ix) == 0: w.writerow([k["name"], bn, "EMPTY"] + [""] * len(cols))
    fh.flush(); os.remove(tmp)
    print(k["name"], bn, len(ix), flush=True)
fh.close()
