#!/usr/bin/env python3
"""G13a gas-normalisation cross-check (2026-12-14). Information only; not a lane.

Question: is the eRASS1 catalogue MGAS500 (the record's gas normalisation for G13a, taken as
catalogue x 10^0.005 from GS4's pointed offset) consistent with pointed XMM gas at the same
physical radius?

Data (all on disk):
  real_research/data/erass1cl_primary_v3.2.fits   eRASS1 primary catalogue (MGAS500, R500, MATCH_NAME)
  real_research/data/xcop/<c>/<c>_fgas_profile.fits   X-COP cumulative gas profiles (RADIUS in R/R500, MGAS in Msun)
  real_research/data/xcop/xcop_r500_ettori2019.json   X-COP R500 (kpc)

For each X-COP cluster that has a MATCH_NAME in the eRASS1 catalogue, compare the catalogue
MGAS500 with X-COP's cumulative MGAS interpolated at the catalogue's R500 (same physical radius).
Prints log10(catalogue / X-COP) per cluster and the median. Also prints GS4's own matched-table
statistics (rebuild_2026_10_22/GS4_pointed_gas_offset/gs4_matched.csv): M3 rows split by how
(profile-read vs slope-converted).

No gate word is moved; kappa = 1/2, 5.41 and L* FITTED.
"""
import csv
import json
import math
import os
import statistics as st
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FITS = os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits")
XCOP = os.path.join(REPO, "real_research", "data", "xcop")
GS4 = os.path.join(REPO, "rebuild_2026_10_22", "GS4_pointed_gas_offset", "gs4_matched.csv")
PAIRS = [("A1644", "ABELL_A1644"), ("A3158", "ABELL_A3158"), ("A3266", "ABELL_A3266")]


def main():
    from astropy.io import fits
    import numpy as np

    h = fits.open(FITS)
    d = h[1].data
    xc = json.load(open(os.path.join(XCOP, "xcop_r500_ettori2019.json")))
    out = {}
    for c, key in PAIRS:
        idx = [i for i in range(len(d)) if key in str(d["MATCH_NAME"][i])]
        if len(idx) != 1:
            print(c, "catalogue matches", len(idx), "SKIP")
            continue
        i = idx[0]
        mg = float(d["MGAS500"][i]) * 1e11  # unit 10^11 Msun
        r5 = float(d["R500"][i])  # kpc
        z = float(d["BEST_Z"][i])
        kt = float(d["KT"][i])
        g = fits.open(os.path.join(XCOP, c, c + "_fgas_profile.fits"))[1].data
        R = np.asarray(g["RADIUS"], float)
        M = np.asarray(g["MGAS"], float)
        r5x = float(xc[c]["R500"]) * 1000.0
        ratio = r5 / r5x
        m_at = float(np.interp(ratio, R, M))
        dd = math.log10(mg / m_at)
        out[c] = dict(z=z, kt=kt, r5_cat=r5, r5_xcop=r5x, ratio=ratio, mg_cat=mg, mg_xcop=m_at, log10_cat_over_xcop=dd)
        print("%s  z %.4f  kT %.2f  R500 cat %.0f kpc  X-COP %.0f kpc (ratio %.3f)  cat MGAS500 %.3e  X-COP MGAS(at cat R500) %.3e  log10(cat/XCOP) %+.3f"
              % (c, z, kt, r5, r5x, ratio, mg, m_at, dd))
    if out:
        vals = [v["log10_cat_over_xcop"] for v in out.values()]
        print("median log10(cat/XCOP) %+.3f over %d clusters" % (st.median(vals), len(vals)))

    # GS4's own matched table: M3 rows by 'how'
    if os.path.exists(GS4):
        rows = list(csv.DictReader(open(GS4)))
        def f(r, k):
            try:
                return float(r[k])
            except Exception:
                return None
        inr = [r for r in rows if f(r, "lgM") is not None and 13.6435 <= f(r, "lgM") <= 14.748]
        m3 = [r for r in inr if f(r, "lgM") >= 14.3784]
        for lab, sel in [("in-range", inr), ("M3", m3),
                         ("M3 profile-read", [r for r in m3 if r["how"] == "profile"]),
                         ("M3 slope-converted", [r for r in m3 if r["how"] == "slope"])]:
            ds = [f(r, "d") for r in sel if f(r, "d") is not None]
            if ds:
                print("GS4 %-20s N %2d  median %+.3f  rms %.3f" % (lab, len(ds), st.median(ds), st.pstdev(ds)))
    print("Information only: no gate word moves; kappa = 1/2, 5.41 and L* FITTED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
