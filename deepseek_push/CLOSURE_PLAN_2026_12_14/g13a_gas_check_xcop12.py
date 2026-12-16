#!/usr/bin/env python3
"""G13a gas-normalisation cross-check, extended to all 12 X-COP clusters (2026-12-14).
Information only; not a lane. Extension of g13a_gas_check.py (which used only the 3 clusters
whose MATCH_NAME contains the Abell key).

For every X-COP cluster (RA/Dec from _external_data/xcop_thermo_2026_11_02/<c>/<c>_temperature.fits),
match the eRASS1 primary catalogue (real_research/data/erass1cl_primary_v3.2.fits) by position
(< 3 arcmin) and redshift (|dz| < 0.02), and compare:
  - catalogue MGAS500 (unit 10^11 Msun) with X-COP cumulative MGAS at the CATALOGUE R500
    (radius in R/R500 units: r = R500_cat / R500_xcop), and at X-COP's own R500 (R=1);
  - the catalogue's own R500 with X-COP's R500 (ratio);
  - the catalogue tercile of MGAS500 (M3 >= 1.73e13, M2 7.37e12..1.73e13, M1 < 7.37e12).

Prints per-cluster rows and medians (all matches; M3 matches only). No gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, statistics as st, sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FITS = os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits")
XCOP = os.path.join(REPO, "real_research", "data", "xcop")
TH = os.path.join(REPO, "_external_data", "xcop_thermo_2026_11_02")
CLUSTERS = ["A85", "A644", "A1644", "A1795", "A2029", "A2142", "A2255", "A2319",
            "A3158", "A3266", "RXC1825", "ZW1215"]
M3_EDGE = 1.73e13
M2_EDGE = 7.37e12


def main():
    from astropy.io import fits
    import numpy as np

    d = fits.open(FITS)[1].data
    ra = np.asarray(d["RA"], float); dec = np.asarray(d["DEC"], float)
    zc = np.asarray(d["BEST_Z"], float); r5c = np.asarray(d["R500"], float)
    mgc = np.asarray(d["MGAS500"], float) * 1e11
    xcj = json.load(open(os.path.join(XCOP, "xcop_r500_ettori2019.json")))

    rows = []
    for c in CLUSTERS:
        h = fits.open(os.path.join(TH, c, c + "_temperature.fits"))[1].header
        ra0, dec0 = float(h["RA"]), float(h["DEC"])
        zx = float(xcj[c]["z"]) if c in xcj else float("nan")
        # angular separation (deg)
        dra = (ra - ra0) * np.cos(np.radians(dec0))
        sep = np.hypot(dra, dec - dec0) * 60.0  # arcmin
        ok = np.isfinite(zc) & (np.abs(zc - zx) < 0.02)
        cand = np.where(ok & (sep < 3.0))[0]
        if len(cand) == 0:
            print(f"{c:8s} z {zx:.4f}  NO CATALOGUE MATCH within 3 arcmin + |dz|<0.02  (nearest sep {sep[ok].min() if ok.any() else float('nan'):.2f}')")
            continue
        i = cand[np.argmin(sep[cand])]
        if len(cand) > 1:
            print(f"{c:8s} note: {len(cand)} candidates within 3 arcmin; nearest kept (sep {sep[i]:.2f}')")
        g = fits.open(os.path.join(XCOP, c, c + "_fgas_profile.fits"))[1].data
        R = np.asarray(g["RADIUS"], float); M = np.asarray(g["MGAS"], float)
        r5x = float(xcj[c]["R500"]) * 1000.0 if c in xcj else float("nan")
        ratio = float(r5c[i]) / r5x
        m_at_ratio = float(np.interp(ratio, R, M))
        m_at_1 = float(np.interp(1.0, R, M))
        dd = math.log10(mgc[i] / m_at_ratio)
        dd1 = math.log10(mgc[i] / m_at_1)
        terc = "M3" if mgc[i] >= M3_EDGE else ("M2" if mgc[i] >= M2_EDGE else "M1")
        rows.append(dict(c=c, terc=terc, z=float(zc[i]), kt=float(d["KT"][i]), r5c=float(r5c[i]),
                         r5x=r5x, ratio=ratio, mgc=float(mgc[i]), mxc=m_at_ratio, dd=dd, dd1=dd1,
                         sep_arcmin=float(sep[i])))
        print(f"{c:8s} {terc}  z {float(zc[i]):.4f}  kT {float(d['KT'][i]):.2f}  R500 cat {float(r5c[i]):.0f} / X-COP {r5x:.0f} kpc (ratio {ratio:.3f})  "
              f"cat MGAS500 {mgc[i]:.3e}  X-COP MGAS(cat R500) {m_at_ratio:.3e}  log10(cat/XCOP) {dd:+.3f}  [at R=1: {dd1:+.3f}]  sep {sep[i]:.2f}'")

    for lab, sel in [("all matches", rows), ("M3 matches", [r for r in rows if r["terc"] == "M3"]),
                     ("M1/M2 matches", [r for r in rows if r["terc"] != "M3"])]:
        if sel:
            v = [r["dd"] for r in sel]; v1 = [r["dd1"] for r in sel]
            print(f"MEDIAN {lab:14s} N {len(sel):2d}  log10(cat/XCOP) at cat R500 {st.median(v):+.3f} (rms {st.pstdev(v):.3f})  "
                  f"at X-COP R500 {st.median(v1):+.3f}  mean ratio R500 {sum(r['ratio'] for r in sel)/len(sel):.3f}")
    print("Information only: no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
