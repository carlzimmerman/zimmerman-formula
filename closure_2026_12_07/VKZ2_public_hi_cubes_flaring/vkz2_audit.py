"""VKZ2 stage 1: beam along the galaxy minor axis (b_z) for public edge-on HALOGAS cubes, A1-A6 tally.

Usage: python3 -I vkz2_audit.py <cache_dir>
<cache_dir> holds (outside git): halogas_zenodo.json (Zenodo API record 3715549), hdr/<name>-{HR,LR}-cube.fits.hdr
(first 28800 bytes of each cube, an HTTP range read), mom0/<name>-HR_mom0m.fits (HALOGAS moment-0 maps, used only
to measure the HI major-axis PA when no cited PA could be fetched: CDS and HyperLEDA refused queries on 2026-12-07).
Writes vkz2_audit.json next to this script. No cube is read beyond its header.
"""
import json, math, os, sys
import numpy as np
from astropy.io import fits

CACHE = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))

# name in HALOGAS DR1 -> (SPARC id or None, D Mpc, D source, i deg, i source)
# SPARC values from SPARC_Lelli2016c.mrt; others from Heald+2011 (arXiv 1012.0816) Table 1 (d_best, i).
GAL = {
    "NGC0891": ("NGC0891", 9.91, "SPARC", 90.0, "SPARC"),
    "UGC4278": ("UGC04278", 9.51, "SPARC", 90.0, "SPARC"),   # = IC 2233
    "NGC5023": ("UGC08286", 6.50, "SPARC", 90.0, "SPARC"),   # = UGC 8286
    "NGC5229": ("UGC08550", 6.70, "SPARC", 90.0, "SPARC"),   # = UGC 8550
    "NGC4244": (None, 4.4, "Heald+2011 T1", 90.0, "Heald+2011 T1"),
    "NGC4565": (None, 10.8, "Heald+2011 T1", 90.0, "Heald+2011 T1"),
    "NGC4631": (None, 7.6, "Heald+2011 T1", 85.0, "Heald+2011 T1"),
    "UGC7774": (None, 24.4, "Heald+2011 T1", 90.0, "Heald+2011 T1"),
    "UGC2082": (None, 14.4, "Heald+2011 T1", 89.0, "Heald+2011 T1"),
}
BZ_LINE, BZ_MARG = 1.0, 2.0      # kpc (A2)
CHAN_LINE = 10.0                 # km/s (A4)
SIZE_LINE = 4e9                  # bytes (A6)


def header(path):
    b = open(path, "rb").read().decode("ascii", "replace")
    h = {}
    for i in range(0, len(b), 80):
        c = b[i:i + 80]
        k = c[:8].strip()
        if k == "END":
            break
        if c[8:10] == "= ":
            v = c[10:].split("/")[0].strip().strip("'").strip()
            h.setdefault(k, v)
    return h


def pa_from_mom0(path, frac=0.2):
    """Flux-weighted second-moment PA (deg E of N) of pixels above frac x peak, in sky orientation."""
    with fits.open(path) as f:
        d = np.squeeze(f[0].data).astype(float)
        hd = f[0].header
    for k in ("CROTA1", "CROTA2", "PC1_2", "PC2_1", "CD1_2", "CD2_1"):
        if float(hd.get(k, 0.0) or 0.0) != 0.0:
            raise SystemExit(f"rotated pixel grid in {path}: {k}")
    d[~np.isfinite(d)] = 0.0
    m = d > frac * np.nanmax(d)
    y, x = np.nonzero(m)
    w = d[m]
    sx = float(hd["CDELT1"]) / abs(float(hd["CDELT1"]))   # -1: RA (east) increases to the left
    sy = float(hd["CDELT2"]) / abs(float(hd["CDELT2"]))
    e = sx * (x - np.average(x, weights=w))                # east offset (CDELT1 < 0: east is -x)
    n = sy * (y - np.average(y, weights=w))                # north offset
    cee, cnn, cen = np.average(e * e, weights=w), np.average(n * n, weights=w), np.average(e * n, weights=w)
    ang = 0.5 * math.degrees(math.atan2(2 * cen, cnn - cee))  # angle from north toward east
    axr = math.sqrt(max(np.linalg.eigvalsh([[cee, cen], [cen, cnn]]))) / math.sqrt(max(1e-12, min(np.linalg.eigvalsh([[cee, cen], [cen, cnn]]))))
    return ang % 180.0, axr


def theta_along(bmaj, bmin, bpa, phi):
    """Gaussian-beam FWHM along position angle phi (all deg; bmaj/bmin arcsec)."""
    dp = math.radians(phi - bpa)
    return bmaj * bmin / math.sqrt((bmin * math.cos(dp)) ** 2 + (bmaj * math.sin(dp)) ** 2)


def main():
    z = json.load(open(os.path.join(CACHE, "halogas_zenodo.json")))
    sizes = {f["key"]: f["size"] for f in z["files"]}
    rows = []
    for g, (sp, D, Ds, inc, isrc) in GAL.items():
        pa, axr = pa_from_mom0(os.path.join(CACHE, "mom0", f"{g}-HR_mom0m.fits"))
        best = None
        for res in ("HR", "LR"):
            h = header(os.path.join(CACHE, "hdr", f"{g}-{res}-cube.fits.hdr"))
            bmaj, bmin, bpa = float(h["BMAJ"]) * 3600, float(h["BMIN"]) * 3600, float(h["BPA"])
            chan = abs(float(h["CDELT3"])) / 1000.0
            th = theta_along(bmaj, bmin, bpa, pa + 90.0)
            bz = D * 1e3 * math.radians(th / 3600.0)
            r = dict(res=res, file=f"{g}-{res}-cube.fits", size_bytes=sizes[f"{g}-{res}-cube.fits"],
                     bmaj_arcsec=round(bmaj, 2), bmin_arcsec=round(bmin, 2), bpa_deg=round(bpa, 2),
                     chan_kms=round(chan, 3), naxis=[int(h["NAXIS1"]), int(h["NAXIS2"]), int(h["NAXIS3"])],
                     theta_z_arcsec=round(th, 2), b_z_kpc=round(bz, 3),
                     b_z_conservative_bmaj_kpc=round(D * 1e3 * math.radians(bmaj / 3600.0), 3))
            if best is None or r["b_z_kpc"] < best["b_z_kpc"]:
                best = r
        A1 = True                                     # Zenodo listing, CC-BY-4.0, no registration
        A2 = best["b_z_kpc"] <= BZ_LINE
        A2m = (not A2) and best["b_z_kpc"] <= BZ_MARG
        A3 = inc >= 85.0
        A4 = best["chan_kms"] <= CHAN_LINE
        A5 = sp is not None                           # SPARC rotmod; non-SPARC: no machine-readable RC+baryons found
        A6 = best["size_bytes"] <= SIZE_LINE
        ok = all([A1, A2, A3, A4, A5, A6])
        rows.append(dict(halogas=g, sparc=sp, D_Mpc=D, D_src=Ds, inc_deg=inc, inc_src=isrc,
                         pa_hi_deg_mom0=round(pa, 1), mom0_axis_ratio=round(axr, 1), best=best,
                         A1=A1, A2=A2, A2_marginal=A2m, A3=A3, A4=A4, A5=A5, A6=A6, AVAILABLE=ok))
    n = sum(r["AVAILABLE"] for r in rows)
    out = dict(lane="VKZ2", stage=1, n_available_halogas=n, rows=rows)
    json.dump(out, open(os.path.join(HERE, "vkz2_audit.json"), "w"), indent=1)
    for r in rows:
        b = r["best"]
        print(f"{r['halogas']:8s} {str(r['sparc']):9s} D={r['D_Mpc']:5.2f} i={r['inc_deg']:4.1f} PA={r['pa_hi_deg_mom0']:6.1f} "
              f"q={r['mom0_axis_ratio']:5.1f} {b['res']} beam {b['bmaj_arcsec']:.1f}x{b['bmin_arcsec']:.1f}@{b['bpa_deg']:.0f} "
              f"th_z={b['theta_z_arcsec']:.1f}\" b_z={b['b_z_kpc']:.2f} (bmaj {b['b_z_conservative_bmaj_kpc']:.2f}) kpc "
              f"ch={b['chan_kms']:.2f} {b['size_bytes']/1e6:.0f}MB "
              f"A2={'Y' if r['A2'] else ('M' if r['A2_marginal'] else 'N')} A5={'Y' if r['A5'] else 'N'} -> {'AVAILABLE' if r['AVAILABLE'] else '-'}")
    print("N_AVAILABLE (HALOGAS) =", n)


if __name__ == "__main__":
    main()
