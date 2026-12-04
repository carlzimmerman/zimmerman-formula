#!/usr/bin/env python3
"""MWD1: where G1' fails, by Galactocentric radius (INFORMATION ONLY, after G1' read FAIL at Zhang parallax < 0.1 mas;
changes no gate and no word). Positions only: R from ra, dec and d = 1 / w_Z in SB1's frame, with the positional disc
cuts of section 3 item 5 ([Fe/H] flag, |z| < 1 kpc or |z| / R < tan 6 deg, within +-30 deg of the Sun-centre line,
R > 6 kpc). The |v_z| < 100 km/s cut needs a velocity and is not applied. No velocity column is read.

Per 1 kpc R bin: stars, the share with w_Z < 0.1 mas, and the median (corrected DR4 parallax x d) with no cut on the
DR4 parallax (G1' as A2 defines it). A median above 1 means Zhang's distance is longer than DR4's parallax says.
"""
import importlib.util, math, os, sys, types
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mwd1_run", os.path.join(HERE, "mwd1_run.py"))
M = importlib.util.module_from_spec(spec); argv = sys.argv; sys.argv = [argv[0]]; spec.loader.exec_module(M); sys.argv = argv


def main():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    P = M.Log("g1a_info"); M.header(P, "G1' by Galactocentric radius (INFORMATION ONLY, after G1' read FAIL; positions only; no word changes)")
    a = types.SimpleNamespace(work_dir=os.path.join(M.EXT, "mwd1_work"))
    X, p = M.load_xmatch(a); P(f"input {M.tagf(p)}")
    T, seq = M.sample_from_xmatch(X)
    pc = T["parallax"] - T["tentative_parallax_bias"]; wz = T["z_w"]
    c = SkyCoord(ra=T["ra"] * u.deg, dec=T["dec"] * u.deg, distance=(1.0 / wz) * u.kpc, frame="icrs").transform_to(M.frame())
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc); R = np.hypot(x, y); phi = np.arctan2(y, x)
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
    pos = T["chem"] & ((np.abs(z) < M.ZMAX) | (np.abs(z) / R < M.TAN6)) & (dphi < M.WEDGE) & (R > M.RMIN)
    ok = pos & np.isfinite(pc) & np.isfinite(T["parallax_error"])
    P(f"positional disc sample (no |v_z| cut): {int(pos.sum())}; with a finite corrected parallax: {int(ok.sum())}")
    rows = []
    for lo in range(6, 30):
        k = ok & (R >= lo) & (R < lo + 1)
        if k.sum() < 20:
            continue
        r = pc[k] / wz[k]; far = wz[k] < 0.1
        row = dict(R_lo=lo, R_hi=lo + 1, n=int(k.sum()), share_wz_lt_0p1=float(far.mean()), median_ratio=float(np.median(r)),
                   median_ratio_wz_lt_0p1=(float(np.median(r[far])) if far.sum() >= 20 else None), median_d_kpc=float(np.median(1.0 / wz[k])))
        rows.append(row)
        P(f"  R [{lo:2d},{lo + 1:2d}) kpc  n {row['n']:8d}  median d {row['median_d_kpc']:5.2f} kpc  share w_Z < 0.1 mas {row['share_wz_lt_0p1']:.3f}  "
          f"median ratio {row['median_ratio']:.4f}" + (f"  (w_Z < 0.1 only: {row['median_ratio_wz_lt_0p1']:.4f})" if row["median_ratio_wz_lt_0p1"] is not None else ""))
    P("Reading: a median ratio of 1 + e in a bin means Zhang's distances there are longer than DR4's corrected parallaxes"
      " imply by about e. Distance enters R and the proper-motion part of v_phi in proportion. INFORMATION ONLY: G1' (FAIL) stands,"
      " and nothing is changed for it.")
    P.write(dict(rows=rows, n_positional=int(pos.sum())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
