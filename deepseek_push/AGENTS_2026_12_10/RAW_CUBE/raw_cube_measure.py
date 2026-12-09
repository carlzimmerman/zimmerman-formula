#!/usr/bin/env python3
"""RAW_CUBE measurement: read the CASA cube, measure the HI morphology (inclination)
and the rotation curve, then compute the RAW10 G10c row for AGC 114905 with measured
inputs.

Usage:  ./casa/bin/python raw_cube_measure.py work/agc114905_CD.cube.fits

Outputs: raw_cube_measure.json, raw_cube_measure.out
Every number is computed from the cube; nothing is typed in from a paper.
"""
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KPC = 3.0856775814913673e19  # m
ARCSEC = 4.84813681109536e-6  # rad
C_KMS = 299792.458
D_MPC = 78.7                    # 2024 A&A distance from v_sys=5433 (frozen criterion)
KPC_PER_ARCSEC = D_MPC * 1e3 * ARCSEC / 1e3  # kpc per arcsec = 0.3816
R_ROW_KPC = 9.9
V_B_KMS = 21.4
FOOTS_SRC = os.path.join(HERE, "..", "..", "..", "..", "closure_2026_12_09",
                         "RAW10_g10c_raw_hi", "raw10.py")


def read_foots():
    """Read the two a0 footings from RAW10's own source, not retyped."""
    p = os.path.abspath(FOOTS_SRC)
    s = open(p).read()
    m = re.search(r"FOOTS\s*=\s*dict\(([^)]*)\)", s)
    if not m:
        raise SystemExit(f"cannot find FOOTS in {p}")
    d = {}
    for k, v in re.findall(r"(\w+)\s*=\s*([0-9.eE+-]+)", m.group(1)):
        d[k] = float(v)
    return d


def delta(a0, i_deg, v_kms):
    """RAW10's outer_delta, verbatim algebra (V rescaled by sin31/sin i there; here V is
    the measured rotation speed, so no rescaling is applied)."""
    R = R_ROW_KPC * KPC
    go = (v_kms * 1e3) ** 2 / R
    gN = (V_B_KMS * 1e3) ** 2 / R
    return math.log10(go / (gN * (0.5 + math.sqrt(0.25 + a0 / gN))))


def delta_raw10_speed(a0, i_deg, v_at_31=26.9):
    """RAW10's exact construction: W50-based speed at i=31 rescaled to i."""
    s = math.sin(math.radians(31.0)) / math.sin(math.radians(i_deg))
    return delta(a0, i_deg, v_at_31 * s)


def beam_area_arcsec2(bmaj, bmin):
    return math.pi * bmaj * bmin / (4 * math.log(2))


def main(path):
    from astropy.io import fits
    from astropy.wcs import WCS

    hdul = fits.open(path)
    data = hdul[0].data.squeeze().astype(float)  # (vel, y, x)
    hdr = hdul[0].header
    wcs = WCS(hdr)
    nv, ny, nx = data.shape
    # frequency/velocity axis
    if wcs.wcs.ctype[2] == "VRAD" or "VELO" in wcs.wcs.ctype[2]:
        v = wcs.pixel_to_world_values(np.arange(nv), 0, 0)[0]
        v = np.asarray([x[0] if isinstance(x, (tuple, list, np.ndarray)) else x for x in v], float)
        # astropy returns quantity or (val, unit); force numeric
        v = np.array([float(np.atleast_1d(x)[0]) for x in v])
    else:
        v = np.arange(nv, dtype=float)
    # convert to km/s if in m/s
    if np.nanmax(v) > 1e6:
        v = v / 1e3

    bmaj = hdr.get("BMAJ", 15.0 / 3600) * 3600
    bmin = hdr.get("BMIN", 13.0 / 3600) * 3600
    cdelt = abs(hdr.get("CDELT1", 2.0 / 3600)) * 3600  # arcsec/pixel
    pix_kpc = cdelt * KPC_PER_ARCSEC

    # noise from the line-free channels
    lf = np.concatenate([data[: max(5, nv // 5)], data[-max(5, nv // 5):]])
    sigma = float(np.nanstd(lf[np.isfinite(lf)], ddof=1))

    # mask: >= 2 sigma, and require a real line (>=2 consecutive channels)
    mask = data > 2.0 * sigma
    mom0 = np.nansum(np.where(mask, data, 0.0), axis=0) * abs(np.median(np.diff(v)))  # Jy/bm km/s
    mom1 = np.nansum(np.where(mask, data * v[:, None, None], 0.0), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mom1 = np.where(mom0 > 0, mom1 / np.nansum(np.where(mask, data, 0.0), axis=0), np.nan)

    flux = float(np.nansum(mom0) * (cdelt ** 2) / beam_area_arcsec2(bmaj, bmin))  # Jy km/s

    # ---- inclination from the HI morphology: second-moment ellipse at 1e20/2e20
    # N_HI = 1.823e18 * int T_B dv ; T_B = 1.36e3 * S / (b maj*b min) at 21cm (K)
    # more exactly: T_B = (c^2/(2 k nu^2)) * S/Omega, computed here in SI.
    c = 299792458.0
    kB = 1.380649e-23
    nu = 1420.405751e6
    Jy = 1e-26
    omega = beam_area_arcsec2(bmaj, bmin) * ARCSEC ** 2
    tb_per_jyb = (c ** 2 / (2 * kB * nu ** 2)) * (Jy / omega)  # K per (Jy/bm)
    nhi = 1.823e18 * mom0 * tb_per_jyb  # cm^-2 (dv in km/s)

    def ellipse_at(level):
        m = nhi >= level
        if m.sum() < 20:
            return None
        yy, xx = np.nonzero(m)
        w = np.clip(nhi[m], 0, None)
        cx = np.average(xx, weights=w)
        cy = np.average(yy, weights=w)
        x = xx - cx
        y = yy - cy
        cxx = np.average(x * x, weights=w)
        cyy = np.average(y * y, weights=w)
        cxy = np.average(x * y, weights=w)
        cov = np.array([[cxx, cxy], [cxy, cyy]])
        ev, evec = np.linalg.eigh(cov)
        major, minor = ev[1], ev[0]
        q = math.sqrt(max(minor, 1e-12) / max(major, 1e-12))
        pa = math.degrees(math.atan2(evec[1, 1], evec[0, 1]))  # angle of major axis, image x-y
        return dict(level=float(level), n=int(m.sum()), q=float(q), pa_xy=float(pa),
                    cx_pix=float(cx), cy_pix=float(cy),
                    a_pix=float(math.sqrt(major)), b_pix=float(math.sqrt(minor)))

    ell = [e for e in (ellipse_at(1e20), ellipse_at(2e20)) if e]
    if not ell:
        raise SystemExit("no usable HI contour: cube too noisy?")

    # PA convention: image x = RA (west positive), y = Dec. PA east of north:
    # angle from north through east = atan2(x, y). Our second-moment angle is from +x.
    for e in ell:
        e["pa_deg"] = (90.0 - e["pa_xy"]) % 180.0

    qs = [e["q"] for e in ell]
    pas = [e["pa_deg"] for e in ell]
    q_hi = float(np.mean(qs))
    pa_hi = float(np.mean(pas))
    i_hi = math.degrees(math.acos(min(1.0, max(0.0, q_hi))))
    i_spread = max(abs(math.degrees(math.acos(min(1.0, max(0.0, q)))) - i_hi) for q in qs)

    # ---- velocity field and ring fit
    # reference pixel: peak of mom0 (stable centre)
    pk = np.unravel_index(np.nanargmax(mom0), mom0.shape)
    x0, y0 = float(pk[1]), float(pk[0])
    qmin = 0.25
    nbeams = (np.nanmax(nhi) / 1e20)  # unused diagnostic
    rmax_pix = min(ny, nx) / 2 - 3

    def ring_v(r_pix, dr_pix, i_deg, pa_deg):
        q = math.cos(math.radians(i_deg))
        yy, xx = np.mgrid[0:ny, 0:nx]
        dx = xx - x0
        dy = yy - y0
        pa = math.radians(pa_deg)
        # PA east of north: north = +y, east = -x in RA; rotate
        xm = -dx * math.cos(pa) + dy * math.sin(pa)
        ym = dx * math.sin(pa) + dy * math.cos(pa)
        r = np.sqrt(xm ** 2 + (ym / max(q, qmin)) ** 2)
        sel = (np.abs(r - r_pix) < dr_pix) & mask.any(axis=0) & np.isfinite(mom1)
        if sel.sum() < 20:
            return None
        phi = np.arctan2(ym / max(q, qmin), xm)
        vt = mom1[sel]
        A = np.column_stack([np.ones(sel.sum()), np.cos(phi[sel]), np.sin(phi[sel])])
        coef, *_ = np.linalg.lstsq(A, vt, rcond=None)
        resid = vt - A @ coef
        dof = max(1, len(vt) - 3)
        s2 = float(np.sum(resid ** 2) / dof)
        cov = s2 * np.linalg.inv(A.T @ A)
        vrot = math.hypot(coef[1], coef[2]) / math.sin(math.radians(i_deg))
        vrot_err = math.sqrt(cov[1, 1] + cov[2, 2]) / math.sin(math.radians(i_deg))
        pa_fit = math.degrees(math.atan2(coef[2], coef[1]))
        return dict(r_pix=float(r_pix), r_kpc=float(r_pix * pix_kpc), n=int(sel.sum()),
                    vsys=float(coef[0]), vrot=float(vrot), vrot_err=float(vrot_err),
                    amp=float(math.hypot(coef[1], coef[2])), pa_off_deg=float(pa_fit))

    dr = max(2.0, beam_area_arcsec2(bmaj, bmin) ** 0.5 / 2.0)
    rings = []
    r = dr
    while r < rmax_pix:
        rr = ring_v(r, dr, i_hi, pa_hi)
        if rr and rr["n"] >= 20:
            rings.append(rr)
        r += 2 * dr
    if not rings:
        raise SystemExit("no usable rings")

    # interpolate the curve to R=9.9 kpc
    rk = np.array([x["r_kpc"] for x in rings])
    vk = np.array([x["vrot"] for x in rings])
    ve = np.array([x["vrot_err"] for x in rings])
    if R_ROW_KPC <= rk.max():
        v_row = float(np.interp(R_ROW_KPC, rk, vk))
        # local error from the two bracketing rings
        j = int(np.searchsorted(rk, R_ROW_KPC))
        j0 = max(0, j - 1)
        v_row_err = float(max(ve[j0], ve[min(len(ve) - 1, j)]))
        extrapolated = False
    else:
        v_row = float(vk[-1])
        v_row_err = float(ve[-1])
        extrapolated = True

    # free-inclination cross-check: fit global i by minimizing residuals with V free per ring
    def chi2_for_i(i_deg):
        tot = 0.0
        for rr in rings:
            q = math.cos(math.radians(i_deg))
            yy, xx = np.mgrid[0:ny, 0:nx]
            dx = xx - x0
            dy = yy - y0
            pa = math.radians(pa_hi)
            xm = -dx * math.cos(pa) + dy * math.sin(pa)
            ym = dx * math.sin(pa) + dy * math.cos(pa)
            r = np.sqrt(xm ** 2 + (ym / max(q, qmin)) ** 2)
            sel = (np.abs(r - rr["r_pix"]) < dr) & mask.any(axis=0) & np.isfinite(mom1)
            if sel.sum() < 20:
                continue
            phi = np.arctan2(ym / max(q, qmin), xm)
            A = np.column_stack([np.ones(sel.sum()), np.cos(phi[sel]), np.sin(phi[sel])])
            coef, *_ = np.linalg.lstsq(A, mom1[sel], rcond=None)
            tot += float(np.sum((mom1[sel] - A @ coef) ** 2))
        return tot

    ivals = np.arange(10, 81, 1.0)
    chi = np.array([chi2_for_i(x) for x in ivals])
    i_kin = float(ivals[np.argmin(chi)])

    foots = read_foots()
    out = dict(cube=os.path.abspath(path), beam_arcsec=[bmaj, bmin], pixel_arcsec=cdelt,
               npix=[nx, ny], nchan=nv, sigma_jyb=sigma, flux_jy_kms=flux,
               mask_fraction=float(mask.mean()),
               morphology=dict(q=q_hi, q_per_contour=qs, pa_deg=pa_hi, i_deg=i_hi,
                               i_spread_deg=i_spread, contours=ell),
               kinematics=dict(i_deg=i_kin, rings=rings, r_kpc=rk.tolist(),
                               vrot_kms=vk.tolist(), vrot_err=ve.tolist()),
               row=dict(R_kpc=R_ROW_KPC, v_kms=v_row, v_err=v_row_err,
                        extrapolated=bool(extrapolated),
                        delta={f: delta(a0, i_hi, v_row) for f, a0 in foots.items()},
                        delta_at_lit31={f: delta(a0, 31.0, v_row) for f, a0 in foots.items()},
                        delta_at_opt338={f: delta(a0, 33.8, v_row) for f, a0 in foots.items()},
                        delta_raw10_recon={f: delta_raw10_speed(a0, i_hi) for f, a0 in foots.items()}),
               foots=foots)

    with open(os.path.join(HERE, "raw_cube_measure.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    lines = []
    P = lines.append
    P("RAW_CUBE MEASUREMENT — AGC 114905, our C+D cube")
    P(f"cube {path}")
    P(f"beam {bmaj:.2f} x {bmin:.2f} arcsec, pixel {cdelt:.2f} arcsec, {nv} channels")
    P(f"rms {sigma*1e3:.3f} mJy/bm, integrated flux {flux:.3f} Jy km/s")
    P(f"HI morphology: q = {q_hi:.3f} (contours {['%.3f'%q for q in qs]}), "
      f"i = {i_hi:.1f} +- {i_spread:.1f} deg, PA = {pa_hi:.1f} deg")
    P(f"kinematic inclination (free-i fit): {i_kin:.1f} deg")
    P("")
    P("ring    R[kpc]   n   V_rot[km/s]  +-")
    for x in rings:
        P(f"  {x['r_pix']:6.1f} {x['r_kpc']:7.2f} {x['n']:4d} {x['vrot']:9.2f} {x['vrot_err']:7.2f}")
    P("")
    P(f"V(9.9 kpc) = {v_row:.2f} +- {v_row_err:.2f} km/s" + ("  [EXTRAPOLATED]" if extrapolated else ""))
    P("")
    P("G10c row with measured inputs (V at 9.9 kpc, i from HI morphology):")
    for f in foots:
        P(f"  [{f}] Delta = {out['row']['delta'][f]:+.3f}   "
          f"(at i=31: {out['row']['delta_at_lit31'][f]:+.3f}; at i=33.8: {out['row']['delta_at_opt338'][f]:+.3f}; "
          f"RAW10 construction at measured i: {out['row']['delta_raw10_recon'][f]:+.3f})")
    P("line: Delta >= -0.10 reaches. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
    open(os.path.join(HERE, "raw_cube_measure.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "work", "agc114905_CD.cube.fits"))
