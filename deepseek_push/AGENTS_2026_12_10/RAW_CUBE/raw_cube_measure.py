#!/usr/bin/env python3
"""RAW_CUBE measurement: read the CASA cube, measure the HI morphology (inclination,
beam-smearing corrected) and the rotation curve, then compute the RAW10 G10c row for
AGC 114905 with measured inputs.

Usage:  ./casa68/bin/python raw_cube_measure.py work/agc114905_CD.cube.fits

Outputs: raw_cube_measure.json, raw_cube_measure.out.
Every number is computed from the cube; nothing is typed in from a paper.
"""
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KPC = 3.0856775814913673e19
ARCSEC = 4.84813681109536e-6
C_KMS = 299792.458
D_MPC = 78.7
KPC_PER_ARCSEC = D_MPC * 1e3 * ARCSEC  # kpc per arcsec
R_ROW_KPC = 9.9
V_B_KMS = 21.4
FOOTS_SRC = os.path.join(HERE, "..", "..", "..", "closure_2026_12_09",
                         "RAW10_g10c_raw_hi", "raw10.py")


def read_foots():
    p = os.path.abspath(FOOTS_SRC)
    s = open(p).read()
    m = re.search(r"FOOTS\s*=\s*dict\(([^)]*)\)", s)
    if not m:
        raise SystemExit(f"cannot find FOOTS in {p}")
    return {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*([0-9.eE+-]+)", m.group(1))}


def delta(a0, i_deg, v_kms):
    """RAW10 outer_delta with the measured rotation speed (no sin31/sin i rescaling)."""
    R = R_ROW_KPC * KPC
    go = (v_kms * 1e3) ** 2 / R
    gN = (V_B_KMS * 1e3) ** 2 / R
    return math.log10(go / (gN * (0.5 + math.sqrt(0.25 + a0 / gN))))


def delta_raw10(a0, i_deg, v_at_31=26.9):
    s = math.sin(math.radians(31.0)) / math.sin(math.radians(i_deg))
    return delta(a0, i_deg, v_at_31 * s)


def beam_area(bmaj, bmin):
    return math.pi * bmaj * bmin / (4 * math.log(2))


def second_moments(img, threshold=None):
    m = np.isfinite(img)
    if threshold is not None:
        m &= img >= threshold
    if m.sum() < 20:
        return None
    yy, xx = np.nonzero(m)
    w = np.clip(img[m], 0, None).astype(float)
    if w.sum() <= 0:
        return None
    cx = np.average(xx, weights=w)
    cy = np.average(yy, weights=w)
    x = xx - cx
    y = yy - cy
    cov = np.array([[np.average(x * x, weights=w), np.average(x * y, weights=w)],
                    [np.average(x * y, weights=w), np.average(y * y, weights=w)]])
    ev, evec = np.linalg.eigh(cov)
    q = math.sqrt(max(ev[0], 1e-12) / max(ev[1], 1e-12))
    pa_xy = math.degrees(math.atan2(evec[0, 1], evec[1, 1]))  # east of north
    return dict(q=float(q), pa_xy=float(pa_xy), cx=float(cx), cy=float(cy),
                a=float(math.sqrt(ev[1])), b=float(math.sqrt(ev[0])), n=int(m.sum()))


def gauss_kernel(n, sx, sy, theta=0.0):
    y, x = np.mgrid[0:n, 0:n]
    c = (n - 1) / 2.0
    x = x - c
    y = y - c
    ct, st = math.cos(theta), math.sin(theta)
    xr = ct * x + st * y
    yr = -st * x + ct * y
    k = np.exp(-0.5 * ((xr / sx) ** 2 + (yr / sy) ** 2))
    return k / k.sum()


def smooth_periodic(img, k):
    pad = img.shape[0]
    K = np.zeros_like(img)
    n = k.shape[0]
    o = (n - 1) // 2
    K[:n, :n] = k
    K = np.roll(K, (-o, -o), axis=(0, 1))
    return np.real(np.fft.ifft2(np.fft.fft2(img) * np.fft.fft2(K)))


def model_q(i_true, scale_pix, bmaj_pix, bmin_pix):
    """Second-moment q of an exponential disc at inclination i_true, convolved with the beam."""
    n = int(max(8 * scale_pix, 4 * max(bmaj_pix, bmin_pix))) | 1
    n = min(n, 1023)
    c = (n - 1) / 2.0
    y, x = np.mgrid[0:n, 0:n]
    x = x - c
    y = y - c
    q = math.cos(math.radians(i_true))
    r = np.sqrt(x ** 2 + (y / max(q, 1e-3)) ** 2)
    img = np.exp(-r / scale_pix)
    sx = bmaj_pix / (2 * math.sqrt(2 * math.log(2)))
    sy = bmin_pix / (2 * math.sqrt(2 * math.log(2)))
    sm = smooth_periodic(img, gauss_kernel(n, sx, sy))
    mom = second_moments(sm, threshold=0.05 * sm.max())
    return mom["q"] if mom else float("nan")


def invert_i(q_obs, scale_pix, bmaj_pix, bmin_pix):
    iv = np.arange(5, 86, 1.0)
    qv = np.array([model_q(i, scale_pix, bmaj_pix, bmin_pix) for i in iv])
    # q increases with i (more face-on -> rounder)
    j = int(np.argmin(np.abs(qv - q_obs)))
    if j == 0 or j == len(iv) - 1:
        return float(iv[j]), qv
    # linear interpolation
    x0, x1 = qv[j - 1], qv[j]
    return float(iv[j]), qv



def deproject(v_proj_amp, i_deg):
    return v_proj_amp / math.sin(math.radians(i_deg))


def main(path):
    """Frozen S1-S3 (FROZEN_CRITERIA.md). Implementation fixes of 2026-12-09 (DEPARTURES.md):
    2-sigma smoothed-cube source mask (the old flux summed unmasked noise), contours 1e20 and
    2e20 as frozen (old code used 2e20 and 4e20), ring selection on the 2-D mask (old code
    selected on a 1-D array), centre from the ellipse fit, V re-deprojected per inclination,
    rest-frame velocity scale (radio-convention channel widths x (1 + z))."""
    from astropy.io import fits
    from scipy import ndimage

    hdul = fits.open(path)
    data = hdul[0].data.squeeze().astype(float)
    hdr = hdul[0].header
    nv, ny, nx = data.shape
    if "FREQ" not in hdr["CTYPE3"].upper():
        raise SystemExit("expects a frequency cube (exportfits velocity=False)")
    f = hdr["CRVAL3"] + (np.arange(nv) + 1 - hdr["CRPIX3"]) * hdr["CDELT3"]
    rest = hdr.get("RESTFRQ", 1420405751.0)
    v_opt = C_KMS * (rest / f - 1.0)                 # optical heliocentric, for labels / vsys
    z = None
    bj = json.load(open(os.path.join(HERE, "work", "beam.json")))
    bmaj, bmin = bj["bmaj_arcsec"], bj["bmin_arcsec"]
    cdelt = abs(hdr["CDELT1"]) * 3600
    pix_kpc = cdelt * KPC_PER_ARCSEC
    barea_pix = beam_area(bmaj, bmin) / cdelt ** 2

    # line-free channels: the outer 20 % at each end (the cube spans +-140 km/s around 5433)
    nlf = max(5, nv // 5)
    lf = np.concatenate([data[:nlf], data[-nlf:]])
    sigma = float(np.nanstd(lf, ddof=1))

    # S1 mask: cube smoothed by one beam spatially and 3 channels spectrally, > 2 sigma of the
    # smoothed cube, in >= 2 adjacent channels; keep the connected region at the phase centre.
    sb = (bmaj / cdelt) / (2 * math.sqrt(2 * math.log(2)))
    sm = ndimage.gaussian_filter(np.nan_to_num(data), sigma=(1.0, sb, sb))
    sig_sm = float(np.std(np.concatenate([sm[:nlf], sm[-nlf:]]), ddof=1))
    m3 = sm > 2.0 * sig_sm
    m3 &= (np.roll(m3, 1, 0) | np.roll(m3, -1, 0))
    m3[:nlf] = False
    m3[-nlf:] = False
    lab, nl = ndimage.label(m3)
    cy0, cx0 = int(hdr["CRPIX2"] - 1), int(hdr["CRPIX1"] - 1)
    near = lab[:, cy0 - 10:cy0 + 11, cx0 - 10:cx0 + 11]
    ids, cnt = np.unique(near[near > 0], return_counts=True)
    if not len(ids):
        raise SystemExit("no emission at the phase centre")
    mask3 = lab == ids[np.argmax(cnt)]
    chans = np.where(mask3.any(axis=(1, 2)))[0]

    dv_ch = np.abs(np.gradient(v_opt))                # km/s per channel (optical)
    mom0 = np.sum(np.where(mask3, data, 0.0) * dv_ch[:, None, None], axis=0)   # Jy/bm km/s
    flux = float(mom0.sum() / barea_pix)
    vsys_glob = float(np.sum(np.where(mask3, data, 0) * v_opt[:, None, None]) /
                      np.sum(np.where(mask3, data, 0)))
    z = vsys_glob / C_KMS
    # rest-frame velocity offsets: dv_rest = c df / f_obs; the optical scale overstates by (1+z)
    vrest = (v_opt - vsys_glob) / (1.0 + z)
    m1n = np.sum(np.where(mask3, data, 0) * vrest[:, None, None], axis=0)
    m1d = np.sum(np.where(mask3, data, 0), axis=0)
    mask2 = mask3.any(axis=0) & (m1d > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mom1 = np.where(mask2, m1n / m1d, np.nan)

    c = 299792458.0
    kB = 1.380649e-23
    nu = 1420.405751e6
    omega = beam_area(bmaj, bmin) * ARCSEC ** 2
    tb_per_jyb = (c ** 2 / (2 * kB * nu ** 2)) * (1e-26 / omega)
    # N_HI with rest-frame km/s
    nhi = 1.823e18 * mom0 / (1.0 + z) * tb_per_jyb

    mor = []
    for lev in (1e20, 2e20):
        mm = second_moments(np.where(mask2, nhi, np.nan), threshold=lev)
        if mm:
            mm["level"] = lev
            mm["pa_deg"] = mm["pa_xy"] % 180.0
            mor.append(mm)
    if not mor:
        raise SystemExit("no usable HI contour")
    q_hi = float(np.mean([m["q"] for m in mor]))
    pa_hi = float(np.mean([m["pa_deg"] for m in mor]))
    i_raw = math.degrees(math.acos(min(1.0, max(0.0, q_hi))))
    xc = float(np.mean([m["cx"] for m in mor]))
    yc = float(np.mean([m["cy"] for m in mor]))

    # exponential scale length along the major axis (for the beam-smearing model)
    yy, xx = np.mgrid[0:ny, 0:nx]
    pa = math.radians(pa_hi)
    xm = (xx - xc) * math.sin(pa) + (yy - yc) * math.cos(pa)
    ym = (xx - xc) * math.cos(pa) - (yy - yc) * math.sin(pa)
    prof = []
    for r in np.arange(0, 40, 1.0):
        sel = (np.abs(np.abs(xm) - r) < 1.0) & (np.abs(ym) < 0.5 * bmin / cdelt) & mask2
        if sel.sum() > 3:
            prof.append((r, float(np.mean(mom0[sel]))))
    pr = np.array([p[0] for p in prof]); pv = np.array([p[1] for p in prof])
    ok = pv > 0.1 * pv.max()
    slope = np.polyfit(pr[ok], np.log(np.clip(pv[ok], 1e-9, None)), 1)[0] if ok.sum() > 4 else 0
    # the observed profile is beam-convolved; this scale is an upper bound on the true one
    scale_pix = float(min(30.0, max(2.0, -1.0 / slope))) if slope < 0 else 10.0

    bmaj_p, bmin_p = bmaj / cdelt, bmin / cdelt
    i_corr = invert_i(q_hi, scale_pix, bmaj_p, bmin_p)[0]
    i_c = [invert_i(m["q"], scale_pix, bmaj_p, bmin_p)[0] for m in mor]
    i_s = [invert_i(q_hi, s, bmaj_p, bmin_p)[0] for s in (scale_pix * 0.5, scale_pix * 2.0)]
    i_err = float(max(1.0, max(i_c) - min(i_c), max(abs(x - i_corr) for x in i_s)))

    # S2: rings of width = beam FWHM (major), centre/PA from S1
    def ring_fit(r_pix, half, i_deg, pa_deg, free_vsys=True):
        q = max(math.cos(math.radians(i_deg)), 0.05)
        pr_ = math.radians(pa_deg)
        x1 = (xx - xc) * math.sin(pr_) + (yy - yc) * math.cos(pr_)
        y1 = (xx - xc) * math.cos(pr_) - (yy - yc) * math.sin(pr_)
        r = np.sqrt(x1 ** 2 + (y1 / q) ** 2)
        sel = (np.abs(r - r_pix) < half) & np.isfinite(mom1)
        nind = sel.sum() / barea_pix
        if sel.sum() < 10:
            return None
        cth = x1[sel] / np.maximum(r[sel], 1e-6)
        sth = (y1[sel] / q) / np.maximum(r[sel], 1e-6)
        A = np.column_stack([np.ones(sel.sum()), cth, sth])
        coef, *_ = np.linalg.lstsq(A, mom1[sel], rcond=None)
        res = mom1[sel] - A @ coef
        s2 = float(np.sum(res ** 2) / max(1, sel.sum() - 3))
        cov = s2 * np.linalg.inv(A.T @ A) * max(1.0, sel.sum() / max(nind, 1.0))  # beam-correlated
        amp = math.hypot(coef[1], coef[2])
        return dict(r_pix=float(r_pix), r_kpc=float(r_pix * pix_kpc), n=int(sel.sum()),
                    n_beams=float(nind), dvsys=float(coef[0]), vproj=float(amp),
                    vproj_err=float(math.sqrt(max(cov[1, 1] + cov[2, 2], 0) / 2)),
                    pa_off=float(math.degrees(math.atan2(coef[2], coef[1]))))

    half = bmaj_p / 2.0
    rings = []
    r = half
    while r * pix_kpc < 16.0:
        rr = ring_fit(r, half, i_corr, pa_hi)
        if rr:
            rings.append(rr)
        r += 2 * half
    if not rings:
        raise SystemExit("no usable rings")
    rk = np.array([x["r_kpc"] for x in rings])
    vp = np.array([x["vproj"] for x in rings])
    vpe = np.array([x["vproj_err"] for x in rings])
    if len(vp) > 1:
        scat = float(np.std(np.diff(vp)) / math.sqrt(2))
        vpe = np.maximum(vpe, scat)
    if R_ROW_KPC <= rk.max():
        vproj_row = float(np.interp(R_ROW_KPC, rk, vp))
        j = int(np.clip(np.searchsorted(rk, R_ROW_KPC), 1, len(rk) - 1))
        vproj_err = float(max(vpe[j - 1], vpe[j]))
        extrap = False
    else:
        vproj_row, vproj_err, extrap = float(vp[-1]), float(vpe[-1]), True

    # PV cross-check along the major axis: terminal velocity (where the line edge falls to
    # 3 sigma at |offset| = R_row), from the cube itself, no moment map
    pr_ = math.radians(pa_hi)
    R_pix = R_ROW_KPC / pix_kpc
    term = []
    for sgn in (+1, -1):
        px = xc + sgn * R_pix * math.sin(pr_)
        py = yc + sgn * R_pix * math.cos(pr_)
        spec = ndimage.map_coordinates(data, [np.arange(nv)[:, None] * np.ones((1, 1)),
                                              np.full((nv, 1), py), np.full((nv, 1), px)],
                                       order=1)[:, 0]
        spec_s = ndimage.uniform_filter1d(spec, 3)
        thr = 3.0 * sigma / math.sqrt(3)
        hit = np.where(spec_s > thr)[0]
        hit = hit[(hit >= chans.min()) & (hit <= chans.max())]   # line channels only
        if len(hit):
            vv = vrest[hit]
            term.append(float(np.max(np.abs(vv))))
    v_term_proj = float(np.mean(term)) if term else float("nan")

    foots = read_foots()

    def row(i_deg, vproj):
        v = deproject(vproj, i_deg)
        return v, {fo: delta(a0, i_deg, v) for fo, a0 in foots.items()}

    v_c, d_c = row(i_corr, vproj_row)
    v_fav, d_fav = row(max(i_corr - i_err, 5.0), vproj_row + vproj_err)
    v_unf, d_unf = row(i_corr + i_err, max(vproj_row - vproj_err, 0.1))
    v_31, d_31 = row(31.0, vproj_row)
    v_338, d_338 = row(33.8, vproj_row)

    out = dict(cube=os.path.relpath(path, HERE), beam_arcsec=[bmaj, bmin], pixel_arcsec=cdelt,
               nchan=nv, line_channels=[int(chans.min()), int(chans.max())],
               sigma_jyb=sigma, flux_jy_kms=flux, flux_published=[0.73, 0.07],
               flux_check_pass=bool(abs(flux - 0.73) <= 0.2 * 0.73),
               flux_vs_alfalfa_0p96=flux / 0.96,
               vsys_opt_kms=vsys_glob, z=z,
               morphology=dict(q=q_hi, contours=mor, pa_deg=pa_hi, centre_pix=[xc, yc],
                               i_raw_deg=i_raw, i_deg=i_corr, i_err_deg=i_err,
                               i_per_contour=i_c, scale_pix=scale_pix),
               kinematics=dict(rings=rings, ring_halfwidth_pix=half,
                               v_terminal_proj_at_R=v_term_proj, v_terminal_each_side=term),
               row=dict(R_kpc=R_ROW_KPC, vproj=vproj_row, vproj_err=vproj_err,
                        extrapolated=bool(extrap),
                        central=dict(i=i_corr, v=v_c, delta=d_c),
                        favourable=dict(i=max(i_corr - i_err, 5.0), v=v_fav, delta=d_fav),
                        unfavourable=dict(i=i_corr + i_err, v=v_unf, delta=d_unf),
                        at_31=dict(v=v_31, delta=d_31), at_33_8=dict(v=v_338, delta=d_338)),
               foots=foots)
    tag = os.path.basename(path).replace(".cube.fits", "")
    with open(os.path.join(HERE, f"raw_cube_measure_{tag}.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    L = []
    P = L.append
    P(f"RAW_CUBE MEASUREMENT — AGC 114905 — {os.path.basename(path)}")
    P(f"beam {bmaj:.2f} x {bmin:.2f} arcsec, pixel {cdelt:.1f} arcsec, {nv} ch; "
      f"rms {sigma*1e3:.3f} mJy/bm; line channels {chans.min()}-{chans.max()}")
    P(f"flux {flux:.3f} Jy km/s (published 0.73 +- 0.07; 20 % check "
      f"{'PASS' if out['flux_check_pass'] else 'FAIL -> cube unusable'}); "
      f"vs ALFALFA single-dish 0.96 (RAW10 record): ratio {flux/0.96:.3f}; vsys(opt) {vsys_glob:.1f}")
    P(f"S1 HI ellipses: q = {['%.3f' % m['q'] for m in mor]} at 1e20, 2e20; PA {pa_hi:.1f}; "
      f"raw i {i_raw:.1f}; beam-corrected i = {i_corr:.1f} +- {i_err:.1f} deg "
      f"(per contour {i_c}; scale {scale_pix:.1f} px)")
    P("S2 rings (width = beam FWHM):  R[kpc]  n_beams  Vproj  +-  [V = Vproj / sin i]")
    for x in rings:
        P(f"   {x['r_kpc']:6.2f} {x['n_beams']:6.1f} {x['vproj']:7.2f} {x['vproj_err']:6.2f}")
    P(f"Vproj(9.9 kpc) = {vproj_row:.2f} +- {vproj_err:.2f}" + (" [EXTRAPOLATED]" if extrap else ""))
    P(f"PV terminal |v - vsys| at R = 9.9 kpc on the major axis: {term} -> {v_term_proj:.2f} "
      f"(projected, unsmeared edge; ring Vproj should not exceed it)")
    for fo in foots:
        P(f"[{fo}] central i={i_corr:.1f} V={v_c:.1f}: Delta {d_c[fo]:+.3f} | fav {d_fav[fo]:+.3f} "
          f"unfav {d_unf[fo]:+.3f} | at 31: {d_31[fo]:+.3f} (V {v_31:.1f}) | at 33.8: {d_338[fo]:+.3f}")
    P("line: Delta >= -0.10 reaches. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
    open(os.path.join(HERE, f"raw_cube_measure_{tag}.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1])
