#!/usr/bin/env python3
"""RAW_CUBE rotation curve + inclination from a CASA HI cube (AGC 114905).

Robust version for low S/N:
  - line window from the global spectrum (robust MAD)
  - disc mask = largest connected component of the smoothed mom0 at 2 sigma
  - PA from the velocity-field gradient (plane fit), i from the mom0 axis ratio
  - rings in the disc plane; V_los = c0 + c1 cos(phi) + c2 sin(phi)
Usage: ./casa68/bin/python raw_cube_rotcurve.py work/agc114905_C2.cube.fits
"""
import json
import math
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, label

HERE = os.path.dirname(os.path.abspath(__file__))
KPC = 3.0856775814913673e19
ARCSEC = 4.84813681109536e-6
D_MPC = 78.7
KPC_PER_ARCSEC = D_MPC * 1e3 * ARCSEC
R_ROW = 9.9
V_B = 21.4


def read_foots():
    p = os.path.abspath(os.path.join(HERE, "..", "..", "..", "closure_2026_12_09",
                                     "RAW10_g10c_raw_hi", "raw10.py"))
    s = open(p).read()
    import re
    m = re.search(r"FOOTS\s*=\s*dict\(([^)]*)\)", s)
    return {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*([0-9.eE+-]+)", m.group(1))}


def delta(a0, i_deg, v_kms):
    R = R_ROW * KPC
    go = (v_kms * 1e3) ** 2 / R
    gN = (V_B * 1e3) ** 2 / R
    return math.log10(go / (gN * (0.5 + math.sqrt(0.25 + a0 / gN))))


def main(path):
    from astropy.io import fits
    h = fits.open(path)[0]
    d = h.data.squeeze().astype(float)
    hdr = h.header
    nv, ny, nx = d.shape
    dv = abs(hdr["CDELT3"]) / 1000.0
    f0 = hdr["CRVAL3"]
    rest = hdr.get("RESTFRQ", 1420405751.0)
    # frequency axis -> optical velocity
    v = (rest - (f0 + np.arange(nv) * hdr["CDELT3"])) / rest * 299792.458
    try:
        bj = json.load(open(os.path.join(HERE, "work", "beam.json")))
        bmaj, bmin = bj["bmaj_arcsec"], bj["bmin_arcsec"]
    except Exception:
        bmaj, bmin = 19.1, 15.5
    cdelt = abs(hdr["CDELT1"]) * 3600

    sig = float(np.std(np.concatenate([d[:10], d[-10:]])))
    spec = np.nanmean(d, axis=(1, 2))
    base = float(np.median(spec))
    mad = 1.4826 * float(np.median(np.abs(spec - base)))
    cpk = int(np.argmax(spec))
    thr = base + 1.5 * mad
    c0 = cpk
    while c0 > 0 and spec[c0 - 1] > thr:
        c0 -= 1
    c1 = cpk
    while c1 < nv - 1 and spec[c1 + 1] > thr:
        c1 += 1
    # widen to include the rotation wings (the 1.5-MAD run catches only the line core)
    c0 = max(0, min(c0 - 2, cpk - 11))
    c1 = min(nv - 1, max(c1 + 2, cpk + 11))
    sub = d[c0:c1 + 1]
    vv = v[c0:c1 + 1]
    m0 = sub.sum(axis=0) * dv
    m0s = gaussian_filter(m0, 2.0)
    box = np.zeros_like(m0s, dtype=bool)
    py, px = np.unravel_index(np.argmax(m0s), m0s.shape)
    y0b, y1b = max(0, py - 45), min(ny, py + 45)
    x0b, x1b = max(0, px - 45), min(nx, px + 45)
    box[y0b:y1b, x0b:x1b] = True
    thr2 = 2.0 * float(np.std(m0s[box]))
    m = (m0s > thr2) & box
    lab, n = label(m)
    if n > 1:
        sizes = [(lab == k).sum() for k in range(1, n + 1)]
        m = lab == (1 + int(np.argmax(sizes)))
    num = np.nansum(sub * vv[:, None, None], axis=0)
    den = np.nansum(sub, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        m1 = np.where(den > 0, num / den, np.nan)

    yy, xx = np.nonzero(m)
    w = m0s[m]
    cx = float(np.average(xx, weights=w))
    cy = float(np.average(yy, weights=w))
    A = np.column_stack([np.ones(len(xx)), xx - cx, yy - cy])
    coef, *_ = np.linalg.lstsq(A, m1[m], rcond=None)
    grad = math.hypot(coef[1], coef[2])
    pa_grad = math.degrees(math.atan2(coef[1], coef[2])) % 180.0

    # inclination from the second moments of the 2-sigma region (beam-corrected by model)
    X = xx - cx
    Y = yy - cy
    cov = np.array([[np.average(X * X, weights=w), np.average(X * Y, weights=w)],
                    [np.average(X * Y, weights=w), np.average(Y * Y, weights=w)]])
    ev, evec = np.linalg.eigh(cov)
    q_obs = math.sqrt(ev[0] / ev[1])
    pa_m = math.degrees(math.atan2(evec[0, 1], evec[1, 1])) % 180.0
    i_raw = math.degrees(math.acos(min(1, max(0, q_obs))))

    # beam correction: simulate exponential discs at trial i, same beam, fit q
    def q_model(i_deg, scale_pix):
        nn = int(max(8 * scale_pix, 4 * max(bmaj, bmin) / cdelt)) | 1
        nn = min(nn, 1023)
        cc = (nn - 1) / 2.0
        yg, xg = np.mgrid[0:nn, 0:nn]
        xg = xg - cc
        yg = yg - cc
        q = math.cos(math.radians(i_deg))
        r = np.sqrt(xg ** 2 + (yg / max(q, 1e-3)) ** 2)
        img = np.exp(-r / scale_pix)
        sx = (bmaj / cdelt) / (2 * math.sqrt(2 * math.log(2)))
        sy = (bmin / cdelt) / (2 * math.sqrt(2 * math.log(2)))
        # simple separable Gaussian convolution
        from scipy.ndimage import gaussian_filter
        sm = gaussian_filter(img, sigma=(sx, sy))
        mt = sm > 0.05 * sm.max()
        yq, xq = np.nonzero(mt)
        wq = sm[mt]
        Xq = xq - np.average(xq, weights=wq)
        Yq = yq - np.average(yq, weights=wq)
        cq = np.array([[np.average(Xq * Xq, weights=wq), np.average(Xq * Yq, weights=wq)],
                       [np.average(Xq * Yq, weights=wq), np.average(Yq * Yq, weights=wq)]])
        eq, _ = np.linalg.eigh(cq)
        return math.sqrt(eq[0] / eq[1])

    scale = max(3.0, math.sqrt(ev[1]))
    iv = np.arange(5, 86, 1.0)
    qv = np.array([q_model(i, scale) for i in iv])
    i_corr = float(iv[int(np.argmin(np.abs(qv - q_obs)))])

    # rings
    pa = math.radians(pa_grad)
    qinc = max(math.cos(math.radians(i_corr)), 0.1)
    dx = np.arange(nx)[None, :] - cx
    dy = np.arange(ny)[:, None] - cy
    xm = dx * math.sin(pa) + dy * math.cos(pa)
    ym = dx * math.cos(pa) - dy * math.sin(pa)
    rmap = np.sqrt(xm ** 2 + (ym / qinc) ** 2)
    phi = np.arctan2(ym / qinc, xm)

    dr = max(2.0, 0.5 * math.sqrt(bmaj * bmin) / cdelt)
    rings = []
    r = dr
    while r < max(xx.max() - cx, cx - xx.min()) + dr:
        sel = (np.abs(rmap - r) < dr) & m & np.isfinite(m1)
        if sel.sum() >= 15:
            A = np.column_stack([np.ones(sel.sum()), np.cos(phi[sel]), np.sin(phi[sel])])
            cf, *_ = np.linalg.lstsq(A, m1[sel], rcond=None)
            res = m1[sel] - A @ cf
            dof = max(1, sel.sum() - 3)
            s2 = float(np.sum(res ** 2) / dof)
            covf = s2 * np.linalg.inv(A.T @ A)
            vr = math.hypot(cf[1], cf[2]) / math.sin(math.radians(i_corr))
            ve = math.sqrt(max(covf[1, 1] + covf[2, 2], 0)) / math.sin(math.radians(i_corr))
            rings.append(dict(r_pix=float(r), r_kpc=float(r * cdelt * KPC_PER_ARCSEC),
                              n=int(sel.sum()), vrot=float(vr), err=float(ve),
                              vsys=float(cf[0]), pa_off=float(math.degrees(math.atan2(cf[2], cf[1])))))
        r += 2 * dr

    rk = [x["r_kpc"] for x in rings]
    vk = [x["vrot"] for x in rings]
    if not rings:
        sys.exit("no rings")
    v_row = float(np.interp(R_ROW, rk, vk)) if R_ROW <= max(rk) else float(vk[-1])
    p5, p95 = np.percentile(m1[m], [5, 95])
    v_p2p = float((p95 - p5) / 2 / math.sin(math.radians(i_corr)))

    foots = read_foots()
    out = dict(cube=os.path.abspath(path), beam=[bmaj, bmin], line_window=[int(c0), int(c1)],
               line_v=[float(vv[0]), float(vv[-1])], rms_jyb=sig,
               mask_pixels=int(m.sum()), extent_pix=[int(xx.min()), int(xx.max()), int(yy.min()), int(yy.max())],
               morphology=dict(q_obs=float(q_obs), i_raw=float(i_raw), i=float(i_corr),
                               pa_deg=float(pa_m), scale_pix=float(scale)),
               kinematics=dict(pa_grad=float(pa_grad), grad_kms_per_pix=float(grad),
                               v_p2p=float(v_p2p), rings=rings),
               row=dict(R_kpc=R_ROW, v_kms=v_row,
                        delta={f: delta(a0, i_corr, v_row) for f, a0 in foots.items()},
                        delta_p2p={f: delta(a0, i_corr, v_p2p) for f, a0 in foots.items()},
                        delta_at31_p2p={f: delta(a0, 31.0, v_p2p) for f, a0 in foots.items()}),
               foots=foots)
    json.dump(out, open(os.path.join(HERE, "raw_cube_rotcurve.json"), "w"), indent=1)

    L = []
    P = L.append
    P("RAW_CUBE ROTATION CURVE — AGC 114905")
    P(f"cube {path}; beam {bmaj:.1f}x{bmin:.1f} arcsec")
    P(f"line window channels {c0}-{c1} (v {vv[0]:.0f}..{vv[-1]:.0f} km/s), rms {sig*1e3:.2f} mJy")
    P(f"mask {m.sum()} px, extent x {xx.min()}-{xx.max()} y {yy.min()}-{yy.max()}")
    P(f"morphology: q_obs {q_obs:.3f} -> i_raw {i_raw:.1f} deg; beam-corrected i {i_corr:.1f} deg; PA {pa_m:.1f}")
    P(f"velocity gradient {grad:.2f} km/s/px along PA {pa_grad:.1f} deg; p5-p95 half-range {v_p2p:.1f} km/s")
    P("rings:")
    for x in rings:
        P(f"  r={x['r_pix']:5.1f}px {x['r_kpc']:6.2f} kpc n={x['n']:4d} V={x['vrot']:7.2f} +- {x['err']:.2f}")
    P(f"V(9.9 kpc) = {v_row:.2f}; V from p2p = {v_p2p:.2f}")
    for f in foots:
        P(f"[{f}] Delta(V9.9) = {out['row']['delta'][f]:+.3f}; Delta(p2p) = {out['row']['delta_p2p'][f]:+.3f}; "
          f"Delta(p2p,i=31) = {out['row']['delta_at31_p2p'][f]:+.3f}")
    open(os.path.join(HERE, "raw_cube_rotcurve.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1])
