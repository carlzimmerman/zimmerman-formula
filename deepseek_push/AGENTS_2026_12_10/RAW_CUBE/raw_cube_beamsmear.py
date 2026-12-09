#!/usr/bin/env python3
"""Beam-smearing response control for the RAW_CUBE measurement.

Builds a model AGC-114905-like rotating HI cube (V_max input), convolves it with the
observed beam, adds the observed noise, and measures it with the same ring/p2p
estimators. The ratio recovered/input calibrates the beam-smearing correction.

Usage: ./casa68/bin/python raw_cube_beamsmear.py [Vmax] [i_deg]
"""
import math
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, label

NY = NX = 256
NV = 86
DV = 3.3617
V0 = 5478.0
CDELT = 2.0
BMaj, BMin = 19.1, 15.5
KPC_PER_ARCSEC = 78.7e3 * 4.84813681109536e-6
SIG_CH = 8.0
NOISE = 0.65e-3
PA = math.radians(96.6)


def model_cube(vmax, inc):
    y, x = np.mgrid[0:NY, 0:NX]
    cx, cy = 128.0, 128.0
    dx, dy = x - cx, y - cy
    xm = dx * math.sin(PA) + dy * math.cos(PA)
    ym = dx * math.cos(PA) - dy * math.sin(PA)
    q = math.cos(math.radians(inc))
    r_kpc = np.sqrt(xm ** 2 + (ym / q) ** 2) * CDELT * KPC_PER_ARCSEC
    prof = np.exp(-r_kpc / 6.0) * (r_kpc < 16.0)
    phi = np.arctan2(ym / q, xm)
    vrot = vmax * np.tanh(r_kpc / 2.5)
    vlos = vrot * math.sin(math.radians(inc)) * np.cos(phi)
    v = V0 - np.arange(NV) * DV
    cube = np.zeros((NV, NY, NX))
    amp = 0.010  # peak ~10 mJy per channel
    for k in range(NV):
        cube[k] = prof * amp * np.exp(-0.5 * ((v[k] - 5337.0 - vlos) / SIG_CH) ** 2)
    for k in range(NV):
        cube[k] = gaussian_filter(cube[k], sigma=(BMaj / CDELT / 2.3548, BMin / CDELT / 2.3548))
    rng = np.random.default_rng(11)
    cube += rng.normal(0, NOISE, cube.shape)
    return cube, v


def measure(cube, v):
    dv = abs(np.mean(np.diff(v)))
    spec = np.nanmean(cube, axis=(1, 2))
    cpk = int(np.argmax(spec))
    c0, c1 = max(0, cpk - 11), min(NV - 1, cpk + 11)
    sub = cube[c0:c1 + 1]
    vv = v[c0:c1 + 1]
    m0 = sub.sum(axis=0) * dv
    m0s = gaussian_filter(m0, 2.0)
    box = np.zeros_like(m0s, bool)
    py, px = np.unravel_index(np.argmax(m0s), m0s.shape)
    box[max(0, py - 45):py + 45, max(0, px - 45):px + 45] = True
    m = (m0s > 2.0 * np.std(m0s[box])) & box
    lab, n = label(m)
    if n > 1:
        sizes = [(lab == k).sum() for k in range(1, n + 1)]
        m = lab == (1 + int(np.argmax(sizes)))
    num = np.nansum(sub * vv[:, None, None], axis=0)
    den = np.nansum(sub, axis=0)
    m1 = np.where(den > 0, num / den, np.nan)
    m = m & np.isfinite(m1)
    yy, xx = np.nonzero(m)
    w = m0s[m]
    cx = float(np.average(xx, weights=w))
    cy = float(np.average(yy, weights=w))
    A = np.column_stack([np.ones(len(xx)), xx - cx, yy - cy])
    cf, *_ = np.linalg.lstsq(A, m1[m], rcond=None)
    pa_grad = math.degrees(math.atan2(cf[1], cf[2])) % 180.0
    X, Y = xx - cx, yy - cy
    cov = np.array([[np.average(X * X, weights=w), np.average(X * Y, weights=w)],
                    [np.average(X * Y, weights=w), np.average(Y * Y, weights=w)]])
    ev, evec = np.linalg.eigh(cov)
    q_obs = math.sqrt(ev[0] / ev[1])
    i_raw = math.degrees(math.acos(min(1, max(0, q_obs))))
    p5, p95 = np.percentile(m1[m], [5, 95])
    v_p2p = (p95 - p5) / 2 / math.sin(math.radians(i_raw))
    # rings with PA from the gradient and the same i
    pa = math.radians(pa_grad)
    qinc = max(math.cos(math.radians(i_raw)), 0.1)
    dxg = np.arange(NX)[None, :] - cx
    dyg = np.arange(NY)[:, None] - cy
    xm = dxg * math.sin(pa) + dyg * math.cos(pa)
    ym = dxg * math.cos(pa) - dyg * math.sin(pa)
    rmap = np.sqrt(xm ** 2 + (ym / qinc) ** 2)
    phi = np.arctan2(ym / qinc, xm)
    dr = max(2.0, 0.5 * math.sqrt(BMaj * BMin) / CDELT)
    rings = []
    r = dr
    while r < 30:
        sel = (np.abs(rmap - r) < dr) & m & np.isfinite(m1)
        if sel.sum() >= 15:
            A2 = np.column_stack([np.ones(sel.sum()), np.cos(phi[sel]), np.sin(phi[sel])])
            c2, *_ = np.linalg.lstsq(A2, m1[sel], rcond=None)
            rings.append((r * CDELT * KPC_PER_ARCSEC, math.hypot(c2[1], c2[2]) / math.sin(math.radians(i_raw))))
        r += 2 * dr
    return dict(q_obs=q_obs, i_raw=i_raw, pa_grad=pa_grad, v_p2p=v_p2p,
                rings=rings, mask=int(m.sum()))


if __name__ == "__main__":
    vmax = float(sys.argv[1]) if len(sys.argv) > 1 else 23.0
    inc = float(sys.argv[2]) if len(sys.argv) > 2 else 35.0
    cube, v = model_cube(vmax, inc)
    r = measure(cube, v)
    print(f"input Vmax {vmax} i {inc}")
    print("measured:", {k: (round(vv, 2) if isinstance(vv, float) else vv) for k, vv in r.items()})
    if r["rings"]:
        vs = [x[1] for x in r["rings"]]
        print("ring V:", [round(x, 1) for x in vs])
        print("recovered/input at outer ring:", round(vs[-1] / vmax, 2))
    print("p2p/input:", round(r["v_p2p"] / vmax, 2))
