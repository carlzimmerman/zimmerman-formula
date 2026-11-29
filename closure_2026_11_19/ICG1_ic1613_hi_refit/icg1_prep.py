#!/usr/bin/env python3
"""ICG1 stage 1 (criteria FROZEN_CRITERIA.md, frozen before this script): bin the LITTLE THINGS NA cube of IC 1613 4x4
(6" pixels), measure channel noise, build the source mask, fit Gauss-Hermite h3 and single Gaussians per spectrum, and
resample the release moment-1 maps. No law appears in this script.

    OMP_NUM_THREADS=1 python3 -I -B icg1_prep.py  ->  ../../_external_data/icg1/icg1_binned.npz, icg1_vf.npz, icg1_prep.out
TEST lane; kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
EXT = os.path.join(REPO, "_external_data", "icg1"); LGJ = os.path.join(REPO, "_external_data", "lgj1", "lt_ic1613")
B = 4
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
T0 = time.time()

def bin_cube():
    fn = os.path.join(EXT, "IC1613_NA_ICL001.FITS")
    with fits.open(fn, memmap=True) as hd:
        h = hd[0].header; d = hd[0].data
        nz, ny, nx = d.shape[1], d.shape[2], d.shape[3]
        cube = np.empty((nz, ny // B, nx // B), np.float32)
        for k in range(nz):
            ch = np.array(d[0, k], dtype=np.float64)
            cube[k] = np.nanmean(ch.reshape(ny // B, B, nx // B, B), axis=(1, 3))
    v = (h["CRVAL3"] + (np.arange(nz) + 1 - h["CRPIX3"]) * h["CDELT3"]) / 1e3          # km/s (FELO-HEL)
    return cube, v, dict(CRVAL1=h["CRVAL1"], CRVAL2=h["CRVAL2"], CRPIX1=h["CRPIX1"], CRPIX2=h["CRPIX2"],
                         CDELT1=h["CDELT1"], CDELT2=h["CDELT2"], NX=nx, NY=ny)

def H3(w):
    return (2 * math.sqrt(2) * w ** 3 - 3 * math.sqrt(2) * w) / math.sqrt(6)

def fit_spec(v, s, rms):
    """single Gaussian then GH h3; returns (vg, evg, sg, vgh, evgh, sgh, h3, ok_g, ok_gh)."""
    i = int(np.argmax(s)); A0 = s[i]; v00 = v[i]
    def rg(p):
        A, v0, sg, b = p; return (A * np.exp(-0.5 * ((v - v0) / sg) ** 2) + b - s) / rms
    try:
        r = least_squares(rg, [A0, v00, 8.0, 0.0], bounds=([0, v.min(), 1.0, -np.inf], [np.inf, v.max(), 80, np.inf]))
        J = r.jac; cov = np.linalg.pinv(J.T @ J); pg = r.x; eg = math.sqrt(max(cov[1, 1], 0))
    except Exception:
        return None
    def rgh(p):
        A, v0, sg, h3, b = p; w = (v - v0) / sg
        return (A * np.exp(-0.5 * w * w) * (1 + h3 * H3(w)) + b - s) / rms
    try:
        r2 = least_squares(rgh, [pg[0], pg[1], pg[2], 0.0, pg[3]],
                           bounds=([0, v.min(), 1.0, -0.5, -np.inf], [np.inf, v.max(), 80, 0.5, np.inf]))
        J = r2.jac; cov2 = np.linalg.pinv(J.T @ J); p2 = r2.x; egh = math.sqrt(max(cov2[1, 1], 0))
    except Exception:
        p2 = [np.nan] * 5; egh = np.nan
    return pg[1], eg, pg[2], p2[1], egh, p2[2], p2[3]

def main():
    cube, v, wcs = bin_cube()
    nz, ny, nx = cube.shape
    P(f"binned cube {cube.shape}, channel {v[1]-v[0]:+.3f} km/s, v {v.min():.1f} .. {v.max():.1f}  ({time.time()-T0:.0f} s)")
    ends = np.r_[0:8, nz - 8:nz]
    rms_ch = np.array([np.nanstd(np.clip(cube[k], -5 * np.nanstd(cube[k]), 5 * np.nanstd(cube[k]))) for k in range(nz)])
    rms = float(np.nanmedian(rms_ch[ends]))
    P(f"channel rms (binned, end channels, median) {rms*1e3:.3f} mJy/beam; all-channel median {np.nanmedian(rms_ch)*1e3:.3f}")
    finite = np.all(np.isfinite(cube), axis=0)
    c0 = np.nan_to_num(cube)
    # mask: spatial smoothing to ~2 beams (FWHM 24") and 3-channel boxcar
    sm = np.stack([gaussian_filter(c0[k], 24 / 2.355 / 6) for k in range(nz)])
    sm = (sm[:-2] + sm[1:-1] + sm[2:]) / 3; sm = np.concatenate([sm[:1], sm, sm[-1:]])
    srms = float(np.median([np.std(sm[k]) for k in ends]))
    m = sm > 3 * srms
    m2 = m & (np.roll(m, 1, 0) | np.roll(m, -1, 0)); m2[0] = m2[-1] = False
    mask = m2
    m0 = (c0 * mask).sum(0) * abs(v[1] - v[0])
    peak = np.max(np.where(mask, c0, -np.inf), axis=0)
    sel = finite & (mask.sum(0) >= 2) & (peak > 4 * rms) & (m0 > 0)
    P(f"mask: smoothed rms {srms*1e3:.3f}; spectra selected {int(sel.sum())}")
    keys = ["vg", "evg", "sg", "vgh", "evgh", "sgh", "h3"]
    maps = {k: np.full((ny, nx), np.nan) for k in keys}
    jj, ii = np.where(sel)
    for n, (j, i) in enumerate(zip(jj, ii)):
        r = fit_spec(v, c0[:, j, i].astype(float), rms)
        if r is None: continue
        for k, val in zip(keys, r): maps[k][j, i] = val
        if n % 5000 == 0: P(f"   {n}/{len(jj)}  {time.time()-T0:.0f} s")
    acc = lambda vv, ee, ss: np.isfinite(vv) & (vv > v.min() + 2) & (vv < v.max() - 2) & (ss > 2) & (ss < 40) & (ee < 5)
    okg = acc(maps["vg"], maps["evg"], maps["sg"]); okgh = acc(maps["vgh"], maps["evgh"], maps["sgh"])
    P(f"accepted: Gaussian {int(okg.sum())}, GH {int(okgh.sum())}")
    # release moment-1 maps at 6"
    rel = {}
    for tag in ("NA", "R"):
        d = fits.getdata(os.path.join(EXT, f"IC1613_{tag}_XMOM1.FITS"))[0, 0].astype(float) / 1e3
        hh = fits.getheader(os.path.join(EXT, f"IC1613_{tag}_XMOM1.FITS"))
        assert hh["NAXIS1"] == wcs["NX"] and abs(hh["CRVAL1"] - wcs["CRVAL1"]) < 1e-9
        with np.errstate(all="ignore"):
            rel[tag] = np.nanmean(d.reshape(ny, B, nx, B), axis=(1, 3))
    d0 = fits.getdata(os.path.join(LGJ, "IC1613_NA_X0_P_R.FITS"))[0, 0].astype(float)
    with np.errstate(all="ignore"):
        mom0rel = np.nanmean(d0.reshape(ny, B, nx, B), axis=(1, 3))
    np.savez_compressed(os.path.join(EXT, "icg1_binned.npz"), cube=cube, v=v, mask=mask, rms_ch=rms_ch, rms=rms)
    np.savez_compressed(os.path.join(EXT, "icg1_vf.npz"), **{k: maps[k] for k in keys}, okg=okg, okgh=okgh,
                        mom1_NA=rel["NA"], mom1_R=rel["R"], mom0_rel=mom0rel, mom0_own=m0, sel=sel,
                        wcs=json.dumps(wcs), B=B)
    P(f"done {time.time()-T0:.0f} s")
    open(os.path.join(HERE, "icg1_prep.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
