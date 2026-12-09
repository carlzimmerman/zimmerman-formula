#!/usr/bin/env python3
"""RAW10 measurement module: our own steps S1 (spectrum) and S2 (image), FROZEN_CRITERIA.md section 2.
Imported by raw10.py. Reads only files under raw/ (passed as paths). No network."""
import math, gzip, re
import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

# ---------------------------------------------------------------- S1 spectrum
def read_spec(path):
    with fits.open(path) as h:
        t = h[1].data
        v = np.array(t["VHELIO"], float); f = np.array(t["FLUX"], float)
    o = np.argsort(v)
    return v[o], f[o]


def measure_spec(v, f, cz):
    """W50 (km/s), S (Jy km/s), flux-weighted centre, rms, peak/rms, quality flag."""
    dv = float(np.median(np.diff(v)))
    off = (np.abs(v - cz) > 400) & np.isfinite(f)
    rms = float(np.std(f[off])) if off.sum() > 50 else float("nan")
    srch = np.where(np.abs(v - cz) <= 250)[0]
    box = np.convolve(f, np.ones(3) / 3, mode="same")
    if len(srch) < 5 or not np.isfinite(rms):
        return dict(ok=False, why="no search window")
    pk = srch[np.argmax(box[srch])]
    lo = pk
    while lo - 1 >= srch[0] and box[lo - 1] > rms: lo -= 1
    hi = pk
    while hi + 1 <= srch[-1] and box[hi + 1] > rms: hi += 1
    touch = (lo == srch[0]) or (hi == srch[-1])
    lo = max(lo - 2, 0); hi = min(hi + 2, len(v) - 1)
    w = np.arange(lo, hi + 1); fw = f[w]; vw = v[w]
    S = float(np.sum(fw) * dv / 1e3)
    cen = float(np.sum(fw * vw) / np.sum(fw)) if np.sum(fw) > 0 else float(v[pk])
    L = vw < cen; R = ~L
    if L.sum() == 0 or R.sum() == 0:
        return dict(ok=False, why="one-sided")
    pL, pR = float(fw[L].max()), float(fw[R].max())
    # walk inward from each edge to the first crossing of 50 % of that side's peak
    def cross(idx, peak):
        prev = None
        for j in idx:
            if fw[j] >= 0.5 * peak:
                if prev is None: return vw[j]
                a, b = fw[prev], fw[j]
                return vw[prev] + (0.5 * peak - a) / (b - a) * (vw[j] - vw[prev])
            prev = j
        return vw[idx[-1]]
    vL = cross(list(range(0, len(w))), pL)
    vR = cross(list(range(len(w) - 1, -1, -1)), pR)
    W50 = float(vR - vL)
    snr = float(max(pL, pR) / rms)
    ok = (snr >= 4) and (not touch) and W50 > 0
    return dict(ok=bool(ok), why="" if ok else ("touch" if touch else "snr"), W50=W50, S=S, cen=cen, rms=rms, snr=snr,
                dv=dv, n_win=len(w))


def mock_profile(v, vsys, Vrot_sini, sigma_turb=6.0, fwhm_inst=11.0, S=1.0):
    """Flat rotation: ring profile of v_los = Vrot sin i cos(theta), Gaussian turbulence, instrument FWHM; flux S (Jy km/s)
    returned in mJy per channel on grid v."""
    th = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    vl = vsys + Vrot_sini * np.cos(th)
    s = math.sqrt(sigma_turb ** 2 + (fwhm_inst / 2.3548) ** 2)
    prof = np.exp(-0.5 * ((v[:, None] - vl[None, :]) / s) ** 2).sum(1)
    dv = float(np.median(np.diff(v)))
    prof = prof / (prof.sum() * dv) * S * 1e3
    return prof


# ---------------------------------------------------------------- S2 image
def read_cutout(path):
    with fits.open(path) as h:
        img = np.array(h[0].data, float)
        if len(h) >= 3:
            iv = np.array(h[1].data, float); mb = np.array(h[2].data, np.int64)
        else:
            # DEPARTURE D4: at a non-native pixscale the service returns no invvar / maskbits; use a uniform variance
            # from the robust std of the outer 15 % border, per band, and no survey mask bits (our own masks still run)
            N = img.shape[1]; y, x = np.mgrid[:N, :N]
            edge = np.minimum(np.minimum(x, y), np.minimum(N - 1 - x, N - 1 - y)) < 0.15 * N
            iv = np.zeros_like(img)
            for b in range(img.shape[0]):
                sd = robust_std(img[b][edge & (img[b] != 0)]) if (img[b] != 0).sum() > 100 else 0.0
                iv[b] = np.where(img[b] != 0, 1.0 / sd ** 2, 0.0) if sd > 0 else 0.0
            mb = np.zeros(img.shape[1:], np.int64)
    return img, iv, mb


def psf_sigma2(path, pixscale):
    """r-band PSF second moment (pixels^2 at this pixscale), from the coadd PSF stamp at 0.262 "/px."""
    with fits.open(path) as h:
        st = None
        for x in h:
            if x.data is not None and x.header.get("BAND", "").strip() == "r": st = np.array(x.data, float)
        if st is None: st = np.array(h[1].data, float)
    st = np.clip(st, 0, None); y, x = np.mgrid[:st.shape[0], :st.shape[1]]
    t = st.sum(); cx = (st * x).sum() / t; cy = (st * y).sum() / t
    s2 = 0.5 * ((st * (x - cx) ** 2).sum() + (st * (y - cy) ** 2).sum()) / t
    return s2 * (0.262 / pixscale) ** 2


def robust_std(a):
    a = a[np.isfinite(a)]
    m = np.median(a); return 1.4826 * np.median(np.abs(a - m))


def clipped_median(a, ns=3, it=5):
    a = a[np.isfinite(a)]
    for _ in range(it):
        m = np.median(a); s = robust_std(a)
        a = a[np.abs(a - m) < ns * s]
    return float(np.median(a))


MASKBITS = (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 10) | (1 << 11)


def ell_r(shape, cx, cy, q, pa):
    y, x = np.mgrid[:shape[0], :shape[1]]
    dx, dy = x - cx, y - cy; c, s = math.cos(pa), math.sin(pa)
    u = dx * c + dy * s; w = -dx * s + dy * c
    return np.sqrt(u ** 2 + (w / max(q, 1e-3)) ** 2)


def fill_masked(im, mask, r, step):
    out = im.copy(); b = np.floor(r / step).astype(int)
    for k in np.unique(b[mask]):
        sel = (b == k) & ~mask
        # DEPARTURE D1 (found on the planted smoke test, before any real read): an annulus with < 6 unmasked pixels
        # (a smooth cusp flagged as a 'knot') keeps its own pixels instead of being set to 0
        if sel.sum() > 5: out[(b == k) & mask] = np.median(im[sel])
    return out


def moments(im, cx, cy, q, pa, amax, s2psf):
    r = ell_r(im.shape, cx, cy, q, pa); sel = r <= amax
    w = np.clip(im, 0, None) * sel
    y, x = np.mgrid[:im.shape[0], :im.shape[1]]
    t = w.sum()
    if t <= 0: return None
    mx = (w * x).sum() / t; my = (w * y).sum() / t
    xx = (w * (x - mx) ** 2).sum() / t - s2psf; yy = (w * (y - my) ** 2).sum() / t - s2psf
    xy = (w * (x - mx) * (y - my)).sum() / t
    tr = xx + yy; det = xx * yy - xy ** 2; d = math.sqrt(max(tr * tr / 4 - det, 0))
    l1, l2 = tr / 2 + d, tr / 2 - d
    if l1 <= 0 or l2 <= 0: return None
    return mx, my, math.sqrt(l2 / l1), 0.5 * math.atan2(2 * xy, xx - yy)


def cog(im, cx, cy, q, pa, ah, varim=None):
    r = ell_r(im.shape, cx, cy, q, pa)
    rr = np.linspace(0.05, 4.0, 80) * ah
    fl = np.array([im[r <= x].sum() for x in rr])
    plateau = (rr >= 3 * ah) & (rr <= 4 * ah)
    tot = float(fl[plateau].mean())
    a_half = float(np.interp(0.5 * tot, fl, rr)) if tot > 0 and np.all(np.diff(fl[:40]) > -1e9) else float("nan")
    var = float(varim[r <= 4 * ah].sum()) if varim is not None else float("nan")
    return tot, a_half, var


def prepare(img, iv, mb, r_guess_px):
    """background subtraction and masks (shared by the real read and the planted controls)."""
    nb, N, _ = img.shape
    y, x = np.mgrid[:N, :N]; edge = np.minimum(np.minimum(x, y), np.minimum(N - 1 - x, N - 1 - y)) < 0.15 * N
    bad = (iv <= 0).any(0) | ((mb & MASKBITS) != 0)
    im = np.array([img[b] - clipped_median(img[b][edge & ~bad]) for b in range(nb)])
    nr = robust_std(im[1][edge & ~bad])
    sm = ndi.gaussian_filter(np.where(bad, 0, im[1]), 1.5)
    ns = robust_std(sm[edge & ~bad])
    lab, n = ndi.label(sm > 5 * ns)
    c = N // 2; cl = lab[c - 2:c + 3, c - 2:c + 3]; keep = set(cl[cl > 0].tolist())
    other = (lab > 0) & ~np.isin(lab, list(keep)) if keep else (lab > 0)
    other = ndi.binary_dilation(other, iterations=3)
    knots = (im[1] - ndi.median_filter(np.where(bad, 0, im[1]), size=15)) > 5 * nr
    knots = ndi.binary_dilation(knots, iterations=2)
    mask = bad | other | knots
    var = np.where(iv > 0, 1.0 / np.where(iv > 0, iv, 1), 0.0)
    return im, mask, var, nr


def measure_image(im, mask, var, r_guess_px, s2psf, n_iter=10):
    N = im.shape[1]; cx = cy = (N - 1) / 2; q, pa, ah = 1.0, 0.0, max(r_guess_px, 3.0)
    flags = []
    for it in range(n_iter):
        r = ell_r(im[0].shape, cx, cy, q, pa)
        f = [fill_masked(im[b], mask, r, 0.25 * ah) for b in range(3)]
        sgr = ndi.gaussian_filter(f[0] + f[1], 2.0)
        m = moments(sgr, cx, cy, q, pa, 2 * ah, s2psf)
        if m is None: return dict(ok=False, why="moments")
        cx2, cy2, q2, pa2 = m
        tot, ah2, _ = cog(f[1], cx2, cy2, q2, pa2, ah)
        if not np.isfinite(ah2) or ah2 <= 0: return dict(ok=False, why="cog")
        conv = abs(ah2 - ah) / ah < 0.01 and abs(q2 - q) < 0.01
        cx, cy, q, pa, ah = cx2, cy2, q2, pa2, ah2
        if conv: break
    r = ell_r(im[0].shape, cx, cy, q, pa)
    f = [fill_masked(im[b], mask, r, 0.25 * ah) for b in range(3)]
    tg, _, _ = cog(f[0], cx, cy, q, pa, ah); tr, _, vr = cog(f[1], cx, cy, q, pa, ah, var[1])
    # sigma_q: single bands x apertures, shape iterated 5 passes per variant
    qs = []
    for b in range(3):
        sb = ndi.gaussian_filter(f[b], 2.0)
        for ap in (1.5, 2.0, 3.0):
            qq, pp = q, pa
            for _ in range(5):
                mm = moments(sb, cx, cy, qq, pp, ap * ah, s2psf)
                if mm is None: break
                qq, pp = mm[2], mm[3]
            if mm is not None: qs.append(qq)
    sq = max(0.5 * (max(qs) - min(qs)), 0.03) if len(qs) >= 3 else float("nan")
    snr = tr / math.sqrt(vr) if vr > 0 else float("nan")
    inframe = 4 * ah < 0.85 * (N / 2)
    ok = np.isfinite(sq) and snr >= 10 and 0 < q <= 1
    return dict(ok=bool(ok), why="" if ok else "snr/q", q=float(q), sq=float(sq), pa=float(pa), ah_px=float(ah),
                fg=float(tg), fr=float(tr), snr=float(snr), inframe=bool(inframe), cx=float(cx), cy=float(cy), qs=[float(x) for x in qs])


def read_ebv(path):
    t = open(path, errors="replace").read()
    m = re.search(r"<refPixelValueSandF>\s*([0-9.]+)", t)
    return float(m.group(1)) if m else float("nan")
