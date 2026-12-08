#!/usr/bin/env python3
"""VKZ2 stage 2: data prep, bounded LM fitter, pass 1 / pass 2, mock injection. Criteria VKZ2_STAGE2_CRITERIA.md,
departures VKZ2_STAGE2_DEPARTURES.md. Cubes live in a cache outside git (argument --cache). kappa = 1/2 FITTED.

  python3 -I vkz2s2_fit.py prep  --cache DIR --gal NAME
  python3 -I vkz2s2_fit.py pass1 --cache DIR --gal NAME
  python3 -I vkz2s2_fit.py mock  --cache DIR --gal NAME --planted A|H --real j      (needs kz planted file)
  python3 -I vkz2s2_fit.py pass2 --cache DIR --gal NAME
Every fit writes <cache>/fits/<gal>_<tag>.npz on completion; SIGTERM writes the current state as .partial and exits.
"""
import os, sys, json, math, time, signal, argparse
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import nnls

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import vkz2s2_model as VM  # noqa: E402

C_KMS = 299792.458
F0 = 1420405751.77
# PA (deg E of N) from VKZ2 stage 1 moment-0 maps; UGC 1281 measured here (F1).
GAL = {
    "NGC0891": dict(sparc="NGC0891", file="NGC0891-HR-cube.fits", pa=22.9, kind="halogas", thick=True),
    "UGC04278": dict(sparc="UGC04278", file="UGC4278-HR-cube.fits", pa=171.1, kind="halogas", thick=False),
    "UGC08286": dict(sparc="UGC08286", file="NGC5023-HR-cube.fits", pa=28.1, kind="halogas", thick=False),
    "UGC08550": dict(sparc="UGC08550", file="NGC5229-HR-cube.fits", pa=165.5, kind="halogas", thick=False),
    "UGC01281": dict(sparc="UGC01281", file="UGC1281_apertif_191010042_B039_ch340-520.raw", pa=None, kind="apertif",
                     thick=False, ch0=340, ch1=520, hdr="hdr/apertif_191010042_B039_cube3.hdr",
                     psf="psf/B039_cube3_ch427.raw"),
}
NRING = 10


def sparc(name):
    meta = None
    for line in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        t = line.split()
        if len(t) == 19 and t[0] == name:
            meta = dict(D=float(t[2]), Inc=float(t[5]), Rdisk=float(t[11]), RHI=float(t[14]), Vflat=float(t[15]))
    d = np.genfromtxt(os.path.join(REPO, "real_research", "data", "sparc_data", f"{name}_rotmod.dat"), comments="#")
    pos = None
    for line in open(os.path.join(REPO, "real_research", "data", "sparc_lelli2016_table1_pos.tsv")):
        t = line.split("\t")
        if len(t) > 3 and t[2].strip() == name:
            pos = (float(t[0]), float(t[1]))
    return meta, d, pos


# ------------------------------------------------------------------ cube access
def load_cube(cache, g):
    from astropy.io import fits
    from astropy.wcs import WCS
    c = GAL[g]
    if c["kind"] == "halogas":
        f = fits.open(os.path.join(cache, "cubes", c["file"]), memmap=True)
        h = f[0].header; data = f[0].data
        data = data[0] if data.ndim == 4 else data
        nch = data.shape[0]
        v = (h["CRVAL3"] + (np.arange(nch) + 1 - h["CRPIX3"]) * h["CDELT3"]) / 1e3
        w = WCS(h).celestial
        bm = (h["BMAJ"] * 3600, h["BMIN"] * 3600, h["BPA"])
        pix = abs(h["CDELT2"]) * 3600
        return data, v, w, bm, pix, None
    b = open(os.path.join(cache, c["hdr"]), "rb").read().decode("ascii", "replace")
    cards = [b[i:i + 80] for i in range(0, len(b), 80)]
    hdr = fits.Header.fromstring("".join(cards[:[k for k, x in enumerate(cards) if x.startswith("END")][0] + 1]))
    nx = hdr["NAXIS1"]; nch = c["ch1"] - c["ch0"] + 1
    raw = np.memmap(os.path.join(cache, "cubes", c["file"]), dtype=">f4", mode="r", shape=(nch, nx, nx))
    f = hdr["CRVAL3"] + (np.arange(c["ch0"], c["ch1"] + 1) + 1 - hdr["CRPIX3"]) * hdr["CDELT3"]
    v = C_KMS * (F0 / f - 1)                                              # optical, topocentric (v_sys free)
    hh = hdr.copy()
    for k in ("NAXIS3", "CRVAL3", "CDELT3", "CRPIX3", "CTYPE3", "CUNIT3"):
        hh.remove(k, ignore_missing=True)
    hh["NAXIS"] = 2
    w = WCS(hh, naxis=2)
    psf_half = np.frombuffer(open(os.path.join(cache, c["psf"]), "rb").read(), dtype=">f4").reshape(1321, 661).astype(float)
    full = np.zeros((1321, 1321)); full[:, :661] = psf_half
    full[:, 661:] = psf_half[::-1, ::-1][:, 1:]                             # P(dx, dy) = P(-dx, -dy) about (660, 660)
    pix = abs(hdr["CDELT2"]) * 3600
    return raw, v, w, None, pix, full


def frame_map(pa, cx, cy, NY, NX, oy, ox):
    """Input pixel coords for an output grid (NY, NX) whose (oy, ox) sits on (cy, cx); +X along the major axis."""
    t = math.radians(pa)
    umaj = np.array([-math.sin(t), math.cos(t)]); umin = np.array([-math.cos(t), -math.sin(t)])
    Y, X = np.mgrid[0:NY, 0:NX]
    X = X - ox; Y = Y - oy
    xin = cx + X * umaj[0] + Y * umin[0]; yin = cy + X * umaj[1] + Y * umin[1]
    return np.array([yin, xin])


def resample(img, coords):
    return map_coordinates(img, coords, order=1, mode="constant", cval=np.nan)


# ------------------------------------------------------------------ prep
def prep(cache, g, force=False):
    out = os.path.join(cache, "prep", f"{g}.npz")
    if os.path.exists(out) and not force:
        return dict(np.load(out, allow_pickle=True))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    c = GAL[g]; meta, rot, pos = sparc(c["sparc"])
    data, v, w, bm, pix, psf = load_cube(cache, g)
    D = meta["D"]; p = D * 1e3 * math.radians(pix / 3600)
    r_out = 1.25 * meta["RHI"]
    cx, cy = [float(a) for a in w.world_to_pixel_values(pos[0], pos[1])]
    nch = len(v); dv = float(np.median(np.diff(v)))
    if dv < 0:                                                              # make velocity increasing
        data_idx = np.arange(nch)[::-1]; v = v[::-1]; dv = -dv
    else:
        data_idx = np.arange(nch)
    # v_sys guess: flux-weighted mean of the spectrum in a circle R_out around the centre
    rr = int(r_out / p) + 2
    y0, y1 = int(cy) - rr, int(cy) + rr + 1; x0, x1 = int(cx) - rr, int(cx) + rr + 1
    yy, xx = np.mgrid[y0:y1, x0:x1]; circ = (yy - cy) ** 2 + (xx - cx) ** 2 <= rr * rr
    spec = np.array([np.nansum(np.asarray(data[i, y0:y1, x0:x1])[circ]) for i in data_idx])
    edge = np.concatenate([spec[:4], spec[-4:]])                            # line-free cube edges
    ns = float(np.std(edge)); base = float(np.median(edge))
    m = spec > 3 * ns + base
    spec = spec - base
    vsys0 = float(np.sum(v[m] * spec[m]) / np.sum(spec[m]))
    vmax = float(np.max(rot[:, 1]))
    keep = np.where(np.abs(v - vsys0) <= vmax + 60)[0]
    # PA for UGC 1281 (F1): moment-0 over line channels (channels with spectrum > 3 sigma), second moments
    pa = c["pa"]
    if pa is None:
        m0 = np.zeros((y1 - y0, x1 - x0))
        for i in np.where(m)[0]:
            m0 += np.nan_to_num(np.asarray(data[data_idx[i], y0:y1, x0:x1], float))
        sel = m0 > 0.2 * m0.max(); ww = m0[sel]; Y, X = np.nonzero(sel)
        e = -(X - np.average(X, weights=ww)); n = Y - np.average(Y, weights=ww)
        cee, cnn, cen = np.average(e * e, weights=ww), np.average(n * n, weights=ww), np.average(e * n, weights=ww)
        pa = (0.5 * math.degrees(math.atan2(2 * cen, cnn - cee))) % 180.0
    # beam FWHM along y (minor axis of galaxy) in kpc, for the box height
    if bm is not None:
        bmaj, bmin, bpa = bm
        th = bmaj * bmin / math.sqrt((bmin * math.cos(math.radians(pa + 90 - bpa))) ** 2 + (bmaj * math.sin(math.radians(pa + 90 - bpa))) ** 2)
    else:
        th = 27.6                                                           # conservative main-lobe major axis (stage 1)
    bz = D * 1e3 * math.radians(th / 3600)
    hx = int(math.ceil(1.15 * r_out / p)); hy = int(math.ceil((3 + 3 * bz) / p))
    BW, BH = 2 * hx + 1, 2 * hy + 1
    # big frame: 9 box heights in y, 3 box widths in x
    NY, NX = 9 * BH + 16, 3 * BW + 8
    oy, ox = NY // 2, NX // 2
    coords = frame_map(pa, cx, cy, NY, NX, oy, ox)
    big = np.empty((len(keep), NY, NX), np.float32)
    for j, i in enumerate(keep):
        big[j] = resample(np.asarray(data[data_idx[i]], float), coords)
    # kernel on the original grid, then into the frame
    if bm is not None:
        kpx = int(3 * bmaj / pix) | 1
        K0 = VM.gauss_kernel(bmaj / pix, bmin / pix, bpa, 2 * kpx + 1, 2 * kpx + 1)
        kc = kpx
    else:
        K0 = psf; kc = 660
    KY, KX = 2 * BH + 1, 2 * BW + 1
    kern = resample(K0, frame_map(pa, kc, kc, KY, KX, KY // 2, KX // 2))
    kern = np.nan_to_num(kern) / np.nanmax(kern)
    # fit box and noise boxes
    box = (oy - hy, oy + hy + 1, ox - hx, ox + hx + 1)
    inbox = np.zeros((NY, NX), bool); inbox[box[0]:box[1], box[2]:box[3]] = True
    sig = np.zeros(len(keep))
    chan_bad = np.array([not np.any(np.isfinite(big[j])) for j in range(len(keep))])   # flagged channels (Apertif)
    big[chan_bad] = 0.0
    for j in range(len(keep)):
        if chan_bad[j]:
            sig[j] = np.inf; continue
        a = big[j][(~inbox) & np.isfinite(big[j])]
        s = 1.4826 * np.median(np.abs(a - np.median(a)))
        for _ in range(3):
            a = a[np.abs(a) < 5 * s]; s = float(np.std(a))
        sig[j] = s
    cand = []
    for jy in (1, -1, 2, -2, 3, -3, 4, -4):
        for jx in (0, -1, 1):
            cand.append((oy - hy + jy * (BH + 2), ox - hx + jx * (BW + 2)))
    nboxes = []
    for (by, bx) in cand:
        if by < 0 or bx < 0 or by + BH > NY or bx + BW > NX:
            continue
        sub = big[:, by:by + BH, bx:bx + BW]
        if not np.all(np.isfinite(sub)):
            continue
        if np.any(np.abs(sub[~chan_bad]) > 5 * sig[~chan_bad][:, None, None]):
            continue
        nboxes.append((by, bx))
        if len(nboxes) == 6:
            break
    rec = dict(gal=g, D=D, p=p, pix=pix, r_out=r_out, pa=pa, cx=cx, cy=cy, vsys0=vsys0, v=v[keep], dv=dv, bz=bz,
               box=np.array(box), nboxes=np.array(nboxes), sig=sig, kern=kern, data=big[:, box[0]:box[1], box[2]:box[3]],
               noise=np.array([big[:, by:by + BH, bx:bx + BW] for (by, bx) in nboxes]), vmax=vmax,
               Rrot=rot[:, 0], Vrot=rot[:, 1], eV=rot[:, 2], thick=c["thick"])
    np.savez(out + ".tmp.npz", **rec); os.replace(out + ".tmp.npz", out)
    return dict(np.load(out, allow_pickle=True))


# ------------------------------------------------------------------ fitter
class Problem:
    def __init__(self, P, data, sgn, free_mask, thick):
        self.P = P
        nv, ny, nx = data.shape
        self.conv = VM.Convolver(P["kern"], ny, nx)
        self.D = VM.Disc(nx, ny, nv, float(P["p"]), float(P["v"][0]), float(P["dv"]), float(P["r_out"]), NRING,
                         thick=thick, sgn=sgn, conv=self.conv)
        self.data = data.astype(np.float64); self.w = 1.0 / np.asarray(P["sig"], float)[:, None, None]
        self.free = free_mask
        self.nr = NRING; self.thick = thick

    def bounds(self):
        P = self.P; nr = self.nr
        bpx = float(P["bz"]) / float(P["p"])
        lo = [self.data.shape[2] / 2 - 2 * bpx, self.data.shape[1] / 2 - 2 * bpx, float(P["v"][0]), 80.0]
        hi = [self.data.shape[2] / 2 + 2 * bpx, self.data.shape[1] / 2 + 2 * bpx, float(P["v"][-1]), 100.0]
        for k in range(nr):
            lo += [0.0, 0.0, 2.0, 0.02, -bpx]; hi += [np.inf, 400.0, 30.0, 3.0, bpx]
        if self.thick:
            lo += [0.0, 0.5, 0.0]; hi += [0.6, 5.0, 100.0]
        return np.array(lo), np.array(hi)

    def steps(self, prm):
        s = [0.05, 0.05, 0.2, 0.05]
        for k in range(self.nr):
            s += [None, 0.5, 0.2, max(0.005, 0.02 * prm[4 + 5 * k + 3]), 0.05]
        if self.thick:
            s += [0.01, 0.02, 1.0]
        return s

    def rings(self, prm):
        return [self.conv(self.D.ring_cube(k, prm)) for k in range(self.nr)]

    def chi2_of(self, M):
        return float(np.sum(((self.data - M) * self.w) ** 2))

    def ring_of(self, j):
        if j < 4 or j >= 4 + 5 * self.nr:
            return None
        return (j - 4) // 5, (j - 4) % 5

    def jac_cols(self, prm, rings):
        """Yields (j, dM) for free j: ring-local finite differences; Sigma analytic."""
        st = self.steps(prm)
        for j in np.where(self.free)[0]:
            rk = self.ring_of(j)
            if rk is not None and rk[1] == 0:
                k = rk[0]
                if prm[j] > 0:
                    yield j, rings[k] / prm[j]
                else:
                    q = prm.copy(); q[j] = 1.0
                    yield j, self.conv(self.D.ring_cube(k, q))
                continue
            q = prm.copy(); q[j] = prm[j] + st[j]
            if rk is not None and rk[1] != 1:
                k = rk[0]
                yield j, (self.conv(self.D.ring_cube(k, q)) - rings[k]) / st[j]
            elif rk is not None and rk[1] == 1:
                k = rk[0]; ks = [kk for kk in (k - 1, k, k + 1) if 0 <= kk < self.nr]
                yield j, sum(self.conv(self.D.ring_cube(kk, q)) - rings[kk] for kk in ks) / st[j]
            else:
                new = self.rings(q)
                yield j, (sum(new) - sum(rings)) / st[j]

    def lm(self, prm, maxit=40, ck=None, tag=""):
        lo, hi = self.bounds(); prm = np.clip(np.asarray(prm, float), lo, hi)
        rings = self.rings(prm); M = sum(rings); chi = self.chi2_of(M)
        lam = 1e-2; small = 0; it = 0
        fi = np.where(self.free)[0]
        for it in range(maxit):
            R = ((self.data - M) * self.w).ravel()
            A = np.zeros((len(fi), len(fi))); gvec = np.zeros(len(fi))
            cols = {}
            for j, dM in self.jac_cols(prm, rings):
                cols[j] = (dM * self.w).ravel().astype(np.float32)
            Jm = np.array([cols[j] for j in fi])                            # (nfree, nvox) float32
            A = np.zeros((len(fi), len(fi))); gvec = np.zeros(len(fi))
            for c0 in range(0, Jm.shape[1], 200_000):
                Jc = Jm[:, c0:c0 + 200_000].astype(np.float64)
                A += Jc @ Jc.T; gvec += Jc @ R[c0:c0 + 200_000]
            del Jc
            del cols, Jm
            dA = np.maximum(np.diag(A), 1e-30)
            accepted = False
            for _ in range(8):
                try:
                    step = np.linalg.solve(A + lam * np.diag(dA), gvec)
                except np.linalg.LinAlgError:
                    lam *= 4; continue
                q = prm.copy(); q[fi] = np.clip(prm[fi] + step, lo[fi], hi[fi])
                rq = self.rings(q); Mq = sum(rq); cq = self.chi2_of(Mq)
                if cq < chi:
                    rel = (chi - cq) / chi
                    prm, rings, M, chi = q, rq, Mq, cq; lam = max(lam / 3, 1e-7); accepted = True
                    small = small + 1 if rel < 1e-5 else 0
                    break
                lam *= 4
            if ck is not None:
                ck(prm, chi, it)
            if not accepted or small >= 2:
                break
        return prm, chi, it + 1


STATE = {}


def _sigterm(signum, frame):
    if "path" in STATE and "prm" in STATE:
        np.savez(STATE["path"] + ".partial.npz", prm=STATE["prm"], chi=STATE.get("chi", np.nan))
    sys.exit(143)


def checkpoint(path):
    STATE["path"] = path
    def ck(prm, chi, it):
        STATE["prm"] = prm; STATE["chi"] = chi
    return ck


def start_params(P, prob, sgn):
    nv, ny, nx = P["data"].shape
    rc = prob.D.rc
    V = np.interp(rc, P["Rrot"], P["Vrot"], left=float(P["Vrot"][0]), right=float(P["Vrot"][-1]))
    prm = [nx // 2, ny // 2, float(P["vsys0"]), 88.0]
    for k in range(NRING):
        prm += [1.0, V[k], 8.0, 0.3, 0.0]
    if prob.thick:
        prm += [0.0, 1.5, 30.0]
    prm = np.array(prm, float)
    # NNLS Sigma on unit rings
    rings = prob.rings(prm)
    Amat = np.array([(r * prob.w).ravel() for r in rings]).T
    s, _ = nnls(Amat, (prob.data * prob.w).ravel())
    prm[4::5][:NRING] = s
    return prm


def run_pass1(cache, g):
    out = os.path.join(cache, "fits", f"{g}_pass1.npz")
    if os.path.exists(out):
        return dict(np.load(out))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    P = prep(cache, g)
    best = None
    for sgn in (1.0, -1.0):                                                 # D2
        free = np.zeros(4 + 5 * NRING + (3 if P["thick"] else 0), bool)
        prob = Problem(P, P["data"], sgn, free, bool(P["thick"]))
        prm = start_params(P, prob, sgn)
        c = prob.chi2_of(sum(prob.rings(prm)))
        if best is None or c < best[0]:
            best = (c, sgn)
    sgn = best[1]
    free = np.zeros(4 + 5 * NRING + (3 if P["thick"] else 0), bool)
    free[:4] = True
    for k in range(NRING):
        free[4 + 5 * k] = True; free[4 + 5 * k + 1] = True
    prob = Problem(P, P["data"], sgn, free, bool(P["thick"]))
    prm = start_params(P, prob, sgn)
    t0 = time.time()
    prm, chi, nit = prob.lm(prm, ck=checkpoint(out))
    np.savez(out + ".tmp.npz", prm=prm, chi=chi, nit=nit, sgn=sgn, dt=time.time() - t0, nvox=P["data"].size)
    os.replace(out + ".tmp.npz", out)
    return dict(np.load(out))


def pass2_fit(P, data, sgn, prm1, out):
    if os.path.exists(out):
        return dict(np.load(out))
    free = np.ones(4 + 5 * NRING + (3 if P["thick"] else 0), bool)
    prob = Problem(P, data, sgn, free, bool(P["thick"]))
    prm = np.array(prm1, float).copy()
    for k in range(NRING):
        prm[4 + 5 * k + 2] = 8.0; prm[4 + 5 * k + 3] = 0.3; prm[4 + 5 * k + 4] = 0.0
    if P["thick"]:
        prm[-3:] = [0.25, 1.5, 30.0]
    t0 = time.time()
    prm, chi, nit = prob.lm(prm, ck=checkpoint(out))
    np.savez(out + ".tmp.npz", prm=prm, chi=chi, nit=nit, sgn=sgn, dt=time.time() - t0)
    os.replace(out + ".tmp.npz", out)
    return dict(np.load(out))


def run_pass2(cache, g):
    P = prep(cache, g); r1 = run_pass1(cache, g)
    return pass2_fit(P, P["data"], float(r1["sgn"]), r1["prm"], os.path.join(cache, "fits", f"{g}_pass2.npz"))


def run_mock(cache, g, planted, real):
    """planted model from <cache>/kz/<g>_planted_<A|H>.json (h per ring, sigma per ring)."""
    P = prep(cache, g); r1 = run_pass1(cache, g)
    pl = json.load(open(os.path.join(cache, "kz", f"{g}_planted_{planted}.json")))
    sgn = float(r1["sgn"]); prm = np.array(r1["prm"], float).copy()
    for k in range(NRING):
        prm[4 + 5 * k + 2] = pl["sigma"][k]; prm[4 + 5 * k + 3] = pl["h"][k]; prm[4 + 5 * k + 4] = 0.0
    if P["thick"]:
        prm[-3:] = [0.25, 1.5, 30.0]
    free = np.zeros(len(prm), bool)
    prob = Problem(P, P["data"], sgn, free, bool(P["thick"]))
    M = sum(prob.rings(prm))
    data = M + np.asarray(P["noise"][real], float)
    out = os.path.join(cache, "fits", f"{g}_mock{planted}{real}.npz")
    r = pass2_fit(P, data, sgn, r1["prm"], out)
    return r


def run_mock_wide(cache, g, planted, real, dinc):
    """Stage 3 (S4): planted at a physical inclination lower by dinc deg; fit started at the real pass-1 parameters."""
    P = prep(cache, g); r1 = run_pass1(cache, g)
    pl = json.load(open(os.path.join(cache, "kz", f"{g}_planted_{planted}.json")))
    sgn = float(r1["sgn"]); prm = np.array(r1["prm"], float).copy()
    for k in range(NRING):
        prm[4 + 5 * k + 2] = pl["sigma"][k]; prm[4 + 5 * k + 3] = pl["h"][k]; prm[4 + 5 * k + 4] = 0.0
    if P["thick"]:
        prm[-3:] = [0.25, 1.5, 30.0]
    raw = prm[3]
    prm[3] = raw + dinc if raw > 90.0 else raw - dinc                       # physical i = 90 - |90 - raw| lowered by dinc
    free = np.zeros(len(prm), bool)
    prob = Problem(P, P["data"], sgn, free, bool(P["thick"]))
    data = sum(prob.rings(prm)) + np.asarray(P["noise"][real], float)
    out = os.path.join(cache, "fits", f"{g}_wide{planted}{real}.npz")
    r = pass2_fit(P, data, sgn, r1["prm"], out)
    return r


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, _sigterm)
    ap = argparse.ArgumentParser()
    ap.add_argument("task"); ap.add_argument("--cache", required=True); ap.add_argument("--gal", required=True)
    ap.add_argument("--planted", default="A"); ap.add_argument("--real", type=int, default=0)
    a = ap.parse_args()
    if a.task == "prep":
        P = prep(a.cache, a.gal, force=True)
        print(a.gal, "p_kpc %.4f r_out %.2f pa %.1f vsys0 %.1f dv %.2f bz %.2f data %s nboxes %d sig_med %.3g" % (
            P["p"], P["r_out"], P["pa"], P["vsys0"], P["dv"], P["bz"], P["data"].shape, len(P["nboxes"]), np.median(P["sig"])))
    elif a.task == "pass1":
        r = run_pass1(a.cache, a.gal); print(a.gal, "pass1 chi2 %.1f nit %d sgn %+d dt %.0fs" % (r["chi"], r["nit"], r["sgn"], r["dt"]))
    elif a.task == "pass2":
        r = run_pass2(a.cache, a.gal); print(a.gal, "pass2 chi2 %.1f nit %d" % (r["chi"], r["nit"]))
    elif a.task == "wide":
        r = run_mock_wide(a.cache, a.gal, a.planted, a.real, 2.0 if a.real < 3 else 4.0)
        print(a.gal, a.planted, a.real, "wide chi2 %.1f nit %d" % (r["chi"], r["nit"]))
    elif a.task == "mock":
        r = run_mock(a.cache, a.gal, a.planted, a.real); print(a.gal, a.planted, a.real, "chi2 %.1f nit %d" % (r["chi"], r["nit"]))
